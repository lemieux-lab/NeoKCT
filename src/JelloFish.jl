if abspath(PROGRAM_FILE) == @__FILE__
    using Pkg
    Pkg.activate(".")
end

using Kmers
using BioSequences
using BioSymbols
using ProgressMeter
using Base.Threads

include("BioParser.jl")
include("AAAlphabet.jl")

# Parallel k-mer counter. Streams a bio file in chunks, counts each chunk on its own thread,
# and folds the per-chunk hash-tables together as they finish. Entry point: jello_superthreaded_hash.

# 2-bit code (0..3) for a nucleic acid.
function twobit(n::NucleicAcid)::UInt8
    bits = compatbits(n)
    return UInt8(trailing_zeros(bits))
end

# Translate a DNA/RNA k-mer in a single reading frame to a 5-bit amino-acid k-mer.
# Returns nothing if an in-frame stop codon is hit or the length is not a multiple of 3.
function translate(kmer::Kmer{Ab}, code::BioSequences.GeneticCode=ncbi_trans_table[1]) where {Ab<:Union{DNAAlphabet, RNAAlphabet}}
    bps = BioSequences.bits_per_symbol(BioSequences.BitsPerSymbol(AAAlphabet()))
    aa_sequence = AminoAcid[]
    for interval in Iterators.partition(1:length(kmer), 3)
        length(interval) != 3 && break
        code_idx = UInt64(0)
        for (i, k_i) in enumerate(interval)
            code_idx |= twobit(kmer[k_i]) << (4-(i-1)*2)
        end
        aa = code[code_idx]
        aa == AA_Term && return
        push!(aa_sequence, aa)
        
    end
    KP = length(aa_sequence)
    CP = Int64(ceil(bps*KP/64))
    pkmer = Kmer{AAAlphabet, KP, CP}(aa_sequence)
    return pkmer
end

# Chop a DNA/RNA sequence into its overlapping K-mers.
function k_merize(sequence::LongSequence{Ab}; K::Int) where {Ab<:Alphabet}
    length(sequence) < K && error("Read of size $(length(sequence)) too small for $K-mers")
    to_return = Kmer{Ab, K}[]
    for i in 1:(length(sequence)-K+1)
        push!(to_return, Kmer{Ab, K}(sequence[i:i+K-1]))
    end
    return to_return
end

# Chop a 5-bit amino-acid sequence into its overlapping K-mers.
function k_merize(sequence::LongAA; K::Int)
    length(sequence) < K && error("Read of size $(length(sequence)) too small for $K-mers")
    to_return = Kmer{AAAlphabet, K}[]
    for i in 1:(length(sequence)-K+1)
        push!(to_return, Kmer{AAAlphabet, K}(sequence[i:i+K-1]))
    end
    return to_return
end

## Fast rolling counter ##

# Allocation-free counter: rolls a 2-bit code one base at a time instead of allocating a
# Kmer per position (see ARCHITECTURE.md). `translate=false` emits the raw nucleotide code,
# `translate=true` folds it to a 5*(K/3)-bit AA code, bit-identical to `translate(k_merize(...))`.

# ASCII byte -> 2-bit code (A/a=0 C/c=1 G/g=2 T/t=3), 0xff for anything else.
const _NT2BIT = let t = fill(0xff, 256)
    for (c, v) in (('A', 0x00), ('C', 0x01), ('G', 0x02), ('T', 0x03))
        t[UInt8(c) + 1] = v
        t[UInt8(lowercase(c)) + 1] = v
    end
    t
end

# 6-bit codon (b1<<4 | b2<<2 | b3, same 2-bit order as _NT2BIT) -> 5-bit AAAlphabet code,
# 0xff on a stop codon. Built from the exact GeneticCode indexing the `translate` above uses.
const _CODON2AA5 = let t = Vector{UInt8}(undef, 64), gc = BioSequences.ncbi_trans_table[1]
    for c in 0:63
        aa = gc[UInt64(c)]
        t[c + 1] = aa == AA_Term ? 0xff : UInt8(BioSequences.encode(AAAlphabet(), aa))
    end
    t
end

const _STOP_KEY = typemax(UInt64)  # sentinel from _fold_codons for an in-frame stop

# Fold the K-nt window packed in the low 2K bits of `code` (5' base highest) into a
# 5*kk-bit AA code, first codon in the high bits. _STOP_KEY if any codon is a stop.
@inline function _fold_codons(code::UInt64, twoK::Int, kk::Int)
    aac = UInt64(0)
    @inbounds for j in 0:(kk - 1)
        cod = Int((code >> (twoK - 6 - 6j)) & 0x3f)
        a = _CODON2AA5[cod + 1]
        a == 0xff && return _STOP_KEY
        aac = (aac << 5) | a
    end
    return aac
end

# True if the read has any byte that is not A/C/G/T. Matches the old "skip read with N",
# and also catches other IUPAC codes that used to crash the whole chunk in LongSequence().
@inline function _has_nonacgt(l::String)
    @inbounds for p in 1:ncodeunits(l)
        _NT2BIT[codeunit(l, p) + 1] == 0xff && return true
    end
    return false
end

# ASCII byte -> its complement byte (A<->T, C<->G, case preserved), identity elsewhere.
# Only ever applied after `_has_nonacgt` has already passed, so the "elsewhere" branch never
# actually fires on real input -- kept total rather than partial so a caller can't crash on it.
const _COMPLEMENT_BYTE = let t = collect(UInt8, 0x00:0xff)
    for (a, b) in (('A', 'T'), ('T', 'A'), ('C', 'G'), ('G', 'C'),
                   ('a', 't'), ('t', 'a'), ('c', 'g'), ('g', 'c'))
        t[UInt8(a) + 1] = UInt8(b)
    end
    t
end

# Reverse complement of a raw ASCII read, byte-level (double_strand counting needs the
# antisense read before translation, not a k-mer-level complement -- see PAPER_TODO.md's C6
# for why the two aren't interchangeable once `translate=true` is in play).
@inline function _revcomp(l::String)
    n = ncodeunits(l)
    buf = Vector{UInt8}(undef, n)
    @inbounds for p in 1:n
        buf[n - p + 1] = _COMPLEMENT_BYTE[codeunit(l, p) + 1]
    end
    return String(buf)
end

## Cut-and-pad translated windows (pad=true) ##

#= Why: with a K-residue table, a peptide shorter than K is only counted from read windows that
continue K - L residues past it. Windows running into a stop codon, an N or the read's end were
dropped, so a peptide followed by a stop (C-terminal) was invisible and one near a read end was
undercounted (max(prefix, suffix) still loses 7-23% at K = 12 on 76 bp reads). pad=true keeps
those windows instead: cut at the stop / N / read end, write the stop marker (AA_Term) if it was a
stop, fill the rest with AA_Gap. Both are 5-bit codes translation never emits, so they can't
collide with a real residue. Every in-frame start then yields exactly one key, and a prefix range
query counts read occurrences of any peptide of length <= K exactly. Cut windows with fewer than
`min_res` real residues are dropped, nothing that short is an MHC-I ligand (8 is the floor).
Ns only cut the windows that reach them, the read itself is kept, so nothing beyond the windows
overlapping an N is lost (the Jellyfish convention, which the old whole-read drop wasn't). =#
const _PAD_AA5 = UInt8(BioSequences.encode(AAAlphabet(), AA_Gap))  # 27
const _STOP_AA5 = UInt8(BioSequences.encode(AAAlphabet(), AA_Term))  # 26
const _CODON_N = 0xfe  # codon touching a non-ACGT base

# Codon code starting at every position of `l` into `buf` (5-bit AA, 0xff stop, 0xfe N).
@inline function _codon_track!(buf::Vector{UInt8}, l::AbstractString)
    n = ncodeunits(l)
    length(buf) < n && resize!(buf, n)
    @inbounds for p in 1:(n - 2)
        a = _NT2BIT[codeunit(l, p) + 1]; b = _NT2BIT[codeunit(l, p + 1) + 1]; c = _NT2BIT[codeunit(l, p + 2) + 1]
        buf[p] = (a == 0xff || b == 0xff || c == 0xff) ? _CODON_N : _CODON2AA5[(Int(a) << 4 | Int(b) << 2 | Int(c)) + 1]
    end
    return n
end

# Count every cut-and-pad window of one strand into `hash`. kk residues per key.
function _count_padded!(hash::Dict{UInt64, UInt32}, l::AbstractString, kk::Int, min_res::Int, buf::Vector{UInt8})
    n = _codon_track!(buf, l)
    @inbounds for s in 1:(n - 2)
        key = UInt64(0)
        m = 0
        stop = false
        p = s
        while m < kk && p + 2 <= n
            c = buf[p]
            c == 0xff && (stop = true; break)
            c == _CODON_N && break
            key = (key << 5) | c
            m += 1
            p += 3
        end
        if m < kk
            m < min_res && continue
            key = (key << 5) | (stop ? _STOP_AA5 : _PAD_AA5)
            for _ in (m + 2):kk
                key = (key << 5) | _PAD_AA5
            end
        end
        hash[key] = get(hash, key, UInt32(0)) + UInt32(1)
    end
end

# Streams a bio file in fixed-size chunks, one spawned counting task per chunk, gated by a
# semaphore so the reader can't outrun the counters (see ARCHITECTURE.md). Blocks until done.
function chunk_stream(file::String, K::Int, merge_queue::Channel{Dict{UInt64, UInt32}},
                      chunking::Int=1_000_000; translate::Bool=false, double_strand::Bool=false,
                      pad::Bool=false, min_res::Int=8, cut_n::Bool=false,
                      max_inflight::Int=max(2, Threads.nthreads()), verbose::Bool=false)
    counting_tasks = Task[]
    gate = Base.Semaphore(max_inflight)
    inflight = Threads.Atomic{Int}(0)
    current_chunk = String[]
    sizehint!(current_chunk, chunking)
    i = 0
    io = stream(file)

    spawn_chunk! = function (chunk)
        Base.acquire(gate)
        Threads.atomic_add!(inflight, 1)
        push!(counting_tasks, Threads.@spawn begin
            try
                count_kmers(chunk, K, merge_queue; translate = translate, double_strand = double_strand,
                            pad = pad, min_res = min_res, cut_n = cut_n)
            finally
                Threads.atomic_sub!(inflight, 1)
                Base.release(gate)
            end
        end)
    end

    progress = ProgressUnknown(desc = "Processing $chunking read chunks...")
    for seq in io
        push!(current_chunk, seq)
        i += 1
        if i % chunking == 0
            let chunk = current_chunk
                spawn_chunk!(chunk)
            end
            current_chunk = String[]
            sizehint!(current_chunk, chunking)
        end
        !verbose && next!(progress; showvalues = [
            ("running counting tasks", inflight[]),
            ("items in merge queue", merge_queue.n_avail_items),
            ("chunks sent", i ÷ chunking),
        ])
    end

    isempty(current_chunk) || spawn_chunk!(current_chunk)
    wait.(counting_tasks)
    finish!(progress)
end

# Count one chunk of reads and drop the hash-table onto merge_queue. `translate=false`
# counts raw nucleotide K-mers, `translate=true` counts their in-frame AA (K/3)-mers.
# `double_strand=true` also counts each read's reverse complement -- the only point this can
# be done cheaply: once `translate=true` has folded a window down to an AA code, there is no
# way back to "the" antisense peptide (codon degeneracy makes translation many-to-one), so
# the antisense pass has to happen here, on the raw read, before translation, not as a
# lookup-time trick on the finished table (see PAPER_TODO.md's C6 row for the discordance
# case this was designed to fix, and why a query-time fix doesn't work for AA-mode tables).
# Reads with any non-ACGT base are skipped whole (both strands, so no revcomp is attempted on
# something `_has_nonacgt` already rejected). Errors are logged and the partial table is
# still enqueued.
function count_kmers(chunk::Vector{String}, K::Int, merge_queue::Channel{Dict{UInt64, UInt32}};
                     translate::Bool=false, double_strand::Bool=false, pad::Bool=false,
                     min_res::Int=8, cut_n::Bool=false, verbose::Bool=false)
    hash = Dict{UInt64, UInt32}()
    if pad
        # cut-and-pad mode: never builds a nucleotide window code, so K is only bounded by the
        # 64-bit AA key (5 bits x K/3 residues, K <= 36)
        translate || error("pad=true needs translate=true")
        K % 3 == 0 || error("pad=true needs K divisible by 3, got $K")
        kk = K ÷ 3
        5kk <= 64 || error("K=$K too large for a 64-bit AA code")
        1 <= min_res <= kk || error("min_res=$min_res outside 1..$kk")
        buf = UInt8[]
        try
            @inbounds for l in chunk
                _count_padded!(hash, l, kk, min_res, buf)
                double_strand && _count_padded!(hash, _revcomp(l), kk, min_res, buf)
            end
        catch e
            @error "counting thread task crashed during hash building" exception=(e, catch_backtrace())
        end
        put!(merge_queue, hash)
        return
    end
    twoK = 2K
    twoK <= 64 || error("K=$K too large for a 64-bit nucleotide code")
    translate && (5 * (K ÷ 3) <= 64 || error("K=$K too large for a 64-bit AA code"))
    kmer_mask = twoK == 64 ? typemax(UInt64) : (UInt64(1) << twoK) - UInt64(1)
    kk = translate ? K ÷ 3 : K

    count_strand! = function (l::String)
        code = UInt64(0)
        valid = 0
        @inbounds for p in 1:ncodeunits(l)
            b = _NT2BIT[codeunit(l, p) + 1]
            if b == 0xff  # only reachable with cut_n: a non-ACGT base restarts the window
                code = UInt64(0); valid = 0
                continue
            end
            code = ((code << 2) | b) & kmer_mask
            valid += 1
            valid < K && continue
            if translate
                key = _fold_codons(code, twoK, kk)
                key == _STOP_KEY && continue
            else
                key = code
            end
            hash[key] = get(hash, key, UInt32(0)) + UInt32(1)
        end
    end

    try
        @inbounds for l in chunk
            # cut_n = Jellyfish convention: the read is kept and only windows touching a
            # non-ACGT base are lost. The default still drops the whole read.
            (ncodeunits(l) < K || (!cut_n && _has_nonacgt(l))) && continue
            count_strand!(l)
            double_strand && count_strand!(_revcomp(l))
        end
    catch e
        @error "counting thread task crashed during hash building" exception=(e, catch_backtrace())
    end
    try
        put!(merge_queue, hash)
    catch e
        @error "counting thread task crashed during merge queue put" exception=(e, catch_backtrace())
    end
end

"""
    jello_superthreaded_hash(fastq, K, chunking=1_000_000, queue_size=128;
                             translate=false, double_strand=false, pad=false, min_res=8,
                             max_inflight=nthreads(), verbose=false)
        -> Dict{UInt64, UInt32}

Count k-mers in `fastq` and return a map from a k-mer's raw bit-encoding to its count.
`K` is always the nucleotide k-mer length. With `translate=false` (default) the keys are
raw `K`-nt codes (`Kmer{DNAAlphabet{2}, K, 1}.data[1]`); with `translate=true` they are the
in-frame amino-acid `K÷3`-mer codes (`Kmer{AAAlphabet, K÷3, 1}.data[1]`), stop codons
dropped. `double_strand=true` additionally counts each read's reverse complement, for
libraries where the sequenced strand of a fragment isn't the transcript's coding strand
(unstranded: roughly half of coverage; reverse-stranded protocols: almost all of it) --
without this, `translate=true` counting only ever sees whichever strand happened to be
sequenced as-is, since translating a read is not something a query can undo afterwards
(unlike raw nucleotide k-mers, an amino-acid k-mer has no cheap "complement" to look up
alongside it once counted). Reads are counted per chunk on separate threads while a pairer
task folds the finished per-chunk tables together in a binary tree. `chunking` sets reads
per chunk, `queue_size` the merge-queue depth, `max_inflight` the cap on concurrent counting
tasks so the reader cannot outrun the counters.

`pad=true` (needs `translate=true`) switches to cut-and-pad windows: a window that runs into a
stop codon, an N or the read's end is kept, cut there and filled with `AA_Term` (if a stop) then
`AA_Gap`, as long as it has at least `min_res` real residues. Reads with Ns are no longer skipped
whole. Every in-frame start yields one key, so prefix queries count read occurrences of a
peptide exactly (see `_count_padded!`). K can go up to 36 nt (12 residues) in this mode.
"""
function jello_superthreaded_hash(fastq::String, K::Int, chunking::Int=1_000_000, queue_size::Int=128;
                                  translate::Bool=false, double_strand::Bool=false,
                                  pad::Bool=false, min_res::Int=8, cut_n::Bool=false,
                                  max_inflight::Int=max(2, Threads.nthreads()),
                                  verbose::Bool=false)
    Hash_Type = Dict{UInt64, UInt32}
    merge_queue = Channel{Hash_Type}(queue_size)
    paired = Hash_Type[]
    signal = Channel{Nothing}(Inf)
    inflight = Threads.Atomic{Int64}(0)
    n_taken = Threads.Atomic{Int64}(0); n_spawned = Threads.Atomic{Int64}(0); n_merged = Threads.Atomic{Int64}(0)

    pairer = @async try
        for child_hash in merge_queue
            Threads.atomic_add!(n_taken, 1)
            push!(paired, child_hash)
            if length(paired) >= 2
                left, right = pop!(paired), pop!(paired)
                # `task` is intentionally not retained: keeping every spawned Task alive in a
                # growing vector (the previous design) is what held `left`/`right` reachable
                # long after their merge finished, since a Task's closure isn't freed just
                # because it completed -- only because nothing still references the Task
                # itself. That leak scaled with how many merges a single deep sample needed
                # and was the real cause of the C8 ovarian tumor build's repeated OOMs
                # (1TB still wasn't enough), not undersized memory requests. `inflight`
                # already tracks live merge tasks for the progress display below.
                # inflight is bumped here, before the spawn. Bumping it inside the task left a
                # window (task spawned, not yet scheduled) where the wait loop below saw
                # inflight == 0, an empty queue and one table in `paired`, and returned early,
                # silently dropping that merge. That lost ~90% of one GTEx sample's k-mers.
                Threads.atomic_add!(inflight, 1)
                Threads.atomic_add!(n_spawned, 1)
                @spawn begin
                    try
                        merged = merge(+, left, right)
                        put!(merge_queue, merged)
                        Threads.atomic_add!(n_merged, 1)
                    catch e
                        @error "merge task crashed" exception=(e, catch_backtrace())
                    finally
                        Threads.atomic_sub!(inflight, 1)
                        put!(signal, nothing)
                    end
                end
            end
        end
    catch e
        @error "Pairer task crashed" exception=(e, catch_backtrace())
    end

    chunk_stream(fastq, K, merge_queue, chunking; translate = translate, double_strand = double_strand,
                 pad = pad, min_res = min_res, cut_n = cut_n, max_inflight = max_inflight, verbose = verbose)

    chunk_stream_done = true
    progress = ProgressUnknown(desc = "Counting tasks done. Waiting on merger tasks to complete...")
    last_state = (-1, -1, -1, -1, -1, -1); last_change = time()
    while inflight[] != 0 || merge_queue.n_avail_items != 0 || length(paired) != 1
        # nothing was ever counted (empty input, e.g. a missing CRAM): the loop would wait forever
        if n_taken[] == 0 && inflight[] == 0 && merge_queue.n_avail_items == 0 && isempty(paired) && chunk_stream_done
            push!(paired, Hash_Type())
            break
        end
        isready(signal) ? take!(signal) : sleep(0.05)
        # watchdog: an unchanged state for 2 minutes is a hang, say what the pairer is doing
        st = (inflight[], merge_queue.n_avail_items, length(paired), n_taken[], n_spawned[], n_merged[])
        if st != last_state
            last_state = st; last_change = time()
        elseif time() - last_change > 120
            @warn "jello wait loop stalled" inflight=st[1] queued=st[2] paired=st[3] taken=st[4] spawned=st[5] merged=st[6] pairer_done=istaskdone(pairer) pairer_failed=istaskfailed(pairer) queue_open=isopen(merge_queue)
            last_change = time()
        end
        !verbose && next!(progress; showvalues=[
            ("active merging tasks", inflight[]),
            ("items in merge queue", merge_queue.n_avail_items),
            ("tables waiting to pair", length(paired)),
        ])
    end
    close(merge_queue)
    wait(pairer)
    finish!(progress)
    return pop!(paired)
end
