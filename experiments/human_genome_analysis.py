#!/usr/bin/env python3
"""Human genome repeat & branch-point analysis for SBH feasibility.

Downloads GRCh38, builds de Bruijn graph using integer-encoded k-mers,
characterizes repeats, and computes the minimum hybrid probe set.

Memory-efficient: encodes k-mers as 64-bit integers (2 bits/base).
Requires ~40-60 GB RAM for k=20 on the full human genome.

Run: python3 -u human_genome_analysis.py
"""

import gzip
import math
import os
import struct
import sys
import time
import urllib.request
from collections import defaultdict
from pathlib import Path

import numpy as np

CACHE_DIR = Path(__file__).parent / ".cache"
CACHE_DIR.mkdir(exist_ok=True)

# GRCh38 primary assembly (no alts/patches)
GENOME_URL = "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_genomic.fna.gz"
GENOME_PATH = CACHE_DIR / "grch38.fna.gz"

BASE_MAP = {'A': 0, 'C': 1, 'G': 2, 'T': 3}
INT_TO_BASE = {0: 'A', 1: 'C', 2: 'G', 3: 'T'}


def download_genome():
    """Download human reference genome if not cached."""
    if GENOME_PATH.exists():
        size_mb = GENOME_PATH.stat().st_size / 1e6
        print(f"  Genome cached: {GENOME_PATH} ({size_mb:.0f} MB)")
        return
    print(f"  Downloading GRCh38 from NCBI (~900 MB)...")
    t0 = time.time()
    urllib.request.urlretrieve(GENOME_URL, GENOME_PATH)
    elapsed = time.time() - t0
    size_mb = GENOME_PATH.stat().st_size / 1e6
    print(f"  Downloaded: {size_mb:.0f} MB in {elapsed:.0f}s")


def load_chromosomes() -> dict[str, str]:
    """Load primary assembly chromosome sequences from gzipped FASTA.

    Only loads sequences with NC_ accessions (assembled chromosomes).
    Skips alt scaffolds (NT_, NW_ accessions).
    """
    print("  Loading chromosomes from FASTA...")
    print("  (Only primary assembly NC_ accessions)", flush=True)
    t0 = time.time()
    chromosomes = {}
    current_name = None
    current_seq = []
    skip_current = False

    with gzip.open(GENOME_PATH, 'rt') as f:
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                # Save previous
                if current_name and current_seq and not skip_current:
                    seq = "".join(current_seq).upper()
                    seq = "".join(c for c in seq if c in "ACGT")
                    chromosomes[current_name] = seq
                    print(f"    {current_name}: {len(seq):,} bp", flush=True)

                # Parse header
                header = line[1:].split()[0]
                desc = line[1:]

                # Only keep NC_ accessions (primary assembled chromosomes)
                skip_current = not header.startswith("NC_")

                # Extract chromosome name from description
                current_name = header
                if not skip_current:
                    if 'chromosome' in desc.lower():
                        parts = desc.lower().split('chromosome')
                        if len(parts) > 1:
                            chrom_part = parts[1].strip().split(',')[0].split()[0]
                            current_name = f"chr{chrom_part}"
                    elif 'mitochondrion' in desc.lower():
                        current_name = "chrMT"

                current_seq = []
            else:
                if not skip_current:
                    current_seq.append(line)

    # Don't forget the last chromosome
    if current_name and current_seq and not skip_current:
        seq = "".join(current_seq).upper()
        seq = "".join(c for c in seq if c in "ACGT")
        chromosomes[current_name] = seq
        print(f"    {current_name}: {len(seq):,} bp", flush=True)

    elapsed = time.time() - t0
    total_bp = sum(len(s) for s in chromosomes.values())
    print(f"  Loaded {len(chromosomes)} sequences, {total_bp:,} bp total ({elapsed:.0f}s)")
    return chromosomes


def encode_kmer(seq: str) -> int:
    """Encode a k-mer as a 64-bit integer (2 bits per base)."""
    val = 0
    for c in seq:
        val = (val << 2) | BASE_MAP[c]
    return val


def decode_kmer(val: int, k: int) -> str:
    """Decode a 64-bit integer back to a k-mer string."""
    bases = []
    for _ in range(k):
        bases.append(INT_TO_BASE[val & 3])
        val >>= 2
    return "".join(reversed(bases))


def build_kmer_array(genome: str, k: int) -> np.ndarray:
    """Build sorted array of encoded k-mers from a genome string.

    Uses a rolling hash for efficiency.
    """
    L = len(genome)
    n_kmers = L - k + 1
    if n_kmers <= 0:
        return np.array([], dtype=np.uint64)

    # Build array using rolling encoding
    kmers = np.zeros(n_kmers, dtype=np.uint64)
    mask = (1 << (2 * k)) - 1

    # Encode first k-mer
    val = 0
    for j in range(k):
        b = BASE_MAP.get(genome[j])
        if b is None:
            val = 0  # Skip non-ACGT
        val = (val << 2) | (b if b is not None else 0)
    kmers[0] = val & mask

    # Rolling hash for the rest
    for i in range(1, n_kmers):
        b = BASE_MAP.get(genome[i + k - 1])
        if b is None:
            b = 0
        val = ((val << 2) | b) & mask
        kmers[i] = val

    return kmers


def analyze_genome(chromosomes: dict[str, str], k: int):
    """Full analysis: build spectrum, find branch points, characterize repeats."""

    print(f"\n{'=' * 70}")
    print(f"ANALYSIS AT k = {k}")
    print(f"{'=' * 70}")

    # ── Phase 1: Build global k-mer spectrum ──────────────────────────
    print(f"\nPhase 1: Building k-mer spectrum...")
    t0 = time.time()

    # Collect all k-mers from all chromosomes
    all_kmers_list = []
    total_bp = 0
    for name, seq in sorted(chromosomes.items()):
        kmers = build_kmer_array(seq, k)
        all_kmers_list.append(kmers)
        total_bp += len(seq)
        print(f"  {name}: {len(seq):,} bp -> {len(kmers):,} k-mers", flush=True)

    print(f"  Concatenating arrays...", flush=True)
    all_kmers = np.concatenate(all_kmers_list)
    del all_kmers_list  # Free memory
    print(f"  Total k-mers: {len(all_kmers):,}", flush=True)

    print(f"  Sorting {len(all_kmers):,} k-mers...", flush=True)
    all_kmers.sort()
    elapsed = time.time() - t0
    print(f"  Sorted in {elapsed:.0f}s")

    # Count unique k-mers
    print(f"  Counting unique k-mers...", flush=True)
    # Find positions where value changes
    diffs = np.diff(all_kmers)
    change_pos = np.nonzero(diffs)[0]
    n_unique = len(change_pos) + 1
    print(f"  Unique {k}-mers: {n_unique:,}")
    print(f"  Total {k}-mers:  {len(all_kmers):,}")
    repeat_rate = 1.0 - n_unique / len(all_kmers)
    print(f"  Repeat rate: {repeat_rate*100:.2f}%")

    # ── Phase 2: Find repeated k-mers and their frequencies ──────────
    print(f"\nPhase 2: Identifying repeated k-mers...")
    t0 = time.time()

    # Count frequency of each unique k-mer
    # Positions of unique k-mers start at 0 and each change_pos+1
    unique_starts = np.concatenate([[0], change_pos + 1])
    unique_ends = np.concatenate([change_pos + 1, [len(all_kmers)]])
    frequencies = unique_ends - unique_starts

    # Frequency distribution
    freq_counts = defaultdict(int)
    max_freq = 0
    n_repeated = 0
    for f in frequencies:
        if f > 1:
            n_repeated += 1
            freq_counts[min(int(f), 1000)] += 1  # Cap at 1000 for display
        if f > max_freq:
            max_freq = int(f)

    print(f"  Repeated k-mers: {n_repeated:,} ({n_repeated/n_unique*100:.2f}%)")
    print(f"  Max frequency: {max_freq:,}")

    # Free the large sorted array — we'll need memory for next phase
    unique_kmer_values = all_kmers[unique_starts]
    unique_kmer_freqs = frequencies
    del all_kmers, diffs, change_pos, unique_starts, unique_ends, frequencies

    elapsed = time.time() - t0
    print(f"  Done in {elapsed:.0f}s")

    # Frequency histogram
    print(f"\n  Frequency distribution of repeated k-mers:")
    hist_buckets = [(2, 2), (3, 5), (6, 10), (11, 50), (51, 100),
                    (101, 500), (501, 1000), (1001, 100000)]
    print(f"  {'Frequency':>15}  {'K-mers':>12}")
    for lo, hi in hist_buckets:
        mask = (unique_kmer_freqs >= lo) & (unique_kmer_freqs <= hi)
        count = int(np.sum(mask))
        if count > 0:
            if lo == hi:
                print(f"  {lo:>15}x  {count:>12,}")
            else:
                print(f"  {lo:>7}-{hi:<7}x  {count:>12,}")

    # ── Phase 3: Find branch points ──────────────────────────────────
    print(f"\nPhase 3: Finding branch points...")
    t0 = time.time()

    # A branch point is a (k-1)-mer with multiple distinct successors.
    # From the k-mer perspective: group k-mers by their prefix ((k-1)-mer).
    # If a prefix has k-mers ending in different bases, it's a branch point.

    # We can compute this from the sorted unique k-mer array.
    # Two k-mers share a prefix iff they differ only in the last 2 bits.
    prefix_mask = ((1 << (2 * k)) - 1) ^ 3  # Zero out last 2 bits
    prefixes = unique_kmer_values >> 2  # Shift right 2 = remove last base

    # Actually, let's compute prefix from the k-mer: prefix = kmer >> 2
    # And suffix_base = kmer & 3
    # Group by prefix, count distinct suffix bases

    # Sort by prefix (already nearly sorted since k-mers are sorted)
    prefix_order = np.argsort(prefixes, kind='mergesort')
    sorted_prefixes = prefixes[prefix_order]
    sorted_suffix_bases = (unique_kmer_values[prefix_order] & 3).astype(np.uint8)

    # Find prefix groups
    prefix_diffs = np.diff(sorted_prefixes)
    prefix_changes = np.nonzero(prefix_diffs)[0]
    prefix_starts = np.concatenate([[0], prefix_changes + 1])
    prefix_ends = np.concatenate([prefix_changes + 1, [len(sorted_prefixes)]])

    # Count successors for each prefix
    n_branch_points = 0
    branch_degrees = defaultdict(int)
    branch_point_prefixes = []  # (prefix_value, degree, total_kmer_freq)

    for i in range(len(prefix_starts)):
        start = prefix_starts[i]
        end = prefix_ends[i]
        n_successors = end - start  # Number of distinct k-mers with this prefix
        if n_successors > 1:
            n_branch_points += 1
            branch_degrees[int(n_successors)] += 1
            # Sum frequencies of all k-mers with this prefix
            indices = prefix_order[start:end]
            total_freq = int(np.sum(unique_kmer_freqs[indices]))
            prefix_val = int(sorted_prefixes[start])
            branch_point_prefixes.append((prefix_val, n_successors, total_freq))

        if i % 1_000_000 == 0 and i > 0:
            print(f"  Processed {i:,} / {len(prefix_starts):,} prefix groups...", flush=True)

    elapsed = time.time() - t0
    print(f"\n  Branch points (unique (k-1)-mers): {n_branch_points:,}")
    print(f"  Computed in {elapsed:.0f}s")

    # Total branch-point instances (sum of frequencies)
    total_instances = sum(freq for _, _, freq in branch_point_prefixes)
    print(f"  Branch-point instances in genome: {total_instances:,}")

    print(f"\n  Degree distribution:")
    for deg in sorted(branch_degrees.keys()):
        count = branch_degrees[deg]
        pct = count / n_branch_points * 100
        print(f"    Degree {deg}: {count:>10,}  ({pct:.1f}%)")

    # ── Phase 4: Estimate repeat lengths ──────────────────────────────
    # For a full characterization we'd need positional data per chromosome.
    # That's very memory-intensive. Instead, estimate from k-mer frequencies.
    print(f"\nPhase 4: Estimating repeat characteristics...")

    # The number of branch-point instances tells us how many times the
    # reconstructor faces an ambiguous choice.
    # For probe design, we need the repeat LENGTH to know how long
    # targeted probes must be.

    # We can estimate repeat lengths by sampling some branch points
    # and measuring the actual repeat extent in the genome.
    print(f"  Sampling branch points for repeat length estimation...")
    t0 = time.time()

    # Sample up to 5000 branch points
    sample_size = min(5000, len(branch_point_prefixes))
    # Sort by total frequency (hardest first)
    branch_point_prefixes.sort(key=lambda x: x[2], reverse=True)
    sample = branch_point_prefixes[:sample_size]

    # For each sampled branch point, find its positions in the genome
    # and measure the repeat extent
    # Build a lookup set of branch-point prefix values
    sample_prefix_set = {p[0] for p in sample}

    # For repeat length estimation, we process the first few chromosomes
    # and measure how far the exact match extends around each branch point
    repeat_lengths = []
    positions_found = 0

    for chrom_name, chrom_seq in sorted(chromosomes.items()):
        if positions_found >= 20000:
            break

        L = len(chrom_seq)
        # For each position, check if its (k-1)-mer prefix is a branch point
        prefix_positions = defaultdict(list)  # prefix_val -> [positions]

        for i in range(L - k + 1):
            kmer_str = chrom_seq[i:i + k]
            prefix_str = kmer_str[:-1]
            prefix_val = encode_kmer(prefix_str)
            if prefix_val in sample_prefix_set:
                prefix_positions[prefix_val].append(i)

        # For each branch-point prefix with multiple positions, measure repeat length
        for prefix_val, positions in prefix_positions.items():
            if len(positions) < 2:
                continue

            # Measure repeat length between first two occurrences
            for idx_a in range(min(len(positions), 3)):
                for idx_b in range(idx_a + 1, min(len(positions), 4)):
                    pos_a = positions[idx_a]
                    pos_b = positions[idx_b]

                    # Check they have different successors (true branch)
                    if pos_a + k - 1 >= L or pos_b + k - 1 >= L:
                        continue
                    if chrom_seq[pos_a + k - 1] == chrom_seq[pos_b + k - 1]:
                        continue  # Same successor — not a real branch between these two

                    # Extend left
                    left_match = 0
                    while (pos_a - left_match - 1 >= 0 and
                           pos_b - left_match - 1 >= 0 and
                           chrom_seq[pos_a - left_match - 1] == chrom_seq[pos_b - left_match - 1]):
                        left_match += 1
                        if left_match > 50000:  # Cap at 50Kbp
                            break

                    # Extend right (past the branch point)
                    right_match = 0
                    while (pos_a + k - 1 + right_match < L and
                           pos_b + k - 1 + right_match < L and
                           chrom_seq[pos_a + k - 1 + right_match] == chrom_seq[pos_b + k - 1 + right_match]):
                        right_match += 1
                        if right_match > 50000:
                            break

                    repeat_len = left_match + (k - 1) + right_match
                    repeat_lengths.append(repeat_len)
                    positions_found += 1

                    if positions_found >= 20000:
                        break
                if positions_found >= 20000:
                    break
            if positions_found >= 20000:
                break

        print(f"  {chrom_name}: found {positions_found:,} repeat measurements", flush=True)

    elapsed = time.time() - t0
    print(f"  Measured {len(repeat_lengths):,} repeat lengths in {elapsed:.0f}s")

    if repeat_lengths:
        repeat_lengths.sort()
        rl = repeat_lengths
        print(f"\n  Repeat length distribution (sampled):")
        print(f"    Min:    {rl[0]:>10,} bp")
        print(f"    25th:   {rl[len(rl)//4]:>10,} bp")
        print(f"    Median: {rl[len(rl)//2]:>10,} bp")
        print(f"    75th:   {rl[3*len(rl)//4]:>10,} bp")
        print(f"    Mean:   {sum(rl)/len(rl):>10,.0f} bp")
        print(f"    Max:    {rl[-1]:>10,} bp")

        # Histogram
        buckets = [(19, 25), (25, 50), (50, 100), (100, 200), (200, 300),
                   (300, 500), (500, 1000), (1000, 2000), (2000, 5000),
                   (5000, 10000), (10000, 50000)]
        print(f"\n  {'Repeat Length':>20}  {'Count':>8}  {'Cumulative %':>14}")
        cum = 0
        for lo, hi in buckets:
            count = sum(1 for r in rl if lo <= r < hi)
            cum += count
            pct = cum / len(rl) * 100
            print(f"  {lo:>6} - {hi:<6} bp    {count:>8,}  {pct:>13.1f}%")

        # Minimum probe length distribution
        min_probe_lens = [r + 1 for r in rl]
        print(f"\n  Branches resolved by probe length (sampled):")
        print(f"  {'Max Probe':>12}  {'Resolved':>10}  {'Cumulative %':>14}")
        for max_len in [20, 25, 30, 50, 100, 200, 300, 500, 1000, 2000, 5000, 10000]:
            resolved = sum(1 for p in min_probe_lens if p <= max_len)
            pct = resolved / len(min_probe_lens) * 100
            print(f"  {max_len:>8} bp    {resolved:>10,}  {pct:>13.1f}%")

    # ── Phase 5: Probe set estimate ───────────────────────────────────
    print(f"\n{'=' * 70}")
    print("PROBE SET ESTIMATE FOR HUMAN GENOME")
    print(f"{'=' * 70}\n")

    print(f"  LAYER 1: Short probes (k={k})")
    print(f"    Unique k-mers:  {n_unique:>15,}")
    print(f"    Length:          {k:>15} bp each")
    print()

    print(f"  LAYER 2: Targeted probes (branch-point resolution)")
    print(f"    Branch points:  {n_branch_points:>15,} unique")
    print(f"    Instances:      {total_instances:>15,} in genome")
    print(f"    Estimated probes needed: ~{total_instances:,}")
    print()

    total_probes = n_unique + total_instances
    print(f"  TOTAL ESTIMATED PROBES: {total_probes:,}")
    print()

    print(f"  CHIP FEASIBILITY:")
    print(f"    Affymetrix (6.5M):   {'OK' if total_probes <= 6_500_000 else 'TOO MANY -- needs ' + f'{total_probes/6_500_000:.0f} chips'}")
    print(f"    Illumina Infinium (2M): {'OK' if total_probes <= 2_000_000 else 'TOO MANY'}")
    print()

    # Assembly quality estimates
    if repeat_lengths:
        print(f"  HYBRID ASSEMBLY QUALITY ESTIMATE:")
        print(f"  (Probes resolve branch points; Evo2 at 65.6% on unresolvable)")
        print(f"  {'Max Probe':>12}  {'% Resolved':>12}  {'Remaining':>12}  {'Eff. Accuracy':>14}  {'Avg Contig':>12}")
        for max_len in [50, 100, 200, 300, 500, 1000, 5000]:
            pct_resolved = sum(1 for r in rl if r + 1 <= max_len) / len(rl)
            remaining = int(total_instances * (1 - pct_resolved))
            if remaining > 0:
                wrong = remaining * 0.344
                eff_acc = (total_instances - wrong) / total_instances * 100
                avg_contig = total_bp / (wrong + 1)
            else:
                eff_acc = 100.0
                avg_contig = total_bp
            print(f"  {max_len:>8} bp    {pct_resolved*100:>11.1f}%  {remaining:>12,}  {eff_acc:>13.1f}%  {avg_contig:>11,.0f} bp")
    print()

    # ── Summary ───────────────────────────────────────────────────────
    print(f"\n{'=' * 70}")
    print("SUMMARY: HUMAN vs E. COLI")
    print(f"{'=' * 70}\n")
    print(f"  {'Metric':<30} {'E. coli':>15} {'Human':>15}")
    print(f"  {'─' * 60}")
    print(f"  {'Genome size':<30} {'4.6 Mbp':>15} {f'{total_bp/1e9:.1f} Gbp':>15}")
    print(f"  {'Unique k-mers':<30} {'4,541,745':>15} {f'{n_unique:,}':>15}")
    print(f"  {'Repeat rate':<30} {'2.14%':>15} {f'{repeat_rate*100:.2f}%':>15}")
    print(f"  {'Branch points (unique)':<30} {'1,390':>15} {f'{n_branch_points:,}':>15}")
    print(f"  {'Branch instances':<30} {'5,662':>15} {f'{total_instances:,}':>15}")
    if repeat_lengths:
        med_repeat = rl[len(rl)//2]
        print(f"  {'Median repeat length':<30} {'25 bp':>15} {f'{med_repeat:,} bp':>15}")
    print()


def main():
    print("\n=== HUMAN GENOME SBH FEASIBILITY ANALYSIS ===\n")

    print("Step 1: Download genome...")
    download_genome()

    print("\nStep 2: Load chromosomes...")
    chromosomes = load_chromosomes()

    print("\nStep 3: Analyze at k=20...")
    analyze_genome(chromosomes, k=20)

    print("\n=== ANALYSIS COMPLETE ===\n")


if __name__ == "__main__":
    main()
