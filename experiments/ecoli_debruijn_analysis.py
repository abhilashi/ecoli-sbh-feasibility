#!/usr/bin/env python3
"""The Feynman Experiment: measure the de Bruijn graph of E. coli K-12.

Downloads E. coli K-12 MG1655 (~4.6 Mbp), extracts k-mer spectra for
various k values, builds de Bruijn graphs, and measures:

1. How many branch points exist (where reconstruction is ambiguous)?
2. How much information does the spectrum destroy?
3. How badly do classical reconstructors fail?
4. What's the minimum "prior strength" an AI would need?

Run: uv run python experiments/ecoli_debruijn_analysis.py
"""
import gzip
import math
import sys
import time
from collections import defaultdict
from io import BytesIO
from pathlib import Path

import requests

NCBI_URL = (
    "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/"
    "GCF_000005845.2_ASM584v2/GCF_000005845.2_ASM584v2_genomic.fna.gz"
)
CACHE_PATH = Path(__file__).parent / ".cache" / "ecoli_k12.fasta"


# ── Download ────────────────────────────────────────────────────────────────

def download_ecoli() -> str:
    """Download E. coli K-12 MG1655 genome, return as uppercase string."""
    if CACHE_PATH.exists():
        print(f"  Using cached genome: {CACHE_PATH}")
        text = CACHE_PATH.read_text()
    else:
        print(f"  Downloading from NCBI...")
        resp = requests.get(NCBI_URL, timeout=120)
        resp.raise_for_status()
        text = gzip.decompress(resp.content).decode()
        CACHE_PATH.parent.mkdir(parents=True, exist_ok=True)
        CACHE_PATH.write_text(text)
        print(f"  Cached to {CACHE_PATH}")

    # Parse FASTA — concatenate all sequence lines
    lines = text.strip().split("\n")
    seq_lines = [l.strip() for l in lines if not l.startswith(">")]
    genome = "".join(seq_lines).upper()

    # Strip any non-ACGT characters
    clean = "".join(c for c in genome if c in "ACGT")
    if len(clean) < len(genome):
        print(f"  Stripped {len(genome) - len(clean)} non-ACGT chars")
    return clean


# ── De Bruijn Graph Analysis ────────────────────────────────────────────────

def analyze_debruijn(genome: str, k: int) -> dict:
    """Build de Bruijn graph from k-mer spectrum (set mode) and measure everything."""
    L = len(genome)
    total_kmers = L - k + 1

    # Extract k-mer spectrum (set mode — what SBH actually gives you)
    kmer_set = set()
    kmer_counts = defaultdict(int)
    for i in range(total_kmers):
        kmer = genome[i:i + k]
        kmer_set.add(kmer)
        kmer_counts[kmer] += 1

    unique_kmers = len(kmer_set)
    max_possible = min(4**k, total_kmers)
    repeat_rate = 1.0 - unique_kmers / total_kmers

    # Count k-mers that appear more than once
    repeated_kmers = sum(1 for c in kmer_counts.values() if c > 1)
    max_kmer_count = max(kmer_counts.values())

    # Build de Bruijn graph: (k-1)-mer nodes, k-mer edges (SET mode)
    graph = defaultdict(set)  # Using set — each edge appears once
    all_nodes = set()
    for kmer in kmer_set:
        prefix = kmer[:-1]
        suffix = kmer[1:]
        graph[prefix].add(suffix)
        all_nodes.add(prefix)
        all_nodes.add(suffix)

    # Compute degrees
    in_degree = defaultdict(int)
    out_degree = defaultdict(int)
    for prefix, suffixes in graph.items():
        out_degree[prefix] += len(suffixes)
        for s in suffixes:
            in_degree[s] += 1

    # Branch points: out-degree > 1
    branch_points = []
    for node in all_nodes:
        od = out_degree.get(node, 0)
        if od > 1:
            branch_points.append((node, od))

    # Merge points: in-degree > 1
    merge_points = []
    for node in all_nodes:
        ind = in_degree.get(node, 0)
        if ind > 1:
            merge_points.append((node, ind))

    # Branching factor distribution
    branch_factors = [od for _, od in branch_points]
    total_excess_choices = sum(bf - 1 for bf in branch_factors)  # Extra choices beyond "no choice"

    # Connected components (undirected)
    adj_undirected = defaultdict(set)
    for prefix, suffixes in graph.items():
        for s in suffixes:
            adj_undirected[prefix].add(s)
            adj_undirected[s].add(prefix)

    visited = set()
    components = 0
    for node in all_nodes:
        if node not in visited:
            components += 1
            stack = [node]
            while stack:
                n = stack.pop()
                if n not in visited:
                    visited.add(n)
                    stack.extend(adj_undirected[n] - visited)

    # Information theory
    genome_bits = 2 * L  # 4 bases = 2 bits each
    # Spectrum information: binary vector of length 4^k, n ones
    # I(spectrum) = log2(C(4^k, n)) ≈ n*log2(4^k/n) + (4^k-n)*log2(4^k/(4^k-n)) [entropy-based approx]
    possible_space = 4**k
    if unique_kmers > 0 and unique_kmers < possible_space:
        p = unique_kmers / possible_space
        # Shannon entropy of binary selection * number of positions
        spectrum_bits = possible_space * (-p * math.log2(p) - (1 - p) * math.log2(1 - p))
    elif unique_kmers == possible_space:
        spectrum_bits = 0  # No information — all k-mers present
    else:
        spectrum_bits = 0

    # More precise: log2(C(N, n)) using Stirling
    def log2_comb(N, n):
        if n == 0 or n == N:
            return 0
        # Stirling: log(n!) ≈ n*log(n) - n
        def log2_fact(x):
            if x <= 1:
                return 0
            return x * math.log2(x) - x * math.log2(math.e) + 0.5 * math.log2(2 * math.pi * x)
        return log2_fact(N) - log2_fact(n) - log2_fact(N - n)

    if possible_space <= 10**8:  # Only compute for reasonable sizes
        spectrum_bits_exact = log2_comb(possible_space, unique_kmers)
    else:
        spectrum_bits_exact = spectrum_bits  # Use entropy approx for huge spaces

    info_gap = genome_bits - spectrum_bits_exact

    # Log of total candidate paths (rough upper bound)
    # At each branch point with out-degree d, there are d choices
    # Total paths ≈ product of all branching factors
    log2_candidate_paths = sum(math.log2(od) for _, od in branch_points) if branch_points else 0

    return {
        "k": k,
        "genome_length": L,
        "total_kmer_positions": total_kmers,
        "unique_kmers": unique_kmers,
        "max_possible_kmers": max_possible,
        "possible_kmer_space": possible_space,
        "repeat_rate": repeat_rate,
        "repeated_kmers": repeated_kmers,
        "max_kmer_count": max_kmer_count,
        "nodes": len(all_nodes),
        "edges": unique_kmers,  # Set mode: one edge per unique k-mer
        "branch_points": len(branch_points),
        "merge_points": len(merge_points),
        "branch_factors": branch_factors,
        "total_excess_choices": total_excess_choices,
        "max_branching_factor": max(branch_factors) if branch_factors else 1,
        "components": components,
        "genome_bits": genome_bits,
        "spectrum_bits": spectrum_bits_exact,
        "info_gap_bits": info_gap,
        "log2_candidate_paths": log2_candidate_paths,
    }


# ── Reconstruction Test ─────────────────────────────────────────────────────

def test_reconstruction(genome: str, k: int, max_len: int | None = None) -> dict:
    """Run classical Eulerian reconstruction and measure quality.

    Uses a substring if max_len is set (full E. coli is too slow for edit distance).
    """
    if max_len:
        genome = genome[:max_len]

    L = len(genome)
    # Extract spectrum
    kmers = {genome[i:i + k] for i in range(L - k + 1)}
    signal = {"kmers": kmers, "k": k}

    # Import and run the Eulerian reconstructor
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "reconstructors"))
    from eulerian import EulerianReconstructor

    recon = EulerianReconstructor(strategy="contig", seed=42)
    t0 = time.time()
    result = recon.reconstruct(signal)
    elapsed = time.time() - t0

    # Simple metrics (no heavy alignment for large genomes)
    result_len = len(result)
    length_ratio = min(result_len, L) / max(result_len, L) if max(result_len, L) > 0 else 0

    # K-mer recovery: what fraction of original k-mers appear in reconstruction?
    result_kmers = {result[i:i + k] for i in range(max(0, len(result) - k + 1))}
    kmer_recovery = len(kmers & result_kmers) / len(kmers) if kmers else 0

    # Count contigs
    contigs = [c for c in result.split("N") if c] if result else []

    return {
        "genome_length": L,
        "reconstructed_length": result_len,
        "length_ratio": length_ratio,
        "kmer_recovery": kmer_recovery,
        "num_contigs": len(contigs),
        "longest_contig": max(len(c) for c in contigs) if contigs else 0,
        "n50": compute_n50(contigs),
        "elapsed_seconds": elapsed,
    }


def compute_n50(contigs: list[str]) -> int:
    """Compute N50 of contig list."""
    if not contigs:
        return 0
    lengths = sorted([len(c) for c in contigs], reverse=True)
    total = sum(lengths)
    running = 0
    for l in lengths:
        running += l
        if running >= total / 2:
            return l
    return lengths[-1]


# ── Display ─────────────────────────────────────────────────────────────────

def print_analysis(results: list[dict]):
    """Print analysis results as a clear table."""
    print("\n" + "=" * 90)
    print("DE BRUIJN GRAPH ANALYSIS — E. coli K-12 MG1655")
    print("=" * 90)

    genome_len = results[0]["genome_length"]
    print(f"\nGenome: E. coli K-12 MG1655 | Length: {genome_len:,} bp | {genome_len * 2:,} bits of information\n")

    # Table 1: K-mer spectrum stats
    print("─" * 90)
    print(f"{'k':>4} │ {'Unique k-mers':>14} │ {'of possible':>12} │ {'Repeat rate':>11} │ {'Repeated':>9} │ {'Max count':>9}")
    print("─" * 90)
    for r in results:
        pct_of_possible = r["unique_kmers"] / r["possible_kmer_space"] * 100
        print(
            f"{r['k']:>4} │ {r['unique_kmers']:>14,} │ "
            f"{pct_of_possible:>10.1f}% │ {r['repeat_rate']:>10.1%} │ "
            f"{r['repeated_kmers']:>9,} │ {r['max_kmer_count']:>9,}"
        )
    print()

    # Table 2: Graph structure
    print("─" * 90)
    print(f"{'k':>4} │ {'Nodes':>10} │ {'Edges':>10} │ {'Branch pts':>10} │ {'Merge pts':>10} │ {'Components':>10} │ {'Max branch':>10}")
    print("─" * 90)
    for r in results:
        print(
            f"{r['k']:>4} │ {r['nodes']:>10,} │ {r['edges']:>10,} │ "
            f"{r['branch_points']:>10,} │ {r['merge_points']:>10,} │ "
            f"{r['components']:>10,} │ {r['max_branching_factor']:>10}"
        )
    print()

    # Table 3: Information theory
    print("─" * 90)
    print(f"{'k':>4} │ {'Genome bits':>14} │ {'Spectrum bits':>14} │ {'Gap (bits)':>14} │ {'Gap %':>8} │ {'log₂(paths)':>14}")
    print("─" * 90)
    for r in results:
        gap_pct = r["info_gap_bits"] / r["genome_bits"] * 100 if r["genome_bits"] > 0 else 0
        print(
            f"{r['k']:>4} │ {r['genome_bits']:>14,} │ {r['spectrum_bits']:>14,.0f} │ "
            f"{r['info_gap_bits']:>14,.0f} │ {gap_pct:>7.1f}% │ {r['log2_candidate_paths']:>14,.1f}"
        )
    print()

    # Table 4: Branching factor distribution
    print("─" * 90)
    print("BRANCHING FACTOR DISTRIBUTION")
    print("─" * 90)
    for r in results:
        bf = r["branch_factors"]
        if not bf:
            print(f"  k={r['k']}: No branch points (perfect reconstruction possible)")
            continue
        dist = defaultdict(int)
        for f in bf:
            dist[f] += 1
        dist_str = ", ".join(f"degree-{d}: {n}" for d, n in sorted(dist.items()))
        print(f"  k={r['k']:>2}: {r['branch_points']:,} branch points — {dist_str}")
        print(f"         Total excess choices: {r['total_excess_choices']:,} | "
              f"≈ 2^{r['log2_candidate_paths']:.0f} candidate paths")
    print()


def print_reconstruction(results: list[dict], k_values: list[int]):
    """Print reconstruction test results."""
    print("─" * 90)
    print("CLASSICAL RECONSTRUCTION (Eulerian contig assembly)")
    print("─" * 90)
    print(f"{'k':>4} │ {'Genome':>10} │ {'Reconst':>10} │ {'Len ratio':>10} │ {'K-mer recov':>11} │ {'Contigs':>8} │ {'Longest':>10} │ {'N50':>10} │ {'Time':>8}")
    print("─" * 90)
    for k, r in zip(k_values, results):
        print(
            f"{k:>4} │ {r['genome_length']:>10,} │ {r['reconstructed_length']:>10,} │ "
            f"{r['length_ratio']:>10.3f} │ {r['kmer_recovery']:>10.1%} │ "
            f"{r['num_contigs']:>8,} │ {r['longest_contig']:>10,} │ {r['n50']:>10,} │ "
            f"{r['elapsed_seconds']:>7.2f}s"
        )
    print()


# ── Main ────────────────────────────────────────────────────────────────────

def main():
    print("\n🔬 THE FEYNMAN EXPERIMENT")
    print("Can AI-guided SBH reconstruct real genomes? Let's measure.\n")

    # Step 1: Get the genome
    print("Step 1: Download E. coli K-12 MG1655")
    genome = download_ecoli()
    print(f"  Genome length: {len(genome):,} bp")
    print(f"  GC content: {(genome.count('G') + genome.count('C')) / len(genome):.1%}")
    print()

    # Step 2: Analyze de Bruijn graphs for various k
    k_values = [6, 8, 10, 12, 15, 20, 25, 31]
    print(f"Step 2: De Bruijn graph analysis for k = {k_values}")
    print()

    results = []
    for k in k_values:
        t0 = time.time()
        r = analyze_debruijn(genome, k)
        elapsed = time.time() - t0
        results.append(r)
        print(f"  k={k:>2}: {r['branch_points']:>6,} branch points, "
              f"{r['unique_kmers']:>7,} unique k-mers, "
              f"2^{r['log2_candidate_paths']:.0f} candidate paths "
              f"({elapsed:.1f}s)")

    print_analysis(results)

    # Step 3: Test classical reconstruction
    # Full genome for contig analysis, subset for timing
    print("Step 3: Classical reconstruction test")
    print()

    # Test on first 50 Kbp (manageable size)
    test_len = 50_000
    print(f"  Testing on first {test_len:,} bp of genome...")
    recon_results = []
    for k in k_values:
        r = test_reconstruction(genome, k, max_len=test_len)
        recon_results.append(r)
        print(f"  k={k:>2}: {r['num_contigs']:>5,} contigs, "
              f"longest={r['longest_contig']:>6,} bp, "
              f"N50={r['n50']:>6,} bp, "
              f"k-mer recovery={r['kmer_recovery']:.1%}")

    print()
    print_reconstruction(recon_results, k_values)

    # Also test full genome for a couple of k values
    print(f"  Testing on FULL genome ({len(genome):,} bp) for k=15, k=20...")
    for k in [15, 20]:
        r = test_reconstruction(genome, k, max_len=None)
        print(f"  k={k:>2}: {r['num_contigs']:>5,} contigs, "
              f"longest={r['longest_contig']:>6,} bp, "
              f"N50={r['n50']:>6,} bp, "
              f"k-mer recovery={r['kmer_recovery']:.1%}, "
              f"time={r['elapsed_seconds']:.1f}s")

    # Step 4: The verdict
    print()
    print("=" * 90)
    print("THE NUMBERS THAT MATTER")
    print("=" * 90)
    print()

    # Pick k=15 as the practical sweet spot
    r15 = next(r for r in results if r["k"] == 15)
    print(f"At k=15 (a practical SBH probe size):")
    print(f"  • E. coli genome: {r15['genome_length']:,} bp = {r15['genome_bits']:,} bits")
    print(f"  • Unique 15-mers: {r15['unique_kmers']:,} of {r15['possible_kmer_space']:,} possible")
    print(f"  • Repeat rate: {r15['repeat_rate']:.1%} of k-mer positions are duplicates")
    print(f"  • Branch points: {r15['branch_points']:,} (where reconstruction is ambiguous)")
    print(f"  • Candidate paths: ≈ 2^{r15['log2_candidate_paths']:.0f}")
    print(f"  • Information gap: {r15['info_gap_bits']:,.0f} bits ({r15['info_gap_bits']/r15['genome_bits']*100:.1f}% of genome)")
    print()
    print("  → An AI prior needs to contribute ≈{:,.0f} bits of constraint".format(r15['info_gap_bits']))
    print("    to resolve all ambiguities. That's {:.1f} bits per branch point.".format(
        r15['info_gap_bits'] / r15['branch_points'] if r15['branch_points'] > 0 else 0
    ))
    print()
    print("  → At each of the {:,} branch points, the AI must pick the right".format(r15['branch_points']))
    print("    path from an average of {:.1f} choices.".format(
        sum(r15['branch_factors']) / len(r15['branch_factors']) if r15['branch_factors'] else 0
    ))
    print()

    # The key question
    print("─" * 90)
    print("THE QUESTION FOR EVO2:")
    print()
    print(f"  Given a (k-1)-mer context window at a branch point,")
    print(f"  can Evo2 pick the biologically correct next base with")
    print(f"  >{95 if r15['branch_points'] > 100 else 90}% accuracy?")
    print()
    print(f"  If yes at ≥95% → SBH 2.0 is viable for E. coli.")
    print(f"  If yes at ≥80% → SBH 2.0 is viable for gene panels.")
    print(f"  If <50%       → the information gap is too large. Kill it.")
    print("─" * 90)
    print()


if __name__ == "__main__":
    main()
