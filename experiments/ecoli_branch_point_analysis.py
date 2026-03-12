#!/usr/bin/env python3
"""Part 2: Zoom in on branch points — what does Evo2 actually face?

For the most interesting k values (15, 20, 25, 31), examine every branch
point in the de Bruijn graph. What's the local context? How much sequence
surrounds each ambiguity? Could a language model plausibly resolve it?

Run: uv run python experiments/ecoli_branch_point_analysis.py
"""
import math
from collections import defaultdict
from pathlib import Path

CACHE_PATH = Path(__file__).parent / ".cache" / "ecoli_k12.fasta"


def load_genome() -> str:
    """Load cached E. coli genome."""
    text = CACHE_PATH.read_text()
    lines = text.strip().split("\n")
    seq_lines = [l.strip() for l in lines if not l.startswith(">")]
    genome = "".join(seq_lines).upper()
    return "".join(c for c in genome if c in "ACGT")


def find_branch_points_with_context(genome: str, k: int) -> list[dict]:
    """Find every branch point and extract its genomic context."""
    L = len(genome)

    # Build k-mer → positions map
    kmer_positions = defaultdict(list)
    for i in range(L - k + 1):
        kmer = genome[i:i + k]
        kmer_positions[kmer].append(i)

    # Build de Bruijn graph with position tracking
    graph = defaultdict(set)
    prefix_positions = defaultdict(list)  # prefix → [positions where this prefix starts a k-mer]
    for kmer in kmer_positions:
        prefix = kmer[:-1]
        suffix = kmer[1:]
        graph[prefix].add(suffix)
        for pos in kmer_positions[kmer]:
            prefix_positions[prefix].append(pos)

    # Find branch points
    branch_points = []
    for node, successors in graph.items():
        if len(successors) > 1:
            positions = sorted(prefix_positions[node])
            # For each branch point, find what the ACTUAL next base is at each position
            choices_at_positions = defaultdict(list)
            for pos in positions:
                if pos + k < L:  # Can see the next base
                    next_base = genome[pos + k - 1]  # The disambiguating base
                    choices_at_positions[next_base].append(pos)

            branch_points.append({
                "prefix": node,
                "degree": len(successors),
                "successors": sorted(successors),
                "positions": positions,
                "num_occurrences": len(positions),
                "choices": dict(choices_at_positions),
            })

    return branch_points


def analyze_branch_difficulty(genome: str, k: int, branch_points: list[dict]):
    """Analyze how hard each branch point is for a language model."""
    L = len(genome)

    # Classify branch points by difficulty
    total = len(branch_points)
    trivial = 0      # Only one actual choice (other branches are from different genomic copies)
    binary = 0       # Two choices
    multi = 0        # 3+ choices

    # How far apart are occurrences of the same (k-1)-mer?
    distances = []
    context_overlaps = []

    for bp in branch_points:
        choices = bp["choices"]
        actual_branches = len(choices)

        if actual_branches <= 1:
            trivial += 1
        elif actual_branches == 2:
            binary += 1
        else:
            multi += 1

        # Distance between occurrences
        if len(bp["positions"]) >= 2:
            for i in range(len(bp["positions"]) - 1):
                distances.append(bp["positions"][i + 1] - bp["positions"][i])

    # Context window analysis: how much unique context surrounds each branch?
    # For a language model with context window W, how much distinguishing
    # context is available before/after the branch point?
    context_window = 1000  # Evo2 can see 1M bases, but let's check local context
    distinguishable_with_context = {50: 0, 100: 0, 200: 0, 500: 0, 1000: 0, 10000: 0}

    for bp in branch_points:
        positions = bp["positions"]
        if len(positions) < 2:
            # Only one occurrence — trivially distinguishable
            for w in distinguishable_with_context:
                distinguishable_with_context[w] += 1
            continue

        # For each context window size, check if the contexts around different
        # occurrences are distinguishable
        for w in distinguishable_with_context:
            contexts = set()
            all_unique = True
            for pos in positions:
                start = max(0, pos - w)
                end = min(L, pos + k - 1 + w)
                ctx = genome[start:end]
                if ctx in contexts:
                    all_unique = False
                    break
                contexts.add(ctx)
            if all_unique:
                distinguishable_with_context[w] += 1

    return {
        "total": total,
        "trivial": trivial,
        "binary": binary,
        "multi": multi,
        "distinguishable_with_context": distinguishable_with_context,
        "distances": distances,
    }


def main():
    print("\n🔬 BRANCH POINT DEEP DIVE — E. coli K-12\n")

    genome = load_genome()
    L = len(genome)
    print(f"Genome: {L:,} bp\n")

    for k in [15, 20, 25, 31]:
        print(f"{'=' * 80}")
        print(f"k = {k}")
        print(f"{'=' * 80}")

        bps = find_branch_points_with_context(genome, k)
        analysis = analyze_branch_difficulty(genome, k, bps)

        print(f"\n  Branch points:      {analysis['total']:>8,}")
        print(f"  Trivial (1 choice): {analysis['trivial']:>8,}  ← graph branch but only 1 genomic path")
        print(f"  Binary (2 choices): {analysis['binary']:>8,}  ← coin flip for the AI")
        print(f"  Multi (3+ choices): {analysis['multi']:>8,}  ← harder")
        print()

        # Context distinguishability
        print("  Can a language model distinguish branch instances by local context?")
        print("  (i.e., are the regions around each occurrence of this (k-1)-mer unique?)")
        print()
        for w, count in sorted(analysis["distinguishable_with_context"].items()):
            pct = count / analysis["total"] * 100 if analysis["total"] > 0 else 0
            bar = "█" * int(pct / 2) + "░" * (50 - int(pct / 2))
            print(f"    ±{w:>5} bp context: {count:>6,} / {analysis['total']:,}  ({pct:>5.1f}%)  {bar}")
        print()

        # Distance distribution
        if analysis["distances"]:
            dists = sorted(analysis["distances"])
            print(f"  Distance between repeat occurrences:")
            print(f"    Min: {dists[0]:>10,} bp")
            print(f"    Median: {dists[len(dists)//2]:>10,} bp")
            print(f"    Mean: {sum(dists)/len(dists):>10,.0f} bp")
            print(f"    Max: {dists[-1]:>10,} bp")

            # How many are within Evo2's context window (1M bases)?
            within_1M = sum(1 for d in dists if d <= 1_000_000)
            print(f"    Within 1M bp (Evo2 context): {within_1M:,} / {len(dists):,} ({within_1M/len(dists)*100:.1f}%)")
        print()

        # Show some example branch points
        print("  Example branch points:")
        # Sort by most occurrences (hardest cases)
        bps_sorted = sorted(bps, key=lambda b: b["num_occurrences"], reverse=True)
        for bp in bps_sorted[:5]:
            choices_str = ", ".join(
                f"{base}(×{len(pos)})" for base, pos in sorted(bp["choices"].items())
            )
            print(f"    ...{bp['prefix'][-20:]}[?] → {choices_str}  "
                  f"(occurs {bp['num_occurrences']}×, degree {bp['degree']})")
        print()

        # The bottom line for this k
        hard_branches = analysis["binary"] + analysis["multi"]
        if hard_branches > 0:
            # If Evo2 gets each binary choice right with probability p,
            # what's the expected accuracy across all branches?
            for p in [0.50, 0.80, 0.90, 0.95, 0.99]:
                expected_correct = hard_branches * p
                expected_wrong = hard_branches * (1 - p)
                # Each wrong turn creates a contig break
                expected_contigs = expected_wrong + 1
                # Average contig size
                avg_contig = L / expected_contigs if expected_contigs > 0 else L
                print(f"    If Evo2 accuracy = {p:.0%}: ~{expected_wrong:,.0f} wrong turns → "
                      f"~{expected_contigs:,.0f} contigs, avg {avg_contig:,.0f} bp")
            print()

    # Final summary
    print("=" * 80)
    print("SUMMARY: THE FEASIBILITY LANDSCAPE")
    print("=" * 80)
    print()
    print("  k  │ Real choices │ 4^k probes needed │ Evo2 @95% wrong turns │ Feasibility")
    print("  ───┼─────────────┼───────────────────┼───────────────────────┼────────────")

    for k in [15, 20, 25, 31]:
        bps = find_branch_points_with_context(genome, k)
        analysis = analyze_branch_difficulty(genome, k, bps)
        hard = analysis["binary"] + analysis["multi"]
        wrong_95 = hard * 0.05
        probes = 4**k
        if probes > 1e15:
            probe_str = f"{probes:.0e}"
        elif probes > 1e9:
            probe_str = f"{probes/1e9:.0f}B"
        elif probes > 1e6:
            probe_str = f"{probes/1e6:.0f}M"
        else:
            probe_str = f"{probes:,}"

        # Feasibility assessment
        if probes > 1e12:
            chip = "impossible"
        elif probes > 1e9:
            chip = "very hard"
        elif probes > 1e6:
            chip = "feasible"
        else:
            chip = "easy"

        print(f"  {k:>2} │ {hard:>11,} │ {probe_str:>17} │ {wrong_95:>21,.0f} │ chip: {chip}")

    print()
    print("  The tradeoff is clear:")
    print("  • Small k (15): many branches, but chip is feasible (1M probes)")
    print("  • Large k (31): few branches, but chip is impossible (4^31 ≈ 4.6×10^18 probes)")
    print("  • k=20: sweet spot? 1,390 branch points, 4^20 ≈ 1.1T probes (too many)")
    print()
    print("  BUT: you don't need ALL 4^k probes — only the ones in your target genome.")
    print("  E. coli has ~4.5M unique k-mers regardless of k (for k≥15).")
    print("  A targeted probe set of ~5M probes is feasible on modern microarrays.")
    print()
    print("  → The real question: can you design a TARGETED probe set")
    print("    that resolves ambiguities without needing all 4^k probes?")
    print("    This is the probe design problem that closes the flywheel.")
    print()


if __name__ == "__main__":
    main()
