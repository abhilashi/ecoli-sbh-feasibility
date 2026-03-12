#!/usr/bin/env python3
"""Characterize every repeat in E. coli and design the minimum probe set.

For each branch point in the de Bruijn graph:
  1. What repeat causes it? How long is the repeat?
  2. How far into the flanking sequence before copies become distinguishable?
  3. What's the minimum probe length to resolve it?
  4. Design the exact probe: sequence, length, position.

Run: python3 experiments/repeat_characterization.py
"""

import time
from collections import defaultdict
from pathlib import Path

CACHE_PATH = Path(__file__).parent / ".cache" / "ecoli_k12.fasta"


def load_genome() -> str:
    text = CACHE_PATH.read_text()
    lines = text.strip().split("\n")
    seq_lines = [l.strip() for l in lines if not l.startswith(">")]
    genome = "".join(seq_lines).upper()
    return "".join(c for c in genome if c in "ACGT")


def find_repeat_regions(genome: str, k: int) -> list[dict]:
    """Find all maximal exact repeats that cause branch points at this k.

    A branch point at (k-1)-mer P means P occurs in multiple contexts.
    The repeat is the maximal exact match around each occurrence of P.
    """
    L = len(genome)

    # Build (k-1)-mer -> positions map
    prefix_positions = defaultdict(list)
    for i in range(L - k + 1):
        prefix = genome[i:i + k - 1]
        prefix_positions[prefix].append(i)

    # Find branch-point prefixes (those with multiple successors)
    branch_prefixes = {}
    for prefix, positions in prefix_positions.items():
        # Check if this prefix has multiple distinct successors
        successors = set()
        for pos in positions:
            if pos + k - 1 < L:
                successors.add(genome[pos + k - 1])
        if len(successors) > 1:
            branch_prefixes[prefix] = positions

    # For each branch-point prefix, extend the repeat in both directions
    # to find the maximal exact repeat containing this (k-1)-mer
    repeat_groups = []
    processed_prefixes = set()

    for prefix, positions in sorted(branch_prefixes.items(), key=lambda x: x[1][0]):
        if prefix in processed_prefixes:
            continue

        # Group positions by their context (what comes after)
        # Extend each occurrence left and right to find maximal match
        copies = []
        for pos in positions:
            copies.append(pos)

        if len(copies) < 2:
            continue

        # For each pair of copies, find the maximal exact match
        # We care about the maximal repeat length around the (k-1)-mer
        # Extend left from pos and right from pos+k-1

        # Find the maximal repeat by extending from the first two copies
        # Then check all copies against it
        ref_pos = copies[0]

        # Group copies by successor (which branch they take)
        by_successor = defaultdict(list)
        for pos in copies:
            if pos + k - 1 < L:
                succ = genome[pos + k - 1]
                by_successor[succ].append(pos)

        # For each pair of copies from DIFFERENT successors,
        # find how far left and right they match
        all_pairs_info = []
        successors = sorted(by_successor.keys())

        for i_s, succ_a in enumerate(successors):
            for succ_b in successors[i_s + 1:]:
                for pos_a in by_successor[succ_a]:
                    for pos_b in by_successor[succ_b]:
                        # Extend left: how far back do they match?
                        left_match = 0
                        while (pos_a - left_match - 1 >= 0 and
                               pos_b - left_match - 1 >= 0 and
                               genome[pos_a - left_match - 1] == genome[pos_b - left_match - 1]):
                            left_match += 1

                        # Extend right from the branch point (pos + k - 2):
                        # The (k-1)-mer itself matches. How far right does it extend?
                        right_match = 0
                        while (pos_a + k - 1 + right_match < L and
                               pos_b + k - 1 + right_match < L and
                               genome[pos_a + k - 1 + right_match] == genome[pos_b + k - 1 + right_match]):
                            right_match += 1

                        # The repeat length = left_match + (k-1) + right_match
                        repeat_len = left_match + (k - 1) + right_match

                        all_pairs_info.append({
                            "pos_a": pos_a,
                            "pos_b": pos_b,
                            "succ_a": succ_a,
                            "succ_b": succ_b,
                            "left_match": left_match,
                            "right_match": right_match,
                            "repeat_len": repeat_len,
                        })

        if not all_pairs_info:
            continue

        # The hardest pair (longest repeat) determines the minimum probe length
        hardest = max(all_pairs_info, key=lambda x: x["repeat_len"])

        # Minimum probe length to resolve: repeat_len + 1
        # (probe must extend 1bp past the repeat into unique flanking sequence)
        min_probe_len = hardest["repeat_len"] + 1

        # Find distinguishing position on LEFT side
        # (how far left from the branch point do copies first differ?)
        left_distinguish = None
        for d in range(1, max(hardest["left_match"] + 10, 1000)):
            pa = hardest["pos_a"] - d
            pb = hardest["pos_b"] - d
            if pa < 0 or pb < 0:
                left_distinguish = d
                break
            if genome[pa] != genome[pb]:
                left_distinguish = d
                break

        # Find distinguishing position on RIGHT side
        right_distinguish = None
        for d in range(0, max(hardest["right_match"] + 10, 1000)):
            pa = hardest["pos_a"] + k - 1 + d
            pb = hardest["pos_b"] + k - 1 + d
            if pa >= L or pb >= L:
                right_distinguish = d
                break
            if genome[pa] != genome[pb]:
                right_distinguish = d
                break

        repeat_groups.append({
            "prefix": prefix,
            "num_copies": len(copies),
            "positions": copies,
            "degree": len(successors),
            "hardest_pair": hardest,
            "repeat_len": hardest["repeat_len"],
            "min_probe_len": min_probe_len,
            "left_distinguish": left_distinguish,
            "right_distinguish": right_distinguish,
            "num_pairs": len(all_pairs_info),
            "by_successor": {s: len(ps) for s, ps in by_successor.items()},
        })

        processed_prefixes.add(prefix)

    return repeat_groups


def design_probes(genome: str, repeat_groups: list[dict], k: int) -> list[dict]:
    """Design the minimum set of targeted probes to resolve all branch points.

    Strategy: for each repeat group, design a probe that spans the repeat
    boundary and extends into unique flanking sequence on one or both sides.
    """
    L = len(genome)
    probes = []

    for rg in repeat_groups:
        # We need one probe per copy of the repeat that distinguishes it
        # from all other copies
        positions = rg["positions"]
        hardest = rg["hardest_pair"]

        # For each position, design a probe centered on the branch point
        # that extends far enough to be unique
        for pos in positions:
            # The branch point is at pos + k - 2 (last base of the prefix)
            branch_pos = pos + k - 2

            # Probe centered on branch point, extending left into unique region
            # Need to extend past the repeat boundary
            left_ext = rg["left_distinguish"] if rg["left_distinguish"] else 0
            right_ext = rg["right_distinguish"] if rg["right_distinguish"] else 0

            # Use the shorter side (left or right) to minimize probe length
            # But ensure at least 1bp past the repeat
            if left_ext is not None and right_ext is not None:
                # Probe from (branch_pos - left_ext) to (branch_pos + right_ext + 1)
                # But minimum useful probe includes the (k-1)-mer plus extension
                probe_start = max(0, pos - left_ext)
                probe_end = min(L, pos + k - 1 + right_ext + 1)
            elif left_ext is not None:
                probe_start = max(0, pos - left_ext)
                probe_end = min(L, pos + k - 1 + 1)
            else:
                probe_start = pos
                probe_end = min(L, pos + k - 1 + right_ext + 1)

            probe_seq = genome[probe_start:probe_end]
            probe_len = len(probe_seq)

            probes.append({
                "pos": pos,
                "branch_pos": branch_pos,
                "probe_start": probe_start,
                "probe_end": probe_end,
                "probe_len": probe_len,
                "probe_seq": probe_seq,
                "repeat_len": rg["repeat_len"],
                "prefix": rg["prefix"],
            })

    return probes


def main():
    print("\n=== REPEAT CHARACTERIZATION & PROBE DESIGN ===")
    print("=== E. coli K-12 MG1655 ===\n")

    genome = load_genome()
    L = len(genome)
    print(f"Genome: {L:,} bp\n")

    k = 20
    print(f"Analyzing repeats at k={k}...")
    t0 = time.time()

    repeat_groups = find_repeat_regions(genome, k)
    elapsed = time.time() - t0
    print(f"Found {len(repeat_groups):,} repeat groups in {elapsed:.1f}s\n")

    # ── Repeat length distribution ────────────────────────────────────
    print(f"{'=' * 70}")
    print("REPEAT LENGTH DISTRIBUTION")
    print(f"{'=' * 70}\n")

    repeat_lens = sorted([rg["repeat_len"] for rg in repeat_groups])
    total_branches = sum(rg["num_copies"] for rg in repeat_groups)

    print(f"  Unique repeat groups:  {len(repeat_groups):,}")
    print(f"  Total branch instances: {total_branches:,}")
    print()

    # Histogram
    buckets = [(19, 25), (25, 50), (50, 100), (100, 200), (200, 500),
               (500, 1000), (1000, 2000), (2000, 5000)]
    print(f"  {'Repeat Length':>20}  {'Groups':>8}  {'Instances':>10}  Bar")
    for lo, hi in buckets:
        groups_in = [rg for rg in repeat_groups if lo <= rg["repeat_len"] < hi]
        n_groups = len(groups_in)
        n_instances = sum(rg["num_copies"] for rg in groups_in)
        bar = "#" * (n_groups // 2 + (1 if n_groups > 0 else 0))
        print(f"  {lo:>6} - {hi:<6} bp    {n_groups:>8}  {n_instances:>10}  {bar}")

    print(f"\n  Shortest repeat: {repeat_lens[0]:,} bp")
    print(f"  Median repeat:   {repeat_lens[len(repeat_lens)//2]:,} bp")
    print(f"  Mean repeat:     {sum(repeat_lens)/len(repeat_lens):,.0f} bp")
    print(f"  Longest repeat:  {repeat_lens[-1]:,} bp")

    # Top 20 longest repeats
    print(f"\n  {'─' * 60}")
    print(f"  Top 20 longest repeats:")
    print(f"  {'Repeat Len':>12}  {'Copies':>8}  {'Degree':>8}  {'Min Probe':>10}  {'Prefix (last 20bp)'}")
    for rg in sorted(repeat_groups, key=lambda x: x["repeat_len"], reverse=True)[:20]:
        print(f"  {rg['repeat_len']:>12,}  {rg['num_copies']:>8}  {rg['degree']:>8}  "
              f"{rg['min_probe_len']:>10,}  ...{rg['prefix'][-20:]}")

    # ── Minimum probe length analysis ─────────────────────────────────
    print(f"\n{'=' * 70}")
    print("MINIMUM PROBE LENGTH TO RESOLVE EACH BRANCH")
    print(f"{'=' * 70}\n")

    min_probes = sorted([rg["min_probe_len"] for rg in repeat_groups])

    print(f"  Shortest min probe: {min_probes[0]:,} bp")
    print(f"  Median min probe:   {min_probes[len(min_probes)//2]:,} bp")
    print(f"  Mean min probe:     {sum(min_probes)/len(min_probes):,.0f} bp")
    print(f"  Longest min probe:  {min_probes[-1]:,} bp")

    print(f"\n  Branches resolved by probe length:")
    print(f"  {'Probe Length':>14}  {'Groups Resolved':>16}  {'Cumulative %':>14}  Bar")
    for max_len in [20, 25, 30, 40, 50, 75, 100, 150, 200, 300, 500, 768, 1000, 1500]:
        resolved = sum(1 for p in min_probes if p <= max_len)
        pct = resolved / len(min_probes) * 100
        bar = "#" * int(pct / 2)
        print(f"  {max_len:>10} bp    {resolved:>16,}  {pct:>13.1f}%  {bar}")

    # ── Distinguishing distance analysis ──────────────────────────────
    print(f"\n{'=' * 70}")
    print("HOW FAR FROM BRANCH POINT TO FIRST DISTINGUISHING BASE")
    print(f"{'=' * 70}\n")

    left_dists = [rg["left_distinguish"] for rg in repeat_groups if rg["left_distinguish"] is not None]
    right_dists = [rg["right_distinguish"] for rg in repeat_groups if rg["right_distinguish"] is not None]

    if left_dists:
        left_sorted = sorted(left_dists)
        print(f"  LEFT (upstream) distinguishing distance:")
        print(f"    Min:    {left_sorted[0]:>6} bp")
        print(f"    Median: {left_sorted[len(left_sorted)//2]:>6} bp")
        print(f"    Mean:   {sum(left_sorted)/len(left_sorted):>6.0f} bp")
        print(f"    Max:    {left_sorted[-1]:>6} bp")

    if right_dists:
        right_sorted = sorted(right_dists)
        print(f"\n  RIGHT (downstream) distinguishing distance:")
        print(f"    Min:    {right_sorted[0]:>6} bp")
        print(f"    Median: {right_sorted[len(right_sorted)//2]:>6} bp")
        print(f"    Mean:   {sum(right_sorted)/len(right_sorted):>6.0f} bp")
        print(f"    Max:    {right_sorted[-1]:>6} bp")

    # Best side (minimum of left or right)
    best_dists = []
    for rg in repeat_groups:
        ld = rg["left_distinguish"] if rg["left_distinguish"] is not None else 999999
        rd = rg["right_distinguish"] if rg["right_distinguish"] is not None else 999999
        best_dists.append(min(ld, rd))

    best_sorted = sorted(best_dists)
    print(f"\n  BEST SIDE (min of left, right):")
    print(f"    Min:    {best_sorted[0]:>6} bp")
    print(f"    Median: {best_sorted[len(best_sorted)//2]:>6} bp")
    print(f"    Mean:   {sum(best_sorted)/len(best_sorted):>6.0f} bp")
    print(f"    Max:    {best_sorted[-1]:>6} bp")

    # ── Probe set design ──────────────────────────────────────────────
    print(f"\n{'=' * 70}")
    print("PROBE SET SPECIFICATION")
    print(f"{'=' * 70}\n")

    # Design probes
    probes = design_probes(genome, repeat_groups, k)
    probe_lens = [p["probe_len"] for p in probes]

    # Short probes (k=20 for unambiguous genome)
    n_short = len(set(genome[i:i+k] for i in range(L - k + 1)))
    n_targeted = len(probes)

    print(f"  LAYER 1: Short probes (k={k})")
    print(f"    Count:  {n_short:>12,} probes")
    print(f"    Length: {k:>12} bp each")
    print(f"    Purpose: Cover 97.9% of genome (unambiguous regions)")
    print()
    print(f"  LAYER 2: Targeted long probes (branch-point resolution)")
    print(f"    Count:  {n_targeted:>12,} probes")
    print(f"    Length: {min(probe_lens):>4} - {max(probe_lens):,} bp (median {sorted(probe_lens)[len(probe_lens)//2]:,})")
    print(f"    Purpose: Resolve all {len(repeat_groups):,} repeat groups")
    print()
    print(f"  TOTAL PROBE SET:")
    print(f"    {'─' * 50}")
    total_probes = n_short + n_targeted
    print(f"    Short probes:    {n_short:>10,}")
    print(f"    Targeted probes: {n_targeted:>10,}")
    print(f"    TOTAL:           {total_probes:>10,}")
    print()

    # Feasibility
    print(f"  CHIP FEASIBILITY:")
    print(f"    {'─' * 50}")
    print(f"    Agilent SurePrint:   up to 1,000,000 probes   {'OK' if total_probes <= 1_000_000 else 'TOO MANY'}")
    print(f"    Agilent HD:          up to 2,000,000 probes   {'OK' if total_probes <= 2_000_000 else 'TOO MANY'}")
    print(f"    NimbleGen HD2:       up to 2,100,000 probes   {'OK' if total_probes <= 2_100_000 else 'TOO MANY'}")
    print(f"    Affymetrix/Thermo:   up to 6,500,000 probes   {'OK' if total_probes <= 6_500_000 else 'TOO MANY'}")
    print(f"    Custom (Twist Bio):  up to 1,000,000 oligos   {'OK' if total_probes <= 1_000_000 else 'NEEDS TILING'}")
    print()

    # Cost estimate
    print(f"  COST ESTIMATE (order of magnitude):")
    print(f"    {'─' * 50}")
    print(f"    Custom microarray (Agilent):  ~$300-500 per chip")
    print(f"    At scale (>1000 chips):       ~$50-100 per chip")
    print(f"    Twist oligo pool:             ~$0.10/oligo x {n_targeted:,} = ~${n_targeted * 0.10:,.0f}")
    print(f"    vs Illumina sequencing:       ~$200-1000 per genome")
    print()

    # ── The bottom line ───────────────────────────────────────────────
    print(f"{'=' * 70}")
    print("THE BOTTOM LINE")
    print(f"{'=' * 70}\n")

    # What fraction of probes are ≤ 200bp (synthesizable)?
    feasible_probes = sum(1 for p in probe_lens if p <= 200)
    hard_probes = sum(1 for p in probe_lens if p > 200)
    very_hard = sum(1 for p in probe_lens if p > 1000)

    print(f"  Of {n_targeted:,} targeted probes:")
    print(f"    <= 200 bp (easy to synthesize):   {feasible_probes:>6,}  ({feasible_probes/n_targeted*100:.1f}%)")
    print(f"    201-1000 bp (hard but possible):  {hard_probes - very_hard:>6,}  ({(hard_probes-very_hard)/n_targeted*100:.1f}%)")
    print(f"    > 1000 bp (very hard):            {very_hard:>6,}  ({very_hard/n_targeted*100:.1f}%)")
    print()

    # What if we only use probes up to 200bp?
    resolvable_200 = sum(1 for rg in repeat_groups if rg["min_probe_len"] <= 200)
    unresolvable_200 = len(repeat_groups) - resolvable_200
    instances_unresolvable = sum(rg["num_copies"] for rg in repeat_groups if rg["min_probe_len"] > 200)

    print(f"  With max probe length 200bp:")
    print(f"    Resolved branch groups:   {resolvable_200:>6,} / {len(repeat_groups):,}  ({resolvable_200/len(repeat_groups)*100:.1f}%)")
    print(f"    Unresolved groups:        {unresolvable_200:>6,}")
    print(f"    Unresolved instances:     {instances_unresolvable:>6,}")
    print(f"    -> These need Evo2 or longer probes")
    print()

    # With Evo2 at 65.6% on the unresolvable remainder
    if instances_unresolvable > 0:
        evo2_wrong = instances_unresolvable * 0.344
        effective_wrong = evo2_wrong
        contigs = effective_wrong + 1
        avg_contig = L / contigs
        print(f"  HYBRID APPROACH (200bp probes + Evo2 at 65.6% on remainder):")
        print(f"    Probe-resolved:   {total_branches - instances_unresolvable:>6,} branches (certain)")
        print(f"    Evo2-resolved:    {instances_unresolvable:>6,} branches (65.6% accuracy)")
        print(f"    Expected errors:  {evo2_wrong:>6,.0f}")
        print(f"    Expected contigs: {contigs:>6,.0f}")
        print(f"    Avg contig size:  {avg_contig:>6,.0f} bp")
        effective_accuracy = (total_branches - evo2_wrong) / total_branches * 100
        print(f"    Effective accuracy: {effective_accuracy:.1f}%")
    print()

    # What about different max probe lengths?
    print(f"  ACCURACY vs MAX PROBE LENGTH (with Evo2 at 65.6% for unresolvable):")
    print(f"  {'Max Probe':>12}  {'Resolved':>10}  {'Remaining':>10}  {'Eff. Accuracy':>14}  {'Avg Contig':>12}")
    for max_len in [20, 30, 50, 100, 150, 200, 300, 500, 768, 1000, 1500, 2000]:
        resolved_groups = sum(1 for rg in repeat_groups if rg["min_probe_len"] <= max_len)
        remaining_instances = sum(rg["num_copies"] for rg in repeat_groups if rg["min_probe_len"] > max_len)
        if remaining_instances > 0:
            wrong = remaining_instances * 0.344
            eff_acc = (total_branches - wrong) / total_branches * 100
            avg = L / (wrong + 1)
        else:
            wrong = 0
            eff_acc = 100.0
            avg = L
        print(f"  {max_len:>8} bp    {resolved_groups:>10,}  {remaining_instances:>10,}  {eff_acc:>13.1f}%  {avg:>11,.0f} bp")
    print()


if __name__ == "__main__":
    main()
