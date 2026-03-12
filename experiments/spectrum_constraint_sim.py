#!/usr/bin/env python3
"""Spectrum-constrained branch resolution simulation.

For each branch point in the E. coli de Bruijn graph, simulate:
  1. Take each candidate branch
  2. Walk forward, generating k-mers
  3. Check if each k-mer exists in the spectrum
  4. If a candidate produces a non-existent k-mer, it's falsified

No GPU needed — this uses only the k-mer spectrum (what the chip gives you).

Run: python3 experiments/spectrum_constraint_sim.py
"""

import sys
import time
from collections import defaultdict
from pathlib import Path

CACHE_PATH = Path(__file__).parent / ".cache" / "ecoli_k12.fasta"
MAX_LOOKAHEAD = 200  # How many bases forward to check


def load_genome() -> str:
    text = CACHE_PATH.read_text()
    lines = text.strip().split("\n")
    seq_lines = [l.strip() for l in lines if not l.startswith(">")]
    genome = "".join(seq_lines).upper()
    return "".join(c for c in genome if c in "ACGT")


def build_spectrum(genome: str, k: int) -> set[str]:
    """Build the k-mer spectrum (what the chip would output)."""
    spectrum = set()
    for i in range(len(genome) - k + 1):
        spectrum.add(genome[i:i + k])
    return spectrum


def build_graph(spectrum: set[str]) -> dict[str, set[str]]:
    """Build de Bruijn graph from spectrum."""
    graph = defaultdict(set)
    for kmer in spectrum:
        graph[kmer[:-1]].add(kmer[1:])
    return graph


def find_branch_occurrences(genome: str, k: int, graph: dict[str, set[str]]) -> list[dict]:
    """Find every position in the genome where a branch point occurs."""
    branch_nodes = {node for node, succs in graph.items() if len(succs) > 1}
    occurrences = []
    for i in range(len(genome) - k + 1):
        prefix = genome[i:i + k - 1]
        if prefix in branch_nodes:
            true_next = genome[i + k - 1] if i + k - 1 < len(genome) else None
            if true_next:
                occurrences.append({
                    "pos": i,
                    "prefix": prefix,
                    "true_next": true_next,
                    "candidates": sorted(graph[prefix]),
                    "degree": len(graph[prefix]),
                })
    return occurrences


def simulate_branch_resolution(
    genome: str, k: int, spectrum: set[str], graph: dict[str, set[str]],
    occurrences: list[dict], max_lookahead: int
) -> dict:
    """For each branch occurrence, try to resolve it using spectrum constraints.

    Strategy: for each candidate next-base at a branch point, extend the walk
    forward and check if the generated k-mers exist in the spectrum. If a
    candidate generates a non-existent k-mer, it's falsified.

    A branch is "resolved" if all wrong candidates are falsified (leaving only
    the correct one), OR if only the correct candidate survives.
    """
    results = {
        "total": len(occurrences),
        "resolved_at_depth": [0] * (max_lookahead + 1),  # cumulative
        "unresolved": 0,
        "falsified_wrong": 0,  # wrong candidates falsified
        "correct_also_falsified": 0,  # oops — correct path also generates missing k-mer (shouldn't happen with perfect spectrum)
        "depth_to_resolve": [],  # depth at which each resolved branch was resolved
        "details": [],  # per-branch details for analysis
    }

    L = len(genome)

    for idx, occ in enumerate(occurrences):
        if idx % 500 == 0:
            print(f"  Testing branch {idx + 1}/{len(occurrences)}...", flush=True)

        pos = occ["pos"]
        prefix = occ["prefix"]
        true_next = occ["true_next"]
        candidates = occ["candidates"]  # these are (k-1)-mer suffixes
        degree = occ["degree"]

        # The candidate next bases
        candidate_bases = [c[-1] for c in candidates]
        true_base = true_next

        # For each candidate, walk forward and check spectrum
        candidate_alive = {base: True for base in candidate_bases}
        candidate_death_depth = {base: None for base in candidate_bases}

        for depth in range(1, max_lookahead + 1):
            for base in candidate_bases:
                if not candidate_alive[base]:
                    continue

                # The position we'd be checking: pos + depth
                # The k-mer at that position if we took this branch
                # We need to simulate the actual path through the graph

                # For depth=1: we chose 'base', so the k-mer at pos is:
                #   prefix + base = genome[pos:pos+k-1] + base
                # That k-mer IS in the spectrum (it's an edge in the graph).

                # For depth>1: we need to know what comes after.
                # The TRUE continuation after taking 'base' at the branch:
                # If base == true_base, it's just the genome sequence.
                # If base != true_base, we need to follow that path in the graph.

                # SIMPLER APPROACH: For the wrong candidates, we can't easily
                # simulate their full path (we'd need to do a graph walk).
                # Instead, let's check: does taking this base produce a k-mer
                # consistent with the GENOME at this position?

                # Actually, the right approach: the spectrum tells us what k-mers exist.
                # After choosing base B at position pos, the k-mer is:
                #   genome[pos:pos+k-1] + B
                # That's in the spectrum (it's a graph edge).
                # The NEXT k-mer would be genome[pos+1:pos+k-1] + B + ???
                # We don't know ??? unless we continue the walk.

                # KEY INSIGHT: For the TRUE path, the k-mers are just genome[pos+d:pos+d+k].
                # For a WRONG path, after the first divergence, we'd need to follow
                # the graph. But we can check a simpler thing:

                # After choosing base B at the branch, the next k-mer in the genome
                # context would be: genome[pos+1:pos+k-1] + B
                # Wait, that's a (k-1)-mer, not a k-mer.

                # Let me think about this differently.
                # The branch point is at position pos. prefix = genome[pos:pos+k-1].
                # The TRUE k-mer at pos is genome[pos:pos+k] = prefix + true_base.
                # If we choose base B instead, the k-mer is prefix + B.
                # Both are in the spectrum (edges in the graph).

                # Now at position pos+1: the next (k-1)-mer prefix is genome[pos+1:pos+k].
                # If we chose true_base: this is genome[pos+1:pos+k] — the real genome.
                # If we chose B != true_base: the prefix should be genome[pos+1:pos+k-1] + B.
                #   The k-mer at pos+1 would be genome[pos+1:pos+k-1] + B + ???
                #   We need to pick the next base from the graph.

                # This gets complex. Let's use a different strategy:
                # GREEDY WALK from the branch point along each candidate path,
                # and check if the walked k-mers are all in the spectrum.
                pass

            # Clear the per-depth loop above; we'll do it properly below
            break

        # PROPER APPROACH: greedy walk from each candidate
        for base in candidate_bases:
            if base == true_base:
                # The true path: just check genome k-mers (should all be in spectrum)
                alive = True
                for d in range(max_lookahead):
                    kmer_pos = pos + d
                    if kmer_pos + k > L:
                        break
                    kmer = genome[kmer_pos:kmer_pos + k]
                    if kmer not in spectrum:
                        alive = False
                        candidate_alive[base] = False
                        candidate_death_depth[base] = d
                        results["correct_also_falsified"] += 1
                        break
                # True path should always survive
                continue

            # Wrong candidate: simulate a walk
            # Start with prefix + base, then greedily follow the graph
            current = prefix[1:] + base  # the (k-1)-mer suffix after choosing base
            path_kmer = prefix + base  # first k-mer

            # First k-mer is in spectrum (it's a graph edge), so start checking from depth 1
            alive = True
            for d in range(1, max_lookahead + 1):
                # current is a (k-1)-mer node in the graph
                successors = graph.get(current, set())
                if not successors:
                    # Dead end — this path is falsified
                    candidate_alive[base] = False
                    candidate_death_depth[base] = d
                    break

                # Pick the next base greedily (alphabetically — simulates deterministic walk)
                # In practice, we'd use Evo2 here, but for simulation just pick any
                next_node = min(successors)  # alphabetically first successor
                next_base = next_node[-1]
                next_kmer = current + next_base

                if next_kmer not in spectrum:
                    # This k-mer doesn't exist — path falsified
                    candidate_alive[base] = False
                    candidate_death_depth[base] = d
                    break

                current = next_node
            else:
                # Survived all lookahead steps
                pass

        # Check resolution
        alive_candidates = [b for b in candidate_bases if candidate_alive[b]]
        resolved = len(alive_candidates) == 1 and alive_candidates[0] == true_base

        # Find resolution depth
        if resolved:
            # The depth at which the last wrong candidate was killed
            wrong_depths = [candidate_death_depth[b] for b in candidate_bases
                          if b != true_base and candidate_death_depth[b] is not None]
            resolve_depth = max(wrong_depths) if wrong_depths else 0
            results["depth_to_resolve"].append(resolve_depth)

            # Mark resolved at all depths >= resolve_depth
            for d in range(resolve_depth, max_lookahead + 1):
                results["resolved_at_depth"][d] += 1
        else:
            results["unresolved"] += 1

        # Count falsified wrong candidates
        for b in candidate_bases:
            if b != true_base and not candidate_alive[b]:
                results["falsified_wrong"] += 1

        results["details"].append({
            "pos": pos,
            "degree": degree,
            "true_base": true_base,
            "alive": alive_candidates,
            "resolved": resolved,
            "death_depths": {b: candidate_death_depth[b] for b in candidate_bases},
        })

    return results


def main():
    print("\n=== SPECTRUM-CONSTRAINED BRANCH RESOLUTION ===")
    print("=== E. coli K-12 MG1655 Simulation ===\n")

    genome = load_genome()
    L = len(genome)
    print(f"Genome: {L:,} bp\n")

    for k in [20, 25]:
        print(f"{'=' * 70}")
        print(f"k = {k}")
        print(f"{'=' * 70}")

        t0 = time.time()
        print("Building spectrum...", flush=True)
        spectrum = build_spectrum(genome, k)
        print(f"  {len(spectrum):,} unique {k}-mers")

        print("Building graph...", flush=True)
        graph = build_graph(spectrum)
        branch_nodes = sum(1 for n, s in graph.items() if len(s) > 1)
        print(f"  {branch_nodes:,} branch points")

        print("Finding branch occurrences...", flush=True)
        occurrences = find_branch_occurrences(genome, k, graph)
        print(f"  {len(occurrences):,} branch-point instances in genome")

        print(f"\nSimulating spectrum-constrained resolution (lookahead up to {MAX_LOOKAHEAD} bases)...")
        results = simulate_branch_resolution(genome, k, spectrum, graph, occurrences, MAX_LOOKAHEAD)
        elapsed = time.time() - t0

        # Report
        total = results["total"]
        print(f"\n  Results ({elapsed:.1f}s):")
        print(f"  {'─' * 60}")

        # Resolution by depth
        print(f"\n  Branches resolved by lookahead depth:")
        print(f"  {'Depth':>8}  {'Resolved':>10}  {'Cumulative %':>14}  {'Bar'}")
        for d in [1, 2, 3, 5, 10, 20, 50, 100, 200]:
            if d > MAX_LOOKAHEAD:
                break
            cum = results["resolved_at_depth"][d]
            pct = cum / total * 100
            bar = "#" * int(pct / 2)
            print(f"  {d:>8}  {cum:>10,}  {pct:>13.1f}%  {bar}")

        print(f"\n  Total resolved:     {total - results['unresolved']:>8,} / {total:,}  "
              f"({(total - results['unresolved']) / total * 100:.1f}%)")
        print(f"  Unresolved:         {results['unresolved']:>8,} / {total:,}  "
              f"({results['unresolved'] / total * 100:.1f}%)")

        if results["correct_also_falsified"] > 0:
            print(f"  WARNING: correct path falsified {results['correct_also_falsified']} times (should be 0)")

        # Depth distribution
        if results["depth_to_resolve"]:
            depths = sorted(results["depth_to_resolve"])
            print(f"\n  Resolution depth distribution:")
            print(f"    Min:    {depths[0]:>6}")
            print(f"    Median: {depths[len(depths)//2]:>6}")
            print(f"    Mean:   {sum(depths)/len(depths):>6.1f}")
            print(f"    Max:    {depths[-1]:>6}")

        # Unresolved analysis
        unresolved = [d for d in results["details"] if not d["resolved"]]
        if unresolved:
            print(f"\n  Unresolved branch analysis:")
            degree_dist = defaultdict(int)
            for u in unresolved:
                degree_dist[u["degree"]] += 1
            for deg, count in sorted(degree_dist.items()):
                print(f"    Degree {deg}: {count:,}")

            # Show some examples
            print(f"\n  Example unresolved branches (first 10):")
            for u in unresolved[:10]:
                alive_str = ",".join(u["alive"])
                print(f"    pos={u['pos']:>8,}  true={u['true_base']}  "
                      f"alive=[{alive_str}]  degree={u['degree']}  "
                      f"deaths={u['death_depths']}")

        # What this means for reconstruction
        resolved_pct = (total - results["unresolved"]) / total * 100
        remaining = results["unresolved"]
        print(f"\n  IMPACT ON RECONSTRUCTION:")
        print(f"  {'─' * 60}")
        print(f"  Spectrum alone resolves: {resolved_pct:.1f}% of branch points")
        print(f"  Remaining for Evo2:     {remaining:,} branch points")
        if remaining > 0:
            # If Evo2 is 65.6% accurate on the remaining (hardest) ones
            evo2_wrong = remaining * 0.344
            total_wrong = evo2_wrong
            effective_accuracy = (total - total_wrong) / total * 100
            print(f"  If Evo2 is 65.6% on the rest: {total_wrong:.0f} wrong turns")
            print(f"  Effective accuracy: {effective_accuracy:.1f}%")
            avg_contig = L / (total_wrong + 1) if total_wrong > 0 else L
            print(f"  Expected contigs: ~{total_wrong + 1:.0f}, avg size: ~{avg_contig:,.0f} bp")

            # What if Evo2 is better on easier subset?
            for evo2_acc in [0.5, 0.656, 0.8, 0.9]:
                wrong = remaining * (1 - evo2_acc)
                eff = (total - wrong) / total * 100
                contigs = wrong + 1
                avg = L / contigs if contigs > 1 else L
                print(f"    Evo2 @{evo2_acc:.0%} on remaining: eff. accuracy {eff:.1f}%, "
                      f"~{contigs:.0f} contigs, ~{avg:,.0f} bp avg")
        print()


if __name__ == "__main__":
    main()
