#!/usr/bin/env python3
"""THE DEFINITIVE EXPERIMENT: Can Evo2 resolve branch-point ambiguities?

For every branch point in the E. coli K-12 de Bruijn graph, we give Evo2
the GROUND TRUTH genomic context up to that point and ask it to predict
the correct next base. This is the best-case scenario — if Evo2 can't do
it with perfect context, it certainly can't do it during reconstruction.

This script:
  1. Loads E. coli K-12 genome
  2. Finds every branch point in the de Bruijn graph (k=20)
  3. For each occurrence of each branch point in the genome:
     - Extracts ground truth context (sequence up to that position)
     - Gets Evo2's prediction for the next base
     - Records whether the prediction matches ground truth
  4. Reports the accuracy — the number that decides everything

Requirements:
  pip install evo2
  GPU with ≥16 GB VRAM

Usage:
  # Full run (all branch points, all context lengths)
  uv run python experiments/ecoli_evo2_branch_test.py

  # Quick test (first 100 branch points only)
  uv run python experiments/ecoli_evo2_branch_test.py --quick

  # Dry run (no GPU needed — verifies pipeline with random predictions)
  uv run python experiments/ecoli_evo2_branch_test.py --dry-run
"""

from __future__ import annotations

import argparse
import json
import math
import random
import sys
import time
from collections import defaultdict
from dataclasses import dataclass, field, asdict
from pathlib import Path

# ── Data structures ─────────────────────────────────────────────────────

@dataclass
class BranchTest:
    """One test case: a specific occurrence of a branch point in the genome."""
    position: int               # Genome position of this branch occurrence
    prefix: str                 # The (k-1)-mer at the branch point
    correct_base: str           # Ground truth next base
    candidate_bases: list[str]  # All possible next bases (from de Bruijn graph)
    degree: int                 # Out-degree at this node


@dataclass
class BranchResult(BranchTest):
    """Result of testing Evo2 on one branch point occurrence."""
    predicted_base: str = ""
    correct: bool = False
    confidence: float = 0.0     # P(correct_base) from Evo2
    top_prob: float = 0.0       # P(predicted_base) from Evo2
    probs: dict = field(default_factory=dict)
    context_length: int = 0
    elapsed_ms: float = 0.0


# ── Genome loading ──────────────────────────────────────────────────────

CACHE_PATH = Path(__file__).parent / ".cache" / "ecoli_k12.fasta"


def load_genome() -> str:
    if not CACHE_PATH.exists():
        print("ERROR: Run ecoli_debruijn_analysis.py first to download the genome.")
        sys.exit(1)
    text = CACHE_PATH.read_text()
    lines = text.strip().split("\n")
    seq_lines = [l.strip() for l in lines if not l.startswith(">")]
    genome = "".join(seq_lines).upper()
    return "".join(c for c in genome if c in "ACGT")


# ── Branch point extraction ─────────────────────────────────────────────

def extract_branch_tests(genome: str, k: int) -> list[BranchTest]:
    """Find every branch-point occurrence in the genome."""
    L = len(genome)

    # Build k-mer spectrum → de Bruijn graph
    kmer_set = set()
    for i in range(L - k + 1):
        kmer_set.add(genome[i:i + k])

    graph = defaultdict(set)
    for kmer in kmer_set:
        graph[kmer[:-1]].add(kmer[1:])

    # Find branch points
    branch_nodes = {node: sorted(succs) for node, succs in graph.items() if len(succs) > 1}

    # Map (k-1)-mers to their genome positions
    prefix_positions = defaultdict(list)
    for i in range(L - k + 1):
        prefix = genome[i:i + k - 1]
        if prefix in branch_nodes:
            prefix_positions[prefix].append(i)

    # Build test cases
    tests = []
    for prefix, positions in sorted(prefix_positions.items()):
        succs = branch_nodes[prefix]
        candidate_bases = sorted(set(s[-1] for s in succs))
        degree = len(succs)

        for pos in positions:
            if pos + k - 1 < L:
                correct_base = genome[pos + k - 1]  # The disambiguating base
                tests.append(BranchTest(
                    position=pos,
                    prefix=prefix,
                    correct_base=correct_base,
                    candidate_bases=candidate_bases,
                    degree=degree,
                ))

    # Sort by genome position (natural evaluation order)
    tests.sort(key=lambda t: t.position)
    return tests


# ── Evo2 scorer ─────────────────────────────────────────────────────────

class Evo2Scorer:
    """Wraps Evo2 model for next-base prediction."""

    def __init__(self, model_name: str = "evo2_7b", device: str = "cuda:0"):
        import torch
        from evo2 import Evo2

        self.torch = torch
        self.device = device
        print(f"  Loading {model_name}...")
        self.model = Evo2(model_name)
        print(f"  Model loaded on {device}.")

        # Discover token IDs for DNA bases (ASCII-based: A=65, C=67, G=71, T=84)
        self.base_token_ids = {}
        for base in "ACGT":
            token_ids = self.model.tokenizer.tokenize(base)
            self.base_token_ids[base] = int(token_ids[0])
        print(f"  Token IDs: {self.base_token_ids}")

    def predict_next_base(self, context: str) -> dict[str, float]:
        """Return P(base | context) for each base in {A, C, G, T}."""
        torch = self.torch

        input_ids = torch.tensor(
            self.model.tokenizer.tokenize(context),
            dtype=torch.int,
        ).unsqueeze(0).to(self.device)

        with torch.no_grad():
            outputs, _ = self.model(input_ids)

        # outputs is (logits_tensor, None); logits shape: (batch, seq_len, vocab=512)
        logits = outputs[0]
        next_logits = logits[0, -1, :]  # Last position → next token distribution

        # Extract logits for DNA bases
        base_logits = {
            base: next_logits[tid].item()
            for base, tid in self.base_token_ids.items()
        }

        # Softmax over the 4 bases
        max_l = max(base_logits.values())
        exp_sum = sum(math.exp(v - max_l) for v in base_logits.values())
        return {
            base: math.exp(v - max_l) / exp_sum
            for base, v in base_logits.items()
        }


class DryRunScorer:
    """Mock scorer for testing the pipeline without a GPU."""

    def __init__(self, seed: int = 42):
        self.rng = random.Random(seed)

    def predict_next_base(self, context: str) -> dict[str, float]:
        # Random probabilities (not useful, just tests the pipeline)
        raw = {base: self.rng.random() for base in "ACGT"}
        total = sum(raw.values())
        return {b: v / total for b, v in raw.items()}


# ── Main experiment ─────────────────────────────────────────────────────

def run_experiment(
    genome: str,
    tests: list[BranchTest],
    scorer,
    context_lengths: list[int],
    output_path: Path | None = None,
) -> dict:
    """Run the branch-point accuracy test."""

    all_results = {}

    for ctx_len in context_lengths:
        print(f"\n{'='*70}")
        print(f"CONTEXT WINDOW: {ctx_len:,} bp")
        print(f"{'='*70}")

        results: list[BranchResult] = []
        correct = 0
        total = 0
        t0 = time.time()

        for i, test in enumerate(tests):
            # Extract ground truth context
            ctx_start = max(0, test.position + len(test.prefix) - ctx_len)
            ctx_end = test.position + len(test.prefix)
            context = genome[ctx_start:ctx_end]

            # Get Evo2's prediction
            t_start = time.time()
            probs = scorer.predict_next_base(context)
            elapsed_ms = (time.time() - t_start) * 1000

            predicted = max(probs, key=probs.get)
            is_correct = predicted == test.correct_base

            result = BranchResult(
                position=test.position,
                prefix=test.prefix,
                correct_base=test.correct_base,
                candidate_bases=test.candidate_bases,
                degree=test.degree,
                predicted_base=predicted,
                correct=is_correct,
                confidence=probs.get(test.correct_base, 0.0),
                top_prob=probs.get(predicted, 0.0),
                probs=probs,
                context_length=len(context),
                elapsed_ms=elapsed_ms,
            )
            results.append(result)

            if is_correct:
                correct += 1
            total += 1

            # Progress
            if (i + 1) % 100 == 0 or i == len(tests) - 1:
                acc = correct / total * 100
                elapsed = time.time() - t0
                rate = total / elapsed if elapsed > 0 else 0
                print(
                    f"  [{i+1:>6,}/{len(tests):,}] "
                    f"accuracy: {acc:>6.2f}%  "
                    f"({correct:,}/{total:,})  "
                    f"{rate:.1f} tests/sec  "
                    f"avg {sum(r.elapsed_ms for r in results)/len(results):.0f}ms/query"
                )

        elapsed_total = time.time() - t0

        # ── Per-degree breakdown ────────────────────────────────────────
        by_degree = defaultdict(lambda: {"correct": 0, "total": 0})
        for r in results:
            by_degree[r.degree]["total"] += 1
            if r.correct:
                by_degree[r.degree]["correct"] += 1

        print(f"\n  Results for context={ctx_len:,} bp:")
        print(f"  {'─'*60}")
        print(f"  Overall accuracy: {correct}/{total} = {correct/total*100:.2f}%")
        print(f"  Time: {elapsed_total:.1f}s ({total/elapsed_total:.1f} tests/sec)")
        print()
        print(f"  By branching degree:")
        for deg in sorted(by_degree):
            d = by_degree[deg]
            acc = d["correct"] / d["total"] * 100
            print(f"    degree {deg}: {d['correct']}/{d['total']} = {acc:.2f}%")

        # ── Confidence distribution ─────────────────────────────────────
        confidences = [r.confidence for r in results]
        correct_confs = [r.confidence for r in results if r.correct]
        wrong_confs = [r.confidence for r in results if not r.correct]

        print()
        print(f"  Confidence (P of correct base):")
        print(f"    Overall mean: {sum(confidences)/len(confidences):.4f}")
        if correct_confs:
            print(f"    When correct:  {sum(correct_confs)/len(correct_confs):.4f}")
        if wrong_confs:
            print(f"    When wrong:    {sum(wrong_confs)/len(wrong_confs):.4f}")

        # ── Error analysis ──────────────────────────────────────────────
        errors = [r for r in results if not r.correct]
        if errors:
            print()
            print(f"  Worst errors (lowest confidence in correct base):")
            errors_sorted = sorted(errors, key=lambda r: r.confidence)
            for r in errors_sorted[:10]:
                print(
                    f"    pos={r.position:>9,}: "
                    f"...{r.prefix[-15:]}[{r.correct_base}] "
                    f"predicted [{r.predicted_base}] "
                    f"P(correct)={r.confidence:.4f} "
                    f"P(predicted)={r.top_prob:.4f}"
                )

        # ── What this means for reconstruction ─────────────────────────
        wrong_turns = total - correct
        expected_contigs = wrong_turns + 1
        avg_contig = len(genome) / expected_contigs
        print()
        print(f"  → Reconstruction impact:")
        print(f"    Wrong turns: {wrong_turns:,}")
        print(f"    Expected contigs: ~{expected_contigs:,}")
        print(f"    Average contig size: ~{avg_contig:,.0f} bp")
        if avg_contig > 100_000:
            print(f"    VERDICT: EXCELLENT — competitive with short-read assembly")
        elif avg_contig > 10_000:
            print(f"    VERDICT: GOOD — viable for gene panels")
        elif avg_contig > 1_000:
            print(f"    VERDICT: MARGINAL — needs improvement")
        else:
            print(f"    VERDICT: POOR — SBH 2.0 not viable at this k/context")

        all_results[ctx_len] = {
            "context_length": ctx_len,
            "total": total,
            "correct": correct,
            "accuracy": correct / total,
            "wrong_turns": wrong_turns,
            "expected_contigs": expected_contigs,
            "avg_contig_bp": avg_contig,
            "elapsed_seconds": elapsed_total,
            "by_degree": {
                deg: {"correct": d["correct"], "total": d["total"],
                      "accuracy": d["correct"] / d["total"]}
                for deg, d in by_degree.items()
            },
            "confidence_mean": sum(confidences) / len(confidences),
        }

    # ── Save results ────────────────────────────────────────────────────
    if output_path:
        output_path.parent.mkdir(parents=True, exist_ok=True)
        with open(output_path, "w") as f:
            json.dump(all_results, f, indent=2, default=str)
        print(f"\nResults saved to {output_path}")

    return all_results


# ── Verdict ─────────────────────────────────────────────────────────────

def print_verdict(results: dict, k: int, genome_len: int):
    print()
    print("=" * 70)
    print("THE VERDICT")
    print("=" * 70)
    print()

    for ctx_len, r in sorted(results.items()):
        acc = r["accuracy"] * 100
        contigs = r["expected_contigs"]
        avg = r["avg_contig_bp"]
        print(f"  context={ctx_len:>6,} bp: accuracy={acc:.2f}% → "
              f"~{contigs:,} contigs, ~{avg:,.0f} bp avg")

    print()
    best = max(results.values(), key=lambda r: r["accuracy"])
    acc = best["accuracy"] * 100
    print(f"  Best accuracy: {acc:.2f}% (context={best['context_length']:,} bp)")
    print()

    if acc >= 95:
        print("  ✓ SBH 2.0 IS VIABLE for E. coli.")
        print("    Evo2 resolves branch-point ambiguities with sufficient accuracy")
        print("    to produce a high-quality assembly from k-mer spectrum alone.")
    elif acc >= 80:
        print("  ~ SBH 2.0 IS VIABLE FOR GENE PANELS.")
        print("    Accuracy is sufficient for targeted sequencing of known loci")
        print("    but not for whole-genome assembly.")
    elif acc >= 50:
        print("  △ SBH 2.0 NEEDS MORE WORK.")
        print("    Evo2 does better than random but not well enough.")
        print("    Consider: longer k, multiset mode, fine-tuning, or hybrid probes.")
    else:
        print("  ✗ SBH 2.0 IS DEAD (for this configuration).")
        print("    Evo2 cannot resolve branch-point ambiguities at k={k}.")
        print("    The information gap is too large for the prior to bridge.")

    print()
    print("─" * 70)
    print("  Next steps:")
    print("  • If accuracy > 80%: build full reconstruction pipeline, test on")
    print("    harder genomes (yeast, human BRCA1)")
    print("  • If accuracy 50-80%: try k=25 or k=31, try multiset mode,")
    print("    try fine-tuning Evo2 on bacterial genomes")
    print("  • If accuracy < 50%: try fundamentally different probe designs")
    print("    (e.g., paired probes, positional probes)")
    print("─" * 70)


# ── Entry point ─────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(description="Test Evo2 on E. coli branch points")
    parser.add_argument("--k", type=int, default=20, help="k-mer size (default 20)")
    parser.add_argument("--model", default="evo2_7b", help="Evo2 model name")
    parser.add_argument("--device", default="cuda:0", help="PyTorch device")
    parser.add_argument("--quick", action="store_true", help="Test first 100 branch points only")
    parser.add_argument("--dry-run", action="store_true", help="Use random scorer (no GPU)")
    parser.add_argument("--output", type=str, default=None, help="Output JSON path")
    parser.add_argument(
        "--context-lengths", type=int, nargs="+",
        default=[100, 500, 1000, 5000, 10000],
        help="Context window sizes to test",
    )
    args = parser.parse_args()

    print()
    print("=" * 70)
    print("THE DEFINITIVE EXPERIMENT")
    print("Can Evo2 resolve de Bruijn branch-point ambiguities?")
    print("=" * 70)
    print()

    # Load genome
    print("Step 1: Load E. coli K-12 genome")
    genome = load_genome()
    print(f"  Length: {len(genome):,} bp")
    print()

    # Extract branch tests
    print(f"Step 2: Extract branch points (k={args.k})")
    tests = extract_branch_tests(genome, args.k)
    print(f"  Total branch-point occurrences: {len(tests):,}")

    # Degree distribution
    by_deg = defaultdict(int)
    for t in tests:
        by_deg[t.degree] += 1
    for deg in sorted(by_deg):
        print(f"    degree {deg}: {by_deg[deg]:,} occurrences")

    if args.quick:
        tests = tests[:100]
        print(f"  Quick mode: testing first {len(tests)} only")

    print()

    # Load scorer
    print("Step 3: Load scorer")
    if args.dry_run:
        print("  DRY RUN — using random predictions (no GPU needed)")
        scorer = DryRunScorer()
    else:
        scorer = Evo2Scorer(model_name=args.model, device=args.device)
    print()

    # Run experiment
    print("Step 4: Test Evo2 on every branch point")
    output_path = Path(args.output) if args.output else (
        Path(__file__).parent / ".cache" / f"evo2_branch_results_k{args.k}.json"
    )

    results = run_experiment(
        genome=genome,
        tests=tests,
        scorer=scorer,
        context_lengths=args.context_lengths,
        output_path=output_path,
    )

    # Verdict
    print_verdict(results, args.k, len(genome))


if __name__ == "__main__":
    main()
