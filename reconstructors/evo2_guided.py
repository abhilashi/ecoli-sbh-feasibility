"""Evo2-guided de Bruijn graph reconstructor.

Uses the Evo2 genomic foundation model as a prior to resolve branch-point
ambiguities in the de Bruijn graph built from a k-mer spectrum.

At non-branching nodes the walk is deterministic (no AI needed).
At branch points (out-degree > 1), Evo2 scores each candidate next base
and the highest-probability edge is followed.

Requirements:
    pip install evo2          # see https://github.com/ArcInstitute/evo2
    GPU with ≥16 GB VRAM (7B model in float16)
"""

from __future__ import annotations

import logging
from collections import defaultdict, deque
from typing import TYPE_CHECKING

from genovae.types import BaseReconstructor

if TYPE_CHECKING:
    import torch

logger = logging.getLogger(__name__)


class Evo2GuidedReconstructor(BaseReconstructor):
    """De Bruijn graph reconstructor guided by Evo2 at branch points.

    Args:
        model_name: Evo2 model identifier (default "evo2_7b").
        context_window: Max bases of reconstructed context to feed Evo2
            at each branch point.  Longer = more accurate but slower.
        device: PyTorch device string (default "cuda:0").
        fallback_strategy: What to do when Evo2 is unavailable.
            "deterministic" picks the lexicographically first edge.
            "error" raises an ImportError.
    """

    def __init__(
        self,
        model_name: str = "evo2_7b",
        context_window: int = 10_000,
        device: str = "cuda:0",
        fallback_strategy: str = "deterministic",
    ):
        self.model_name = model_name
        self.context_window = context_window
        self.device = device
        self.fallback_strategy = fallback_strategy
        self._model = None
        self._torch = None

    def setup(self):
        """Load the Evo2 model onto GPU."""
        try:
            import torch
            from evo2 import Evo2

            self._torch = torch
            logger.info("Loading %s onto %s...", self.model_name, self.device)
            self._model = Evo2(self.model_name)
            logger.info("Evo2 loaded.")
        except ImportError:
            if self.fallback_strategy == "error":
                raise
            logger.warning(
                "evo2 package not available — using deterministic fallback. "
                "Install with: pip install evo2"
            )

    # ── Public API ──────────────────────────────────────────────────────

    def reconstruct(self, signal: dict) -> str:
        kmers_raw = signal.get("kmers", set())
        k = signal.get("k", 8)
        mode = signal.get("mode", "set")

        if not kmers_raw:
            return ""

        graph = self._build_graph(kmers_raw, mode)
        in_degree, out_degree, all_nodes = self._build_degree_info(graph)

        # Sort edges at each node for deterministic fallback order
        for node in graph:
            graph[node].sort()

        start = self._find_start_node(in_degree, out_degree, all_nodes)
        if start is None:
            return ""

        # Guided walk through the graph
        sequence = self._guided_walk(graph, start, k)

        # Check if we used all edges — if not, assemble remaining as contigs
        total_edges = sum(len(e) for e in graph.values())
        if total_edges > 0:
            remaining_contigs = self._collect_remaining_contigs(graph, k)
            if remaining_contigs:
                sequence = sequence + "N" + "N".join(remaining_contigs)

        return sequence

    def metadata(self) -> dict:
        return {
            "name": "Evo2-Guided Reconstructor",
            "model": self.model_name,
            "context_window": self.context_window,
            "description": (
                f"De Bruijn graph walk guided by {self.model_name} "
                f"at branch points (context={self.context_window}bp)"
            ),
        }

    # ── Graph construction ──────────────────────────────────────────────

    def _build_graph(self, kmers_raw, mode: str) -> dict[str, list[str]]:
        graph: dict[str, list[str]] = defaultdict(list)
        if mode == "multiset" and isinstance(kmers_raw, dict):
            for kmer, count in kmers_raw.items():
                prefix, suffix = kmer[:-1], kmer[1:]
                for _ in range(count):
                    graph[prefix].append(suffix)
        else:
            for kmer in kmers_raw:
                prefix, suffix = kmer[:-1], kmer[1:]
                graph[prefix].append(suffix)
        return graph

    def _build_degree_info(self, graph):
        in_degree: dict[str, int] = defaultdict(int)
        out_degree: dict[str, int] = defaultdict(int)
        all_nodes: set[str] = set()
        for prefix, suffixes in graph.items():
            out_degree[prefix] += len(suffixes)
            all_nodes.add(prefix)
            for s in suffixes:
                in_degree[s] += 1
                all_nodes.add(s)
        return in_degree, out_degree, all_nodes

    def _find_start_node(self, in_degree, out_degree, all_nodes) -> str | None:
        # Prefer node with out - in == 1 (Eulerian path start)
        for node in sorted(all_nodes):
            if out_degree.get(node, 0) - in_degree.get(node, 0) == 1:
                return node
        # Fallback: any node with outgoing edges
        for node in sorted(all_nodes):
            if out_degree.get(node, 0) > 0:
                return node
        return None

    # ── Guided walk ─────────────────────────────────────────────────────

    def _guided_walk(self, graph: dict[str, list[str]], start: str, k: int) -> str:
        """Walk the de Bruijn graph. At branch points, use Evo2 to choose."""
        sequence = start  # First (k-1) bases
        current = start
        branch_count = 0
        ai_decisions = 0

        while graph[current]:
            edges = graph[current]

            if len(edges) == 1:
                # No ambiguity — deterministic step
                chosen = edges[0]
            else:
                # Branch point — ask Evo2
                branch_count += 1
                chosen = self._pick_branch(sequence, current, edges)
                ai_decisions += 1

            # Remove the chosen edge
            graph[current].remove(chosen)

            # Extend the sequence by one base (the new character in the suffix)
            sequence += chosen[-1]
            current = chosen

        logger.info(
            "Walk complete: %d bp, %d branch points, %d AI decisions",
            len(sequence), branch_count, ai_decisions,
        )
        return sequence

    def _pick_branch(
        self, context_seq: str, current_node: str, edges: list[str]
    ) -> str:
        """Choose which edge to follow at a branch point.

        Each edge leads to a (k-1)-mer suffix. The last character of the
        suffix is the discriminating base. We ask Evo2: given the sequence
        reconstructed so far, which next base is most likely?
        """
        if self._model is None:
            # Deterministic fallback: pick first (alphabetically sorted)
            return edges[0]

        # Candidate next bases (the distinguishing character)
        candidate_bases = [edge[-1] for edge in edges]

        # Trim context to window size
        ctx = context_seq[-self.context_window:]

        # Get Evo2's next-token probabilities
        probs = self._score_next_base(ctx)  # dict: base → probability

        # Pick the edge whose final base has highest probability
        best_edge = max(edges, key=lambda e: probs.get(e[-1], 0.0))
        return best_edge

    def _score_next_base(self, context: str) -> dict[str, float]:
        """Ask Evo2 for P(next_base | context) over {A, C, G, T}.

        Returns a dict mapping each base to its probability.
        """
        torch = self._torch
        model = self._model

        input_ids = torch.tensor(
            model.tokenizer.tokenize(context),
            dtype=torch.int,
        ).unsqueeze(0).to(self.device)

        with torch.no_grad():
            logits, _ = model(input_ids)

        # logits shape: (1, seq_len, vocab_size)
        # Last position predicts next token
        next_logits = logits[0, -1, :]  # (vocab_size,)

        # Get token IDs for each base
        base_probs = {}
        for base in "ACGT":
            token_id = model.tokenizer.tokenize(base)[0]
            base_probs[base] = next_logits[token_id].item()

        # Softmax over just the 4 bases (renormalize)
        import math
        max_logit = max(base_probs.values())
        exp_sum = sum(math.exp(v - max_logit) for v in base_probs.values())
        for base in base_probs:
            base_probs[base] = math.exp(base_probs[base] - max_logit) / exp_sum

        return base_probs

    # ── Remaining contigs ───────────────────────────────────────────────

    def _collect_remaining_contigs(
        self, graph: dict[str, list[str]], k: int
    ) -> list[str]:
        """Collect any remaining edges as contigs (for disconnected graphs)."""
        contigs = []
        for node in sorted(graph.keys()):
            while graph[node]:
                path = [node]
                current = node
                while graph[current]:
                    next_node = graph[current].pop(0)
                    path.append(next_node)
                    current = next_node
                if len(path) > 1:
                    seq = path[0]
                    for p in path[1:]:
                        seq += p[-1]
                    contigs.append(seq)
        contigs.sort(key=len, reverse=True)
        return contigs
