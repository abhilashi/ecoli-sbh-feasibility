# SBH Feasibility Study: Can AI + Better Probes Crack Sequencing by Hybridization?

An empirical study testing whether Sequencing by Hybridization (SBH) can work for genome reconstruction, using E. coli K-12 MG1655 as the primary test case and scaling to the human genome.

## Key Findings

| Experiment | Result |
|---|---|
| Evo2 (7B DNA model) at branch points | **65.6% accuracy** -- above random (46%), below viable (99%+) |
| Spectrum constraint (chip data alone) | **0% resolved** -- mathematically impossible in set-mode SBH |
| Hybrid probe design (short + targeted) | **98.4% effective accuracy** on E. coli with 200bp max probes |
| Human genome at k=20 | **74M branch points** -- not feasible on a single chip |

## The Core Insight

The path to low-cost SBH is **not better algorithms -- it is a better chip**. A two-layer microarray with short probes (k=20) for bulk coverage and targeted longer probes at branch points resolves nearly all ambiguities in E. coli.

## Experiments

| File | Description |
|---|---|
| `experiments/ecoli_debruijn_analysis.py` | De Bruijn graph statistics for E. coli at various k values |
| `experiments/ecoli_branch_point_analysis.py` | Branch-point deep dive: context distinguishability, repeat distances |
| `experiments/ecoli_evo2_branch_test.py` | **The Evo2 experiment** -- tests AI at every branch point (requires GPU) |
| `experiments/spectrum_constraint_sim.py` | Proves spectrum constraints cannot resolve branches (0%) |
| `experiments/repeat_characterization.py` | Characterizes every repeat, designs minimum probe set |
| `experiments/human_genome_analysis.py` | Scales the analysis to the full human genome (requires ~64GB+ RAM) |
| `experiments/generate_report.py` | Generates the PDF report with full glossary |

## Reconstructor

| File | Description |
|---|---|
| `reconstructors/evo2_guided.py` | Evo2-guided de Bruijn graph reconstructor -- uses AI at branch points |

## Running

Most experiments run locally on the cached E. coli genome:

```bash
pip install numpy
python3 experiments/ecoli_debruijn_analysis.py      # ~30s, downloads genome
python3 experiments/ecoli_branch_point_analysis.py   # ~60s
python3 experiments/spectrum_constraint_sim.py       # ~20s
python3 experiments/repeat_characterization.py       # ~5s
python3 experiments/generate_report.py               # generates PDF
```

The Evo2 experiment requires a GPU with 24GB+ VRAM:
```bash
bash experiments/vast_setup.sh                       # sets up VAST AI instance
python3 experiments/ecoli_evo2_branch_test.py        # ~45 min on RTX 3090
```

The human genome analysis requires 64GB+ RAM:
```bash
python3 experiments/human_genome_analysis.py         # ~90 min on 503GB RAM instance
```

## Report

The full PDF report with glossary is at `experiments/ecoli_evo2_report.pdf`.

## Numbers at a Glance

### E. coli K-12 (k=20)
- Genome: 4,641,652 bp
- Branch points: 1,390 unique, 5,662 instances
- Repeat rate: 2.14%
- Hybrid chip: 4.57M total probes (fits on Affymetrix chip)

### Human Genome (k=20)
- Genome: 2,937,655,681 bp
- Branch points: 74,077,158 unique, 665,492,596 instances
- Repeat rate: 22.58%
- Would need ~2.94 billion probes (not feasible on single chip)
