#!/bin/bash
set -euo pipefail

echo "=== Setting up Human Genome Analysis on VAST AI ==="
echo "$(date)"
echo ""

# Install numpy (only dependency)
echo "Step 1: Installing numpy..."
pip install numpy 2>&1 | tail -3
echo "Done."
echo ""

# Verify memory
echo "Step 2: System info..."
python3 -c "
import os
mem_gb = os.sysconf('SC_PAGE_SIZE') * os.sysconf('SC_PHYS_PAGES') / (1024**3)
print(f'RAM: {mem_gb:.1f} GB')
print(f'CPUs: {os.cpu_count()}')
"
echo ""

echo "Step 3: Running analysis..."
python3 -u /workspace/human_genome_analysis.py 2>&1 | tee /workspace/human_results.txt
echo ""

echo "=== Analysis complete ==="
