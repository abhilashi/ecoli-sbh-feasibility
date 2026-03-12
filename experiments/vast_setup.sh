#!/bin/bash
set -euo pipefail

echo "=== Setting up Evo2 experiment on VAST AI ==="
echo "$(date)"
echo ""

# Install evo2 and dependencies
echo "Step 1: Installing evo2..."
pip install torch==2.7.1 --index-url https://download.pytorch.org/whl/cu128 2>&1 | tail -3
pip install flash-attn==2.8.0.post2 --no-build-isolation 2>&1 | tail -3
pip install evo2 requests 2>&1 | tail -3
echo "Done."
echo ""

# Verify GPU
echo "Step 2: Verifying GPU..."
python3 -c "
import torch
print(f'CUDA available: {torch.cuda.is_available()}')
print(f'GPU: {torch.cuda.get_device_name(0)}')
print(f'VRAM: {torch.cuda.get_device_properties(0).total_mem / 1e9:.1f} GB')
"
echo ""

# Quick model load test
echo "Step 3: Loading Evo2 7B (this downloads ~14GB on first run)..."
python3 -c "
from evo2 import Evo2
import torch
model = Evo2('evo2_7b')
print('Model loaded successfully.')

# Discover token IDs
for base in 'ACGT':
    tid = model.tokenizer.tokenize(base)
    print(f'  Token ID for {base}: {tid}')

# Quick test
input_ids = torch.tensor(model.tokenizer.tokenize('ACGTACGT'), dtype=torch.int).unsqueeze(0).to('cuda:0')
with torch.no_grad():
    logits, _ = model(input_ids)
print(f'  Logits shape: {logits.shape}')
print('Evo2 is working.')
"
echo ""

echo "=== Setup complete. Ready to run experiment. ==="
