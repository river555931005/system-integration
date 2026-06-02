#!/usr/bin/env python3
"""Quick debug: check alignment of downloaded sequences vs reference."""
import os

BASE = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results')

def parse_fasta(path):
    recs, hdr, parts = [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line: continue
            if line.startswith('>'):
                if hdr: recs.append((hdr, ''.join(parts).upper()))
                hdr, parts = line[1:], []
            else:
                parts.append(line)
    if hdr: recs.append((hdr, ''.join(parts).upper()))
    return recs

ref_recs = parse_fasta(os.path.join(BASE, 'sars_reference_window.fa'))
_, ref_w = ref_recs[0]
print(f"Reference window: len={len(ref_w)}")
print(f"  head: {ref_w[:80]}")

dl_recs = parse_fasta(os.path.join(BASE, 'sars_spike_window.fasta'))
print(f"\n{len(dl_recs)} downloaded windows")
for hdr, seq in dl_recs[:4]:
    snps = sum(a!=b for a,b in zip(ref_w, seq))
    seed = seq[:20]
    pos_in_ref = ref_w.find(seed)
    print(f"  {hdr}: len={len(seq)}, SNPs={snps}, seed20_in_ref={pos_in_ref}, head={seq[:60]}")

# Find where seed of first seq appears in the reference window
seed = dl_recs[0][1][:20]
print(f"\nSeed of first seq: '{seed}'")
print(f"Found at pos in ref_window: {ref_w.find(seed)}")
print(f"Found reversed in ref_window: {ref_w.find(seed[::-1])}")
