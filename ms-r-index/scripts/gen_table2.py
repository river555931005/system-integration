#!/usr/bin/env python3
"""Generate missing Table 2 rows: k=4 and k=16, n=300, D=15, f=0.3."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from prototype_v3 import MsRIndexV3, generate_shared_variant_strings

def run(k):
    ref, strings = generate_shared_variant_strings(300, k, 15, freq=0.3, seed=42)
    idx = MsRIndexV3.build(strings)
    st = idx.stats()
    savings = round((1 - st.r_collapse / st.r_concat) * 100)
    ratio = round(st.r_collapse / st.r_concat, 2)
    print(f"k={k}: r_collapse={st.r_collapse}  r_concat={st.r_concat}  savings={savings}%  ratio={ratio}")

run(4)
run(16)
