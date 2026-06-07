#!/usr/bin/env python3
"""
Multi-seed repetition of the headline k-independence table (paper Table 2).

The paper's tab:experimental reported a single trial (seed=42). A reviewer
flagged the absence of error bars and the non-monotone r_collapse. This script
re-runs the exact configuration (n=300, D=15, f=0.3) across many random seeds
and reports mean +/- std for r_collapse, r_concat, V, and savings, so the table
can carry confidence information instead of a single draw.

Output: results/e8_multiseed.csv  (one row per k with aggregate statistics)
"""

import os
import sys
import csv
import math
import statistics as stt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from prototype_v3 import MsRIndexV3, generate_shared_variant_strings
from run_experiments import compute_ref_runs

RESULTS_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results')
os.makedirs(RESULTS_DIR, exist_ok=True)

N = 300
D = 15
FREQ = 0.3
K_VALUES = [2, 4, 8, 16, 32, 64]
SEEDS = list(range(1000, 1000 + 20))   # 20 independent seeds


def agg(xs):
    m = stt.mean(xs)
    s = stt.stdev(xs) if len(xs) > 1 else 0.0
    # 95% CI half-width (normal approx)
    ci = 1.96 * s / math.sqrt(len(xs)) if len(xs) > 1 else 0.0
    return m, s, ci


def main():
    print("=" * 78)
    print(f"E8: multi-seed k-independence  (n={N}, D={D}, f={FREQ}, "
          f"{len(SEEDS)} seeds)")
    print("=" * 78)

    rows = []
    for k in K_VALUES:
        rcol, rcat, rproj, Vs, rrefs, savings = [], [], [], [], [], []
        for seed in SEEDS:
            ref, strings = generate_shared_variant_strings(
                N, k, D, freq=FREQ, seed=seed)
            r_ref = compute_ref_runs(ref)
            idx = MsRIndexV3.build(strings)
            st = idx.stats()
            rcol.append(st.r_collapse)
            rcat.append(st.r_concat)
            rproj.append(st.r_proj)
            Vs.append(st.V)
            rrefs.append(r_ref)
            savings.append((1.0 - st.r_collapse / st.r_concat) * 100.0)

        rc_m, rc_s, rc_ci = agg(rcol)
        ct_m, ct_s, ct_ci = agg(rcat)
        v_m, v_s, _ = agg(Vs)
        sv_m, sv_s, _ = agg(savings)
        rr_m, _, _ = agg(rrefs)

        row = {
            'k': k, 'n': N, 'D': D, 'freq': FREQ, 'seeds': len(SEEDS),
            'r_ref_mean': round(rr_m, 1),
            'r_collapse_mean': round(rc_m, 1), 'r_collapse_std': round(rc_s, 1),
            'r_collapse_ci95': round(rc_ci, 1),
            'r_concat_mean': round(ct_m, 1), 'r_concat_std': round(ct_s, 1),
            'r_concat_ci95': round(ct_ci, 1),
            'V_mean': round(v_m, 1), 'V_std': round(v_s, 1),
            'savings_mean_pct': round(sv_m, 1), 'savings_std_pct': round(sv_s, 1),
        }
        rows.append(row)
        print(f"  k={k:>3}: r_collapse={rc_m:6.1f}+/-{rc_s:4.1f}  "
              f"r_concat={ct_m:6.1f}+/-{ct_s:4.1f}  "
              f"V={v_m:5.1f}+/-{v_s:4.1f}  "
              f"savings={sv_m:4.1f}%+/-{sv_s:3.1f}  (r_ref={rr_m:.1f})")

    csv_path = os.path.join(RESULTS_DIR, 'e8_multiseed.csv')
    with open(csv_path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)
    print(f"\nSaved {csv_path}")


if __name__ == "__main__":
    main()
