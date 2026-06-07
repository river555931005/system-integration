#!/usr/bin/env python3
"""
Comprehensive Experiment Suite for Multi-String r-Index
=======================================================

Experiments:
  E1: r_collapse k-independence (varying k, fixed D)
  E2: r_collapse vs mutation density (varying D, fixed k)
  E3: Variant frequency effect on V (varying freq, fixed k, D)
  E4: String length scaling (varying n)
  E5: Projection vs Collapse comparison
  E6: Space breakdown analysis

Outputs CSV files to results/ directory for plotting.
"""

import os
import sys
import csv
import time
import random
from typing import List, Tuple, Dict

# Add parent path for imports
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from prototype_v3 import (
    MsRIndexV3, generate_similar_strings, generate_shared_variant_strings,
    concatenate_collection, make_sentinel, build_suffix_array, build_bwt,
    count_runs, compute_rlbwt
)

RESULTS_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results')
os.makedirs(RESULTS_DIR, exist_ok=True)


def compute_ref_runs(ref: str) -> int:
    """Compute r_ref for a reference string."""
    text = ref + make_sentinel(0)
    sa = build_suffix_array(text)
    bwt = build_bwt(text, sa)
    return count_runs(bwt)


# ============================================================
# E1: k-Independence of r_collapse
# ============================================================

def experiment_k_independence():
    """Fix D and vary k. Show r_collapse is nearly constant."""
    print("\n" + "=" * 80)
    print("E1: k-Independence of r_collapse")
    print("=" * 80)

    results = []
    for n in [200, 500]:
        for D in [10, 20]:
            for freq in [0.1, 0.3, 0.5]:
                ref_text = None
                r_ref = None
                for k in [1, 2, 4, 8, 16, 32, 48, 64]:
                    t0 = time.time()

                    if k == 1:
                        rng = random.Random(42)
                        ref = ''.join(rng.choice("ACGT") for _ in range(n))
                        r_ref = compute_ref_runs(ref)
                        ref_text = ref
                        row = {
                            'n': n, 'D': D, 'freq': freq, 'k': k,
                            'r_ref': r_ref, 'r_concat': r_ref,
                            'r_collapse': r_ref, 'r_proj': r_ref,
                            'V': 0, 'total_space': r_ref,
                            'time_s': 0,
                        }
                    else:
                        ref, strings = generate_shared_variant_strings(
                            n, k, D, freq=freq, seed=42)
                        if ref_text is None:
                            ref_text = ref
                            r_ref = compute_ref_runs(ref)

                        idx = MsRIndexV3.build(strings)
                        st = idx.stats()
                        elapsed = time.time() - t0

                        row = {
                            'n': n, 'D': D, 'freq': freq, 'k': k,
                            'r_ref': r_ref, 'r_concat': st.r_concat,
                            'r_collapse': st.r_collapse, 'r_proj': st.r_proj,
                            'V': st.V, 'total_space': st.total_space,
                            'time_s': elapsed,
                        }

                    results.append(row)
                    print(f"  n={n} D={D} freq={freq:.1f} k={k:>3}: "
                          f"r_concat={row['r_concat']:>5} "
                          f"r_collapse={row['r_collapse']:>5} "
                          f"V={row['V']:>4} "
                          f"total={row['total_space']:>5} "
                          f"({row['time_s']:.2f}s)")

    # Save CSV
    csv_path = os.path.join(RESULTS_DIR, 'e1_k_independence.csv')
    with open(csv_path, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=results[0].keys())
        writer.writeheader()
        writer.writerows(results)
    print(f"\nResults saved to {csv_path}")


# ============================================================
# E2: r_collapse vs mutation density
# ============================================================

def experiment_mutation_density():
    """Fix k and vary D. Show how r_collapse scales with mutations."""
    print("\n" + "=" * 80)
    print("E2: r_collapse vs Mutation Density")
    print("=" * 80)

    results = []
    n = 300
    for k in [4, 16, 32]:
        for D in [0, 2, 5, 10, 15, 20, 30, 40, 50]:
            if D == 0:
                rng = random.Random(42)
                ref = ''.join(rng.choice("ACGT") for _ in range(n))
                strings = [ref] * k
                r_ref = compute_ref_runs(ref)
            else:
                ref, strings = generate_shared_variant_strings(
                    n, k, D, freq=0.3, seed=42)
                r_ref = compute_ref_runs(ref)

            idx = MsRIndexV3.build(strings)
            st = idx.stats()

            row = {
                'n': n, 'k': k, 'D': D,
                'r_ref': r_ref, 'r_concat': st.r_concat,
                'r_collapse': st.r_collapse, 'V': st.V,
                'total_space': st.total_space,
                'savings_pct': (1.0 - st.compression) * 100,
            }
            results.append(row)
            print(f"  k={k:>2} D={D:>3}: r_concat={st.r_concat:>5} "
                  f"r_collapse={st.r_collapse:>5} V={st.V:>4} "
                  f"savings={row['savings_pct']:.1f}%")

    csv_path = os.path.join(RESULTS_DIR, 'e2_mutation_density.csv')
    with open(csv_path, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=results[0].keys())
        writer.writeheader()
        writer.writerows(results)
    print(f"\nResults saved to {csv_path}")


# ============================================================
# E3: Variant frequency effect
# ============================================================

def experiment_variant_frequency():
    """Fix k, D and vary variant frequency. Show V dependence on freq."""
    print("\n" + "=" * 80)
    print("E3: Variant Frequency Effect on Space")
    print("=" * 80)

    results = []
    n = 300
    D = 20
    for k in [8, 32]:
        for freq in [0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5]:
            ref, strings = generate_shared_variant_strings(
                n, k, D, freq=freq, seed=42)
            idx = MsRIndexV3.build(strings)
            st = idx.stats()

            # Theoretical V prediction
            V_theory = int(D * min(freq, 1 - freq) * k)

            row = {
                'n': n, 'k': k, 'D': D, 'freq': freq,
                'r_concat': st.r_concat, 'r_collapse': st.r_collapse,
                'V': st.V, 'V_theory': V_theory,
                'total_space': st.total_space,
                'savings_pct': (1.0 - st.compression) * 100,
            }
            results.append(row)
            print(f"  k={k:>2} freq={freq:.2f}: "
                  f"r_concat={st.r_concat:>5} r_collapse={st.r_collapse:>5} "
                  f"V={st.V:>4} V_theory={V_theory:>4} "
                  f"savings={row['savings_pct']:.1f}%")

    csv_path = os.path.join(RESULTS_DIR, 'e3_variant_frequency.csv')
    with open(csv_path, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=results[0].keys())
        writer.writeheader()
        writer.writerows(results)
    print(f"\nResults saved to {csv_path}")


# ============================================================
# E4: String length scaling
# ============================================================

def experiment_length_scaling():
    """Fix k, D/n ratio and vary n. Show construction scales linearly."""
    print("\n" + "=" * 80)
    print("E4: String Length Scaling")
    print("=" * 80)

    results = []
    k = 8
    for n in [50, 100, 200, 300, 500]:
        D = max(1, n // 20)  # 5% mutation density
        ref, strings = generate_shared_variant_strings(
            n, k, D, freq=0.3, seed=42)

        t0 = time.time()
        idx = MsRIndexV3.build(strings)
        elapsed = time.time() - t0

        st = idx.stats()
        N = n * k + k  # total concatenation length

        row = {
            'n': n, 'k': k, 'D': D, 'N': N,
            'r_concat': st.r_concat, 'r_collapse': st.r_collapse,
            'V': st.V, 'total_space': st.total_space,
            'build_time_s': elapsed,
        }
        results.append(row)
        print(f"  n={n:>4} D={D:>3} N={N:>5}: "
              f"r_concat={st.r_concat:>5} r_collapse={st.r_collapse:>5} "
              f"V={st.V:>4} time={elapsed:.3f}s")

    csv_path = os.path.join(RESULTS_DIR, 'e4_length_scaling.csv')
    with open(csv_path, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=results[0].keys())
        writer.writeheader()
        writer.writerows(results)
    print(f"\nResults saved to {csv_path}")


# ============================================================
# E5: Query time comparison
# ============================================================

def experiment_query_time():
    """Relative count-query timing across pattern lengths (Python prototype).

    WARNING (issue E3): these timings measure the Python *interpreter*
    overhead of the prototype, NOT the asymptotic query cost of the index.
    They are kept only to show the relative trend across pattern length m and
    must not be cited as index performance. The representative end-to-end
    timings (C++, count ~18 us, locate ~30-54 us/query at m=32, k up to 94)
    are produced by bench/benchmark.cpp and reported in SUMMARY.md section 7.
    Each output row is tagged accordingly so the CSV cannot be mistaken for
    the C++ numbers.
    """
    print("\n" + "=" * 80)
    print("E5: Count Query Time (Python prototype -- RELATIVE TREND ONLY)")
    print("=" * 80)
    print("  NOTE: measures Python interpreter overhead, not index complexity.")
    print("  For representative timings see bench/benchmark.cpp / SUMMARY.md sec 7.")

    results = []
    n = 300
    k = 16
    D = 15
    ref, strings = generate_shared_variant_strings(n, k, D, freq=0.3, seed=42)
    idx = MsRIndexV3.build(strings)
    st = idx.stats()
    print(f"  Index: n={n} k={k} D={D} r_concat={st.r_concat} "
          f"r_collapse={st.r_collapse} V={st.V}")

    rng = random.Random(42)
    for m in [4, 8, 16, 32, 64]:
        # Generate random patterns from reference
        num_queries = 100
        patterns = []
        for _ in range(num_queries):
            if m <= len(ref):
                start = rng.randint(0, len(ref) - m)
                patterns.append(ref[start:start + m])
            else:
                patterns.append(ref[:m])

        # Time count queries
        t0 = time.time()
        total_count = 0
        for pat in patterns:
            total_count += idx.count(pat)
        elapsed = time.time() - t0

        avg_time_us = (elapsed / num_queries) * 1e6

        row = {
            'm': m, 'num_queries': num_queries,
            'total_time_s': elapsed, 'avg_time_us': avg_time_us,
            'total_occurrences': total_count,
            'measurement': 'python_interpreter_overhead_not_representative',
        }
        results.append(row)
        print(f"  m={m:>3}: {num_queries} queries in {elapsed:.4f}s "
              f"({avg_time_us:.1f} us/query), total_occ={total_count}")

    csv_path = os.path.join(RESULTS_DIR, 'e5_query_time.csv')
    with open(csv_path, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=results[0].keys())
        writer.writeheader()
        writer.writerows(results)
    print(f"\nResults saved to {csv_path}")


# ============================================================
# E6: Space breakdown
# ============================================================

def experiment_space_breakdown():
    """Detailed space breakdown by component."""
    print("\n" + "=" * 80)
    print("E6: Space Breakdown Analysis")
    print("=" * 80)

    results = []
    n = 300
    D = 15
    freq = 0.3

    print(f"  {'k':>4} | {'RLBWT_orig':>11} | {'RLBWT_coll':>11} | "
          f"{'Variants':>9} | {'SA_samples':>10} | {'Total_orig':>11} | "
          f"{'Total_v3':>9} | {'Savings':>8}")
    print("  " + "-" * 95)

    for k in [2, 4, 8, 16, 32, 48, 64]:
        ref, strings = generate_shared_variant_strings(n, k, D, freq=freq, seed=42)
        idx = MsRIndexV3.build(strings)
        st = idx.stats()

        # Space in "words" (each run = 1 word for char + 1 for length = 2 words)
        rlbwt_orig_words = st.r_concat * 2
        rlbwt_coll_words = st.r_collapse * 2
        variant_words = st.V * 3  # (pos, orig_char, collapsed_char)
        sa_samples = st.r_concat * 2  # 2 samples per original run

        total_orig = rlbwt_orig_words + sa_samples
        total_v3 = rlbwt_coll_words + variant_words + sa_samples

        savings = (1.0 - total_v3 / total_orig) * 100 if total_orig > 0 else 0

        row = {
            'k': k, 'n': n, 'D': D,
            'rlbwt_orig_words': rlbwt_orig_words,
            'rlbwt_collapse_words': rlbwt_coll_words,
            'variant_words': variant_words,
            'sa_sample_words': sa_samples,
            'total_orig_words': total_orig,
            'total_v3_words': total_v3,
            'savings_pct': savings,
        }
        results.append(row)
        print(f"  {k:>4} | {rlbwt_orig_words:>11} | {rlbwt_coll_words:>11} | "
              f"{variant_words:>9} | {sa_samples:>10} | {total_orig:>11} | "
              f"{total_v3:>9} | {savings:>7.1f}%")

    csv_path = os.path.join(RESULTS_DIR, 'e6_space_breakdown.csv')
    with open(csv_path, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=results[0].keys())
        writer.writeheader()
        writer.writerows(results)
    print(f"\nResults saved to {csv_path}")


# ============================================================
# Main
# ============================================================

def main():
    print("Multi-String r-Index: Comprehensive Experiment Suite")
    print("=" * 80)

    experiment_k_independence()
    experiment_mutation_density()
    experiment_variant_frequency()
    experiment_length_scaling()
    experiment_query_time()
    experiment_space_breakdown()

    # E7: numerical verification of the core theoretical bound (issue E4)
    from verify_bound import main as verify_bound_main
    verify_bound_main()

    print("\n" + "=" * 80)
    print("All experiments completed. Results in: " + RESULTS_DIR)
    print("=" * 80)


if __name__ == "__main__":
    main()
