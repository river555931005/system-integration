#!/usr/bin/env python3
"""
Plot experiment results for Multi-String r-Index paper.

Generates publication-quality figures from CSV experiment data.
Requires: matplotlib, pandas (optional, can use csv module).
"""

import os
import csv
import sys

RESULTS_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results')

try:
    import matplotlib
    matplotlib.use('Agg')  # Non-interactive backend
    import matplotlib.pyplot as plt
    HAS_MATPLOTLIB = True
except ImportError:
    HAS_MATPLOTLIB = False
    print("WARNING: matplotlib not installed. Generating text-based plots only.")


def load_csv(filename):
    """Load CSV file into list of dicts."""
    path = os.path.join(RESULTS_DIR, filename)
    if not os.path.exists(path):
        print(f"  File not found: {path}")
        return []
    with open(path, 'r') as f:
        reader = csv.DictReader(f)
        return [row for row in reader]


def plot_k_independence():
    """Plot r_collapse vs k showing k-independence."""
    data = load_csv('e1_k_independence.csv')
    if not data:
        return

    if not HAS_MATPLOTLIB:
        print("\n--- E1: k-Independence (text plot) ---")
        for row in data:
            if int(row['k']) > 1 and row['n'] == '300':
                print(f"  k={row['k']:>3} r_concat={row['r_concat']:>5} "
                      f"r_collapse={row['r_collapse']:>5}")
        return

    fig, ax = plt.subplots(1, 1, figsize=(8, 5))

    # Filter for n=200, D=15, freq=0.3
    filtered = [r for r in data
                if r['n'] == '200' and r['D'] == '10' and r['freq'] == '0.3']

    if not filtered:
        filtered = [r for r in data if int(r['k']) > 0][:20]

    ks = [int(r['k']) for r in filtered if int(r['k']) > 1]
    r_concats = [int(r['r_concat']) for r in filtered if int(r['k']) > 1]
    r_collapses = [int(r['r_collapse']) for r in filtered if int(r['k']) > 1]
    totals = [int(r['total_space']) for r in filtered if int(r['k']) > 1]

    ax.plot(ks, r_concats, 'ro-', label='$r_{\\mathrm{concat}}$ (standard)', linewidth=2)
    ax.plot(ks, r_collapses, 'bs-', label='$r_{\\mathrm{collapse}}$ (ours)', linewidth=2)
    ax.plot(ks, totals, 'g^--', label='$r_{\\mathrm{collapse}} + V$ (total)', linewidth=2)

    ax.set_xlabel('Number of strings $k$', fontsize=12)
    ax.set_ylabel('Number of runs / total space', fontsize=12)
    ax.set_title('k-Independence of Collapse-BWT Runs', fontsize=14)
    ax.legend(fontsize=11)
    ax.grid(True, alpha=0.3)

    fig.tight_layout()
    fig.savefig(os.path.join(RESULTS_DIR, 'fig_k_independence.png'), dpi=150)
    print("  Saved fig_k_independence.png")
    plt.close()


def plot_mutation_density():
    """Plot r_collapse vs D."""
    data = load_csv('e2_mutation_density.csv')
    if not data or not HAS_MATPLOTLIB:
        return

    fig, ax = plt.subplots(1, 1, figsize=(8, 5))

    for k in [4, 16, 32]:
        filtered = [r for r in data if int(r['k']) == k]
        Ds = [int(r['D']) for r in filtered]
        r_concats = [int(r['r_concat']) for r in filtered]
        r_collapses = [int(r['r_collapse']) for r in filtered]

        ax.plot(Ds, r_concats, 'o--', label=f'$r_{{concat}}$ (k={k})', alpha=0.5)
        ax.plot(Ds, r_collapses, 's-', label=f'$r_{{collapse}}$ (k={k})', linewidth=2)

    ax.set_xlabel('Number of variant sites $D$', fontsize=12)
    ax.set_ylabel('Number of BWT runs', fontsize=12)
    ax.set_title('BWT Runs vs Mutation Density', fontsize=14)
    ax.legend(fontsize=9)
    ax.grid(True, alpha=0.3)

    fig.tight_layout()
    fig.savefig(os.path.join(RESULTS_DIR, 'fig_mutation_density.png'), dpi=150)
    print("  Saved fig_mutation_density.png")
    plt.close()


def plot_variant_frequency():
    """Plot V vs variant frequency."""
    data = load_csv('e3_variant_frequency.csv')
    if not data or not HAS_MATPLOTLIB:
        return

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

    for k in [8, 32]:
        filtered = [r for r in data if int(r['k']) == k]
        freqs = [float(r['freq']) for r in filtered]
        Vs = [int(r['V']) for r in filtered]
        V_theorys = [int(r['V_theory']) for r in filtered]
        savings = [float(r['savings_pct']) for r in filtered]

        ax1.plot(freqs, Vs, 'o-', label=f'V actual (k={k})', linewidth=2)
        ax1.plot(freqs, V_theorys, 's--', label=f'V theory (k={k})', alpha=0.5)

        ax2.plot(freqs, savings, 'o-', label=f'k={k}', linewidth=2)

    ax1.set_xlabel('Variant frequency $f$', fontsize=12)
    ax1.set_ylabel('Variant store size $V$', fontsize=12)
    ax1.set_title('Variant Store vs Frequency', fontsize=14)
    ax1.legend(fontsize=10)
    ax1.grid(True, alpha=0.3)

    ax2.set_xlabel('Variant frequency $f$', fontsize=12)
    ax2.set_ylabel('Space savings (%)', fontsize=12)
    ax2.set_title('Space Savings vs Frequency', fontsize=14)
    ax2.legend(fontsize=10)
    ax2.axhline(y=0, color='k', linestyle='-', alpha=0.3)
    ax2.grid(True, alpha=0.3)

    fig.tight_layout()
    fig.savefig(os.path.join(RESULTS_DIR, 'fig_variant_frequency.png'), dpi=150)
    print("  Saved fig_variant_frequency.png")
    plt.close()


def plot_space_breakdown():
    """Plot space breakdown by component."""
    data = load_csv('e6_space_breakdown.csv')
    if not data or not HAS_MATPLOTLIB:
        return

    fig, ax = plt.subplots(1, 1, figsize=(8, 5))

    ks = [int(r['k']) for r in data]
    rlbwt_orig = [int(r['rlbwt_orig_words']) for r in data]
    rlbwt_coll = [int(r['rlbwt_collapse_words']) for r in data]
    variants = [int(r['variant_words']) for r in data]
    sa_samples = [int(r['sa_sample_words']) for r in data]

    x = range(len(ks))
    width = 0.35

    # Original space
    ax.bar([i - width/2 for i in x], rlbwt_orig, width, label='RLBWT (original)',
           color='#ff6b6b', alpha=0.8)

    # v3 space (stacked)
    ax.bar([i + width/2 for i in x], rlbwt_coll, width, label='RLBWT (collapsed)',
           color='#4ecdc4', alpha=0.8)
    ax.bar([i + width/2 for i in x], variants, width, bottom=rlbwt_coll,
           label='Variants', color='#45b7d1', alpha=0.8)

    ax.set_xlabel('Number of strings $k$', fontsize=12)
    ax.set_ylabel('Space (words)', fontsize=12)
    ax.set_title('Space Breakdown: Original vs Collapse-BWT', fontsize=14)
    ax.set_xticks(x)
    ax.set_xticklabels(ks)
    ax.legend(fontsize=10)
    ax.grid(True, alpha=0.3, axis='y')

    fig.tight_layout()
    fig.savefig(os.path.join(RESULTS_DIR, 'fig_space_breakdown.png'), dpi=150)
    print("  Saved fig_space_breakdown.png")
    plt.close()


def main():
    print("Generating plots from experiment results...")
    print(f"Results directory: {RESULTS_DIR}")

    plot_k_independence()
    plot_mutation_density()
    plot_variant_frequency()
    plot_space_breakdown()

    if HAS_MATPLOTLIB:
        print("\nAll plots saved to results/ directory.")
    else:
        print("\nInstall matplotlib for graphical plots: pip install matplotlib")


if __name__ == "__main__":
    main()
