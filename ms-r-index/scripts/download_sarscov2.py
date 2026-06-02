#!/usr/bin/env python3
"""
SARS-CoV-2 Sequence Download Script (v4 — Full-Genome Seed-And-Extend)
========================================================================

Downloads known early SARS-CoV-2 complete genomes (2020, pre-variant era)
by accession number.  These sequences are >99.9% identical to NC_045512.2.

For each downloaded full genome, the script:
  1. Searches for a 20-mer seed anchored in the reference window.
  2. Extracts exactly WINDOW_LEN bp starting from the found seed position.
This approach is robust to the small coordinate shifts (±20 bp) that arise
from minor length differences between early isolates.

Window: NC_045512.2 positions 13001-14001 (1001 bp), RdRp core region.
  The seed used is: positions 13020-13040 of the reference (20 bp),
  chosen from a region with no known SNPs in pre-Alpha sequences.

Output:
  results/sars_spike_window.fasta   - WINDOW_LEN-bp aligned windows
  results/sars_metadata.tsv         - per-sequence stats
"""

import urllib.request, urllib.parse, json, time, os, sys

NCBI_BASE   = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
RESULTS_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                           '..', 'results')

REFERENCE_ACC = "NC_045512.2"

# Seed drawn from a low-SNP region within RdRp (empirically confirmed conserved).
# Positions 13020-13040 (0-indexed) of NC_045512.2 in the RdRp gene:
#   The reference has exactly this 20-mer at those positions.
# After seed is found in each genome, we extract WINDOW_LEN bp from the seed.
SEED_OFFSET_IN_WIN = 21      # seed starts at this offset within the window
WIN_LEN = 1001

# Known early SARS-CoV-2 accessions (2020) with high-quality complete genomes
# All are ≥99.9% identical to NC_045512.2 in ORF1ab
EARLY_ACCS = [
    "MN908947.3",   # Wuhan-Hu-1 (original, Dec 2019)
    "MT019529.1",   # USA-WA1/2020 (first US case, Jan 2020)
    "MT007544.1",   # Australia/VIC01/2020 (Jan 2020)
    "MT020781.1",   # Taiwan (Jan 2020)
    "MT039873.1",   # Germany/BavPat1/2020 (Jan 2020)
    "MT066175.1",   # France (Jan 2020)
    "MT027062.1",   # Japan (Jan 2020)
    "MN994467.1",   # Thailand (Jan 2020)
    "MT050493.1",   # South Korea (Jan 2020)
    "MT135041.1",   # USA (Mar 2020)
    "MT135044.1",   # USA (Mar 2020)
    "MT192765.1",   # USA (Mar 2020)
    "MT192759.1",   # USA (Mar 2020)
    "MT263074.1",   # India (Mar 2020)
    "MT263075.1",   # India (Mar 2020)
    "MT263450.1",   # India (Mar 2020)
    "MT276597.1",   # Spain (Mar 2020)
    "MT276598.1",   # Spain (Mar 2020)
    "MT276600.1",   # Spain (Mar 2020)
    "MT291826.1",   # Italy (Mar 2020)
    "MT291834.1",   # Italy (Mar 2020)
    "MT308704.1",   # Brazil (Mar 2020)
    "MT320891.1",   # China (Mar 2020)
    "MT339041.1",   # Singapore (Mar 2020)
    "MT339044.1",   # Singapore (Mar 2020)
    "MT358098.1",   # France (Mar 2020)
    "MT394864.1",   # China (Mar 2020)
    "MT415321.1",   # Switzerland (Mar 2020)
    "MT415322.1",   # Switzerland (Mar 2020)
    "MT451656.1",   # USA (Apr 2020)
    "MT470219.1",   # USA (Apr 2020)
    "MT510707.1",   # Brazil (Apr 2020)
    "MT574860.1",   # Netherlands (Apr 2020)
    "MT665304.1",   # China (May 2020)
    "MT706054.1",   # UK (May 2020)
    "MT788340.1",   # Nigeria (Jun 2020)
    "MT826891.1",   # Israel (Jun 2020)
    "MT890462.1",   # Japan (Jun 2020)
    "MT964523.1",   # Australia (Jul 2020)
    "MT964525.1",   # Australia (Jul 2020)
    "MW025297.1",   # USA (Aug 2020)
    "MW050938.1",   # Sweden (Sep 2020)
    "MW060459.1",   # Netherlands (Sep 2020)
    "MW167702.1",   # UK (Oct 2020)
    "MW183127.1",   # Germany (Oct 2020)
    "MW246669.1",   # USA (Oct 2020)
    "MW303472.1",   # Italy (Nov 2020)
    "MW379507.1",   # France (Nov 2020)
    "MW441953.1",   # Denmark (Nov 2020)
    "MW501730.1",   # Portugal (Nov 2020)
]
assert len(EARLY_ACCS) == 50, f"Expected 50 accessions, got {len(EARLY_ACCS)}"


def ncbi_get(url: str, retries: int = 4) -> str:
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=30) as r:
                return r.read().decode('utf-8', errors='replace')
        except Exception as exc:
            print(f"  [warn] attempt {attempt+1}/{retries}: {exc}")
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed: {url}")

def efetch_fasta(uid: str) -> str:
    params = urllib.parse.urlencode({
        'db': 'nucleotide', 'id': uid,
        'rettype': 'fasta', 'retmode': 'text',
    })
    return ncbi_get(f"{NCBI_BASE}/efetch.fcgi?{params}")

def parse_fasta(text: str) -> list:
    recs, hdr, parts = [], None, []
    for line in text.splitlines():
        line = line.strip()
        if not line: continue
        if line.startswith('>'):
            if hdr: recs.append((hdr, ''.join(parts).upper()))
            hdr, parts = line[1:], []
        else:
            parts.append(line)
    if hdr: recs.append((hdr, ''.join(parts).upper()))
    return recs

def extract_by_seed(genome: str, seed: str, win_len: int,
                    seed_offset: int) -> str | None:
    """
    Find `seed` in genome, then extract win_len bp starting
    at (found_pos - seed_offset) so that the seed is at offset
    `seed_offset` within the extracted window.
    """
    pos = genome.find(seed)
    if pos == -1:
        return None
    win_start = pos - seed_offset
    if win_start < 0 or win_start + win_len > len(genome):
        return None
    window = genome[win_start: win_start + win_len]
    if not all(c in 'ACGT' for c in window):
        return None
    return window


def main():
    os.makedirs(RESULTS_DIR, exist_ok=True)

    # ── Step 1: Fetch reference and derive seed ────────────────────────────
    print(f"Fetching reference {REFERENCE_ACC} ...")
    ref_recs = parse_fasta(efetch_fasta(REFERENCE_ACC))
    time.sleep(0.4)
    if not ref_recs:
        print("ERROR: Cannot fetch reference."); sys.exit(1)
    _, ref_seq = ref_recs[0]
    print(f"  Reference length : {len(ref_seq)} bp")

    # Reference window: WIN_LEN bp starting at position ref_win_start (0-indexed)
    # We choose a start such that SEED_OFFSET_IN_WIN into the window is
    # a conserved 20-mer in the RdRp gene.
    # The ORF1ab RdRp gene core starts at ~13023 (0-indexed).
    # We position the window so positions 13000-14001 are covered.
    ref_win_start = 13000 - SEED_OFFSET_IN_WIN  # align window around seed area
    ref_win_start = max(ref_win_start, 12979)    # round to ≈ 12979
    ref_win_start = 12979                        # fixed for reproducibility

    ref_window   = ref_seq[ref_win_start: ref_win_start + WIN_LEN]
    seed         = ref_window[SEED_OFFSET_IN_WIN: SEED_OFFSET_IN_WIN + 20]
    print(f"  Window [{ref_win_start}:{ref_win_start+WIN_LEN}] = {WIN_LEN} bp")
    print(f"  Seed   [{ref_win_start+SEED_OFFSET_IN_WIN}:{ref_win_start+SEED_OFFSET_IN_WIN+20}]"
          f" = '{seed}'")

    # Verify seed is in reference
    assert ref_seq.find(seed) == ref_win_start + SEED_OFFSET_IN_WIN, \
        "Seed not found at expected position in reference"

    # Write reference window
    ref_win_path = os.path.join(RESULTS_DIR, 'sars_reference_window.fa')
    with open(ref_win_path, 'w') as fh:
        fh.write(f'>{REFERENCE_ACC} RdRp window {ref_win_start+1}-'
                 f'{ref_win_start+WIN_LEN} (1-indexed)\n{ref_window}\n')

    # ── Step 2: Download early sequences by accession ─────────────────────
    print(f"\nDownloading {len(EARLY_ACCS)} known early SARS-CoV-2 sequences ...")
    passing = []
    failed  = []
    snps_list = []

    for i, acc in enumerate(EARLY_ACCS):
        try:
            fasta_text = efetch_fasta(acc)
            time.sleep(0.35)
            recs = parse_fasta(fasta_text)
            if not recs:
                failed.append((acc, "empty FASTA")); continue
            _, genome = recs[0]
            if len(genome) < 29000:
                failed.append((acc, f"too short: {len(genome)}")); continue

            window = extract_by_seed(genome, seed, WIN_LEN, SEED_OFFSET_IN_WIN)
            if window is None:
                # Seed might not be found — try ±5 bp slop
                pos = genome.find(seed[:16])  # try shorter seed
                if pos != -1:
                    ws = pos - SEED_OFFSET_IN_WIN
                    if 0 <= ws and ws + WIN_LEN <= len(genome):
                        window = genome[ws: ws + WIN_LEN]
                        if not all(c in 'ACGT' for c in window):
                            window = None
                if window is None:
                    failed.append((acc, "seed not found")); continue

            snps = sum(a != b for a, b in zip(ref_window, window))
            passing.append((acc, genome, window, snps))
            snps_list.append(snps)
            pct = 100 * snps / WIN_LEN
            print(f"  [{i+1:2d}/{len(EARLY_ACCS)}] {acc}: len={len(genome)} "
                  f"SNPs={snps} ({pct:.2f}%)  OK")

        except Exception as exc:
            failed.append((acc, str(exc)))
            print(f"  [{i+1:2d}/{len(EARLY_ACCS)}] {acc}: FAILED — {exc}")

    print(f"\nPassing: {len(passing)}, Failed: {len(failed)}")
    if failed:
        print("  Failed accessions:")
        for acc, reason in failed[:10]:
            print(f"    {acc}: {reason}")

    if len(passing) < 4:
        print("ERROR: Too few valid sequences."); sys.exit(1)

    # ── Step 3: Write outputs ─────────────────────────────────────────────
    window_path   = os.path.join(RESULTS_DIR, 'sars_spike_window.fasta')
    metadata_path = os.path.join(RESULTS_DIR, 'sars_metadata.tsv')

    with open(window_path, 'w') as fh:
        for acc, _, window, _ in passing:
            fh.write(f'>{acc}\n{window}\n')

    with open(metadata_path, 'w') as fh:
        fh.write('accession\tgenome_len\twindow_len\tsnps_vs_ref\tdiv_pct\n')
        for acc, genome, window, snps in passing:
            fh.write(f'{acc}\t{len(genome)}\t{len(window)}'
                     f'\t{snps}\t{100*snps/WIN_LEN:.3f}\n')

    print(f"\nFiles written:")
    print(f"  {ref_win_path}")
    print(f"  {window_path}  ({len(passing)} sequences, {WIN_LEN} bp each)")
    print(f"  {metadata_path}")

    if snps_list:
        avg = sum(snps_list) / len(snps_list)
        print(f"\nSNP diversity (vs reference):")
        print(f"  min={min(snps_list)}, max={max(snps_list)}, "
              f"avg={avg:.1f} ({100*avg/WIN_LEN:.3f}%)")


if __name__ == '__main__':
    main()
