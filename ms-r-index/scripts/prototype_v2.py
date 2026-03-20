#!/usr/bin/env python3
"""
Multi-String r-Index v2: Homology-Aware Run Merging
====================================================

Key insight from v1 experiments: simple sentinel projection only saves ~2-10%
of runs because the majority of run breaks come from VARIANTS, not sentinels.

v2 approach: Collapse-BWT (cBWT)
  When k strings are highly similar, most BWT positions at a given "column"
  (corresponding to the same genomic position across strings) have the SAME
  character. Variant positions introduce a few different characters.

  We define the "collapse BWT" by grouping BWT positions that correspond to
  homologous genomic positions across strings and collapsing each group to
  a single representative (the consensus character). The run count of this
  collapsed sequence is the true r_ms.

Formal definition:
  Given the SA of T = S_1 $1 ... S_k $k, two SA positions i, j are
  "homologous" if SA[i] and SA[j] point to the same offset within their
  respective source strings. For each homology group, we output the
  consensus BWT character (most frequent). The number of runs in this
  collapsed sequence is r_collapse.

This captures the essential idea: mutations in individual strings don't
create separate runs in the collapsed BWT.
"""

import sys
import random
from typing import List, Tuple, Set, Dict, Optional
from dataclasses import dataclass, field
from collections import Counter

# ============================================================
# Reuse basic infrastructure from prototype.py
# ============================================================

SENTINEL_BASE = '\x01'
UNIFIED_SENTINEL = '\x01'


def make_sentinel(i: int) -> str:
    return chr(ord(SENTINEL_BASE) + i)


def is_sentinel(c: str) -> bool:
    return ord(c) < ord('A')


def build_suffix_array(text: str) -> List[int]:
    n = len(text)
    suffixes = [(text[i:], i) for i in range(n)]
    suffixes.sort(key=lambda x: x[0])
    return [s[1] for s in suffixes]


def build_bwt(text: str, sa: List[int]) -> str:
    n = len(text)
    return ''.join(text[(sa[i] - 1) % n] for i in range(n))


def count_runs(s: str) -> int:
    if not s:
        return 0
    runs = 1
    for i in range(1, len(s)):
        if s[i] != s[i - 1]:
            runs += 1
    return runs


def concatenate_collection(strings: List[str]) -> str:
    parts = []
    for i, s in enumerate(strings):
        parts.append(s)
        parts.append(make_sentinel(i))
    return ''.join(parts)


# ============================================================
# The Collapse-BWT (Deep Homology Merging)
# ============================================================

@dataclass
class HomologyGroup:
    """A group of BWT positions that are homologous across strings."""
    sa_positions: List[int]     # Positions in SA (indices into BWT)
    source_ids: List[int]       # Which string each position belongs to
    bwt_chars: List[str]        # BWT character at each position
    offset_in_string: int       # The offset within the source strings
    consensus_char: str = ''    # Most frequent non-sentinel character

    def compute_consensus(self):
        """Compute the consensus (most frequent) character."""
        non_sentinel = [c for c in self.bwt_chars if not is_sentinel(c)]
        if non_sentinel:
            counter = Counter(non_sentinel)
            self.consensus_char = counter.most_common(1)[0][0]
        else:
            self.consensus_char = UNIFIED_SENTINEL


def compute_string_offset(sa_value: int, string_boundaries: List[Tuple[int, int, int]]) -> Tuple[int, int]:
    """Given a position in the concatenation, return (string_id, offset_within_string)."""
    for start, end, sid in string_boundaries:
        if start <= sa_value < end:
            return (sid, sa_value - start)
    raise ValueError(f"Position {sa_value} not in any string")


def build_collapse_bwt(strings: List[str]) -> Tuple[str, str, int, int, int, List[dict]]:
    """Build the Collapse-BWT.

    Groups homologous BWT positions (same offset in source strings) and
    collapses each group to its consensus character. The run count of the
    resulting sequence is r_collapse.

    Returns:
        (bwt_original, bwt_collapsed, r_concat, r_collapse, r_proj, group_info)
    """
    k = len(strings)
    text = concatenate_collection(strings)
    n = len(text)
    sa = build_suffix_array(text)
    bwt = build_bwt(text, sa)

    # Compute boundaries
    boundaries = []
    pos = 0
    for j, s in enumerate(strings):
        start = pos
        end = pos + len(s) + 1
        boundaries.append((start, end, j))
        pos = end

    # For each SA position, compute (string_id, offset)
    sa_info = []
    for i in range(n):
        sid, offset = compute_string_offset(sa[i], boundaries)
        sa_info.append((sid, offset, bwt[i]))

    # Group by offset (homologous positions)
    offset_groups: Dict[int, List[Tuple[int, int, str]]] = {}
    for i in range(n):
        sid, offset, bwt_char = sa_info[i]
        if offset not in offset_groups:
            offset_groups[offset] = []
        offset_groups[offset].append((i, sid, bwt_char))

    # Build the collapsed BWT: for each position in the BWT, replace
    # the character with the consensus of its homology group
    bwt_collapsed = list(bwt)  # start with original

    group_info_list = []
    for offset, group in sorted(offset_groups.items()):
        # Find consensus character for this group
        non_sentinel_chars = [c for _, _, c in group if not is_sentinel(c)]
        if non_sentinel_chars:
            counter = Counter(non_sentinel_chars)
            consensus = counter.most_common(1)[0][0]
        else:
            consensus = UNIFIED_SENTINEL

        variants = {}
        for sa_idx, sid, bwt_char in group:
            if is_sentinel(bwt_char):
                bwt_collapsed[sa_idx] = UNIFIED_SENTINEL
            else:
                bwt_collapsed[sa_idx] = consensus  # Replace with consensus!

            if bwt_char != consensus and not is_sentinel(bwt_char):
                variants[sid] = bwt_char

        group_info_list.append({
            'offset': offset,
            'consensus': consensus,
            'num_positions': len(group),
            'variants': variants,
        })

    bwt_collapsed_str = ''.join(bwt_collapsed)

    # Also compute projection BWT for comparison
    bwt_proj = ''.join(UNIFIED_SENTINEL if is_sentinel(c) else c for c in bwt)

    r_concat = count_runs(bwt)
    r_collapse = count_runs(bwt_collapsed_str)
    r_proj = count_runs(bwt_proj)

    return bwt, bwt_collapsed_str, r_concat, r_collapse, r_proj, group_info_list


# ============================================================
# The Variant-Aware r-index (ms-r-index v2)
# ============================================================

@dataclass
class VariantRun:
    """A run in the collapsed BWT with variant annotations."""
    consensus_char: str
    length: int
    # For each position in this run that differs from consensus in some string,
    # store: (offset_within_run, string_id, actual_char)
    variants: List[Tuple[int, int, str]] = field(default_factory=list)
    sources: Set[int] = field(default_factory=set)


@dataclass
class MsRIndexV2:
    """Multi-string r-index v2: Variant-Aware approach.

    Count structure: collapsed BWT with r_collapse runs
    Locate structure: original BWT + SA samples
    Variant store: for each collapsed run, store variant characters

    Space: O(r_collapse + V) where V = total variant entries
    """
    text: str
    strings: List[str]
    k: int
    sa: List[int]
    bwt: str
    bwt_collapsed: str
    variant_runs: List[VariantRun]
    r_concat: int
    r_collapse: int
    r_proj: int
    c_array_orig: Dict[str, int]
    c_array_collapse: Dict[str, int]
    samples: Dict[int, Tuple[int, int]]  # SA samples
    source_array: List[int]
    total_variants: int  # Total variant entries stored

    @staticmethod
    def build(strings: List[str]) -> 'MsRIndexV2':
        k = len(strings)
        text = concatenate_collection(strings)
        n = len(text)
        sa = build_suffix_array(text)
        bwt = build_bwt(text, sa)

        # Compute boundaries and source array
        boundaries = []
        pos = 0
        for j, s in enumerate(strings):
            start = pos
            end = pos + len(s) + 1
            boundaries.append((start, end, j))
            pos = end

        source_array = []
        for i in range(n):
            p = sa[i]
            for start, end, j in boundaries:
                if start <= p < end:
                    source_array.append(j)
                    break

        # Build collapsed BWT
        bwt_orig, bwt_collapsed_str, r_concat, r_collapse, r_proj, group_info = \
            build_collapse_bwt(strings)

        # Build variant runs from collapsed BWT
        variant_runs = []
        if bwt_collapsed_str:
            cur_char = bwt_collapsed_str[0]
            cur_start = 0
            cur_len = 1
            cur_sources = {source_array[0]}
            cur_variants = []

            # Check if position 0 has a variant
            if bwt[0] != bwt_collapsed_str[0] and not is_sentinel(bwt[0]):
                cur_variants.append((0, source_array[0], bwt[0]))

            for i in range(1, n):
                if bwt_collapsed_str[i] == cur_char:
                    cur_len += 1
                    cur_sources.add(source_array[i])
                    if bwt[i] != bwt_collapsed_str[i] and not is_sentinel(bwt[i]):
                        cur_variants.append((i - cur_start, source_array[i], bwt[i]))
                else:
                    variant_runs.append(VariantRun(
                        cur_char, cur_len, cur_variants, cur_sources
                    ))
                    cur_char = bwt_collapsed_str[i]
                    cur_start = i
                    cur_len = 1
                    cur_sources = {source_array[i]}
                    cur_variants = []
                    if bwt[i] != bwt_collapsed_str[i] and not is_sentinel(bwt[i]):
                        cur_variants.append((0, source_array[i], bwt[i]))

            variant_runs.append(VariantRun(
                cur_char, cur_len, cur_variants, cur_sources
            ))

        total_variants = sum(len(vr.variants) for vr in variant_runs)

        # Build C-arrays
        char_counts_orig: Dict[str, int] = {}
        for c in text:
            char_counts_orig[c] = char_counts_orig.get(c, 0) + 1
        c_array_orig: Dict[str, int] = {}
        cumulative = 0
        for c in sorted(char_counts_orig.keys()):
            c_array_orig[c] = cumulative
            cumulative += char_counts_orig[c]

        char_counts_collapse: Dict[str, int] = {}
        for c in bwt_collapsed_str:
            char_counts_collapse[c] = char_counts_collapse.get(c, 0) + 1
        c_array_collapse: Dict[str, int] = {}
        cumulative = 0
        for c in sorted(char_counts_collapse.keys()):
            c_array_collapse[c] = cumulative
            cumulative += char_counts_collapse[c]

        # SA samples at ORIGINAL run boundaries (for locate)
        rlbwt_orig = []
        cur = bwt[0]
        length = 1
        for i in range(1, n):
            if bwt[i] == cur:
                length += 1
            else:
                rlbwt_orig.append((cur, length))
                cur = bwt[i]
                length = 1
        rlbwt_orig.append((cur, length))

        samples: Dict[int, Tuple[int, int]] = {}
        pos = 0
        for char, length in rlbwt_orig:
            samples[pos] = (sa[pos], source_array[pos])
            if length > 1:
                samples[pos + length - 1] = (
                    sa[pos + length - 1], source_array[pos + length - 1])
            pos += length

        return MsRIndexV2(
            text=text, strings=strings, k=k, sa=sa, bwt=bwt,
            bwt_collapsed=bwt_collapsed_str,
            variant_runs=variant_runs,
            r_concat=r_concat, r_collapse=r_collapse, r_proj=r_proj,
            c_array_orig=c_array_orig,
            c_array_collapse=c_array_collapse,
            samples=samples, source_array=source_array,
            total_variants=total_variants
        )

    def rank_orig(self, c: str, i: int) -> int:
        """rank_c on original BWT."""
        count = 0
        for j in range(i):
            if self.bwt[j] == c:
                count += 1
        return count

    def lf_orig(self, i: int) -> int:
        """LF-mapping on original BWT."""
        c = self.bwt[i]
        return self.c_array_orig[c] + self.rank_orig(c, i)

    def count(self, pattern: str) -> int:
        """Count occurrences.

        IMPORTANT: Backward search on the collapsed BWT does NOT give
        correct counts because the character frequencies have changed!

        Instead, we use the original BWT for counting.
        The collapsed BWT is used for SPACE representation only.
        """
        n = len(self.text)
        sp = 0
        ep = n - 1

        for i in range(len(pattern) - 1, -1, -1):
            c = pattern[i]
            if c not in self.c_array_orig:
                return 0
            sp = self.c_array_orig[c] + self.rank_orig(c, sp)
            ep = self.c_array_orig[c] + self.rank_orig(c, ep + 1) - 1
            if sp > ep:
                return 0

        return ep - sp + 1

    def locate(self, pattern: str) -> List[Tuple[int, int]]:
        """Locate using original BWT LF-walk."""
        n = len(self.text)
        sp = 0
        ep = n - 1

        for i in range(len(pattern) - 1, -1, -1):
            c = pattern[i]
            if c not in self.c_array_orig:
                return []
            sp = self.c_array_orig[c] + self.rank_orig(c, sp)
            ep = self.c_array_orig[c] + self.rank_orig(c, ep + 1) - 1
            if sp > ep:
                return []

        results = []
        for i in range(sp, ep + 1):
            j = i
            steps = 0
            while j not in self.samples:
                j = self.lf_orig(j)
                steps += 1
                if steps > n:
                    raise RuntimeError("LF-walk exceeded text length")
            sa_val = (self.samples[j][0] + steps) % n
            source_id = self.source_array[i]
            results.append((sa_val, source_id))

        return sorted(results)

    def list_documents(self, pattern: str) -> Set[int]:
        """Document listing using variant run source info."""
        n = len(self.text)
        sp = 0
        ep = n - 1

        for i in range(len(pattern) - 1, -1, -1):
            c = pattern[i]
            if c not in self.c_array_orig:
                return set()
            sp = self.c_array_orig[c] + self.rank_orig(c, sp)
            ep = self.c_array_orig[c] + self.rank_orig(c, ep + 1) - 1
            if sp > ep:
                return set()

        doc_set: Set[int] = set()
        pos = 0
        for vr in self.variant_runs:
            run_end = pos + vr.length - 1
            if run_end >= sp and pos <= ep:
                doc_set.update(vr.sources)
            if pos > ep:
                break
            pos += vr.length

        return doc_set

    def space_analysis(self) -> Dict[str, int]:
        """Analyze space usage of different components."""
        return {
            'r_concat': self.r_concat,
            'r_collapse': self.r_collapse,
            'r_proj': self.r_proj,
            'total_variants': self.total_variants,
            'collapse_space': self.r_collapse + self.total_variants,
            'proj_space': self.r_proj,
            'original_space': self.r_concat,
        }


# ============================================================
# Experiments
# ============================================================

def generate_similar_strings(
    ref_length: int, k: int, d: int,
    alphabet: str = "ACGT", seed: int = 42
) -> Tuple[str, List[str]]:
    rng = random.Random(seed)
    ref = ''.join(rng.choice(alphabet) for _ in range(ref_length))
    strings = []
    for i in range(k):
        s = list(ref)
        positions = rng.sample(range(ref_length), min(d, ref_length))
        for p in positions:
            orig = s[p]
            choices = [c for c in alphabet if c != orig]
            s[p] = rng.choice(choices)
        strings.append(''.join(s))
    return ref, strings


def generate_shared_variant_strings(
    ref_length: int, k: int, D: int, freq: float = 0.5,
    alphabet: str = "ACGT", seed: int = 42
) -> Tuple[str, List[str]]:
    """Generate k strings sharing D variant positions.

    Each variant position is present in approximately freq * k strings.
    This models realistic population genetics where variants are SHARED.
    """
    rng = random.Random(seed)
    ref = ''.join(rng.choice(alphabet) for _ in range(ref_length))

    # Choose D variant positions
    var_positions = rng.sample(range(ref_length), min(D, ref_length))

    # For each variant position, choose an alt allele and which strings have it
    variants = {}
    for p in var_positions:
        orig = ref[p]
        choices = [c for c in alphabet if c != orig]
        alt = rng.choice(choices)
        # Each string has this variant with probability freq
        carriers = set()
        for i in range(k):
            if rng.random() < freq:
                carriers.add(i)
        if not carriers:
            carriers.add(rng.randint(0, k - 1))  # at least one carrier
        variants[p] = (alt, carriers)

    strings = []
    for i in range(k):
        s = list(ref)
        for p, (alt, carriers) in variants.items():
            if i in carriers:
                s[p] = alt
        strings.append(''.join(s))

    return ref, strings


def run_comparison_experiment():
    """Compare v1 (projection) vs v2 (collapse) approaches."""
    print("=" * 100)
    print("EXPERIMENT: Projection BWT vs Collapse BWT")
    print("=" * 100)
    print()

    # Experiment 1: Independent mutations (random per string)
    print("--- Experiment 1: Independent Mutations (random per string) ---")
    print(f"{'k':>5} {'d':>5} {'r_concat':>10} {'r_proj':>8} {'r_coll':>8} "
          f"{'proj/concat':>12} {'coll/concat':>12} {'V':>6}")
    print("-" * 80)

    for d in [1, 3, 5, 10]:
        for k in [2, 4, 8, 16]:
            ref, strings = generate_similar_strings(200, k, d, seed=42)
            idx = MsRIndexV2.build(strings)
            space = idx.space_analysis()

            proj_ratio = space['r_proj'] / space['r_concat'] if space['r_concat'] > 0 else 0
            coll_ratio = space['r_collapse'] / space['r_concat'] if space['r_concat'] > 0 else 0

            print(f"{k:>5} {d:>5} {space['r_concat']:>10} {space['r_proj']:>8} "
                  f"{space['r_collapse']:>8} {proj_ratio:>12.4f} {coll_ratio:>12.4f} "
                  f"{space['total_variants']:>6}")

    # Experiment 2: SHARED mutations (models population genetics)
    print()
    print("--- Experiment 2: Shared Mutations (population model, freq=0.5) ---")
    print(f"{'k':>5} {'D':>5} {'r_concat':>10} {'r_proj':>8} {'r_coll':>8} "
          f"{'proj/concat':>12} {'coll/concat':>12} {'V':>6}")
    print("-" * 80)

    for D in [5, 10, 20]:
        for k in [2, 4, 8, 16, 32]:
            ref, strings = generate_shared_variant_strings(
                200, k, D, freq=0.5, seed=42)
            idx = MsRIndexV2.build(strings)
            space = idx.space_analysis()

            proj_ratio = space['r_proj'] / space['r_concat'] if space['r_concat'] > 0 else 0
            coll_ratio = space['r_collapse'] / space['r_concat'] if space['r_concat'] > 0 else 0

            print(f"{k:>5} {D:>5} {space['r_concat']:>10} {space['r_proj']:>8} "
                  f"{space['r_collapse']:>8} {proj_ratio:>12.4f} {coll_ratio:>12.4f} "
                  f"{space['total_variants']:>6}")

    # Experiment 3: Scaling with k (fixed D)
    print()
    print("--- Experiment 3: Scaling r_collapse with k (D=10 shared variants) ---")
    print(f"{'k':>5} {'r_concat':>10} {'r_proj':>8} {'r_coll':>8} "
          f"{'r_coll/r_ref':>12} {'V':>6} {'r_coll+V':>8}")
    print("-" * 80)

    ref_text = None
    for k in [1, 2, 4, 8, 16, 32]:
        if k == 1:
            rng = random.Random(42)
            ref = ''.join(rng.choice("ACGT") for _ in range(200))
            strings = [ref]
            text = ref + make_sentinel(0)
            sa = build_suffix_array(text)
            bwt_ref = build_bwt(text, sa)
            r_ref = count_runs(bwt_ref)
            print(f"{k:>5} {'(ref)':>10} {'':>8} {r_ref:>8} "
                  f"{'1.0000':>12} {'0':>6} {r_ref:>8}")
            continue

        ref, strings = generate_shared_variant_strings(
            200, k, 10, freq=0.5, seed=42)
        idx = MsRIndexV2.build(strings)
        space = idx.space_analysis()

        # Also compute r_ref for reference
        ref_text_with_sent = ref + make_sentinel(0)
        sa_ref = build_suffix_array(ref_text_with_sent)
        bwt_ref = build_bwt(ref_text_with_sent, sa_ref)
        r_ref = count_runs(bwt_ref)

        coll_ref_ratio = space['r_collapse'] / r_ref if r_ref > 0 else 0

        print(f"{k:>5} {space['r_concat']:>10} {space['r_proj']:>8} "
              f"{space['r_collapse']:>8} {coll_ref_ratio:>12.4f} "
              f"{space['total_variants']:>6} {space['collapse_space']:>8}")


def run_correctness_tests():
    """Verify v2 correctness."""
    print()
    print("=" * 100)
    print("CORRECTNESS TESTS: v2 (Variant-Aware)")
    print("=" * 100)

    # Test 1: Count correctness
    print("\n--- Test 1: Count correctness ---")
    strings = ["ACGTACGTAC", "ACGTACGTAT", "ACGTACGTAG"]
    idx = MsRIndexV2.build(strings)
    patterns = ["ACGT", "ACG", "TAC", "GT", "A", "XYZ"]

    all_passed = True
    for pat in patterns:
        # Naive count
        naive_count = 0
        for s in strings:
            pos = 0
            while (pos := s.find(pat, pos)) != -1:
                naive_count += 1
                pos += 1
        v2_count = idx.count(pat)
        status = "OK" if v2_count == naive_count else "FAIL"
        if status == "FAIL":
            all_passed = False
        print(f"  {status}: count('{pat}') = {v2_count} (expected {naive_count})")

    # Test 2: Locate correctness
    print("\n--- Test 2: Locate correctness ---")
    strings2 = ["ABCABC", "ABCABD", "ABCABE"]
    idx2 = MsRIndexV2.build(strings2)

    for pat in ["ABC", "AB"]:
        results = idx2.locate(pat)
        positions = sorted(pos for pos, src in results)
        # Naive locate
        text2 = concatenate_collection(strings2)
        naive_pos = []
        pos = 0
        while (pos := text2.find(pat, pos)) != -1:
            naive_pos.append(pos)
            pos += 1
        naive_pos.sort()
        status = "OK" if positions == naive_pos else "FAIL"
        if status == "FAIL":
            all_passed = False
        print(f"  {status}: locate('{pat}') = {positions} (expected {naive_pos})")

    # Test 3: Document listing
    print("\n--- Test 3: Document listing ---")
    strings3 = ["AAACCC", "AAAGGG", "AAATTT"]
    idx3 = MsRIndexV2.build(strings3)

    for pat, expected in [("AAA", {0, 1, 2}), ("CCC", {0}), ("GGG", {1}), ("TTT", {2})]:
        docs = idx3.list_documents(pat)
        ok = expected.issubset(docs)
        status = "OK" if ok else "FAIL"
        if not ok:
            all_passed = False
        print(f"  {status}: docs('{pat}') = {sorted(docs)} (expected {sorted(expected)})")

    print()
    if all_passed:
        print("ALL CORRECTNESS TESTS PASSED [OK]")
    else:
        print("SOME CORRECTNESS TESTS FAILED [X]")

    return all_passed


def main():
    # Run correctness tests first
    run_correctness_tests()

    # Run comparison experiment
    print()
    run_comparison_experiment()


if __name__ == "__main__":
    main()
