#!/usr/bin/env python3
"""
Multi-String r-Index v3: Complete Variant-Corrected Architecture
================================================================

Final architecture combining:
1. Collapsed RLBWT (r_collapse runs) as backbone for space efficiency
2. Variant correction store for exact rank computation
3. Original-BWT LF-walk for locate (via corrected rank)
4. Source bitvectors for document listing

Key formula (Variant-Corrected Rank):
  rank_c(BWT, i) = rank_c(collapsed, i) + correction_c(i)

  correction_c(i) = |{j < i : BWT[j]=c, collapsed[j]!=c}|
                   - |{j < i : collapsed[j]=c, BWT[j]!=c}|

Space: O(r_collapse + V) where V = number of variant entries
       For k strings with D shared variant sites at avg frequency f:
       V = D * min(f, 1-f) * k
       r_collapse ~ r_ref (k-independent!)

Count time: O(m * (log r_collapse + log V))
Locate time: O(m * (log r_collapse + log V) + occ * N/r_concat * (...))
"""

import sys
import random
from typing import List, Tuple, Set, Dict, Optional
from dataclasses import dataclass, field
from collections import Counter
from bisect import bisect_left, bisect_right


# ============================================================
# Basic infrastructure (same as v1)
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


def compute_rlbwt(bwt: str) -> List[Tuple[str, int]]:
    if not bwt:
        return []
    runs = []
    cur_char = bwt[0]
    cur_len = 1
    for i in range(1, len(bwt)):
        if bwt[i] == cur_char:
            cur_len += 1
        else:
            runs.append((cur_char, cur_len))
            cur_char = bwt[i]
            cur_len = 1
    runs.append((cur_char, cur_len))
    return runs


def concatenate_collection(strings: List[str]) -> str:
    parts = []
    for i, s in enumerate(strings):
        parts.append(s)
        parts.append(make_sentinel(i))
    return ''.join(parts)


# ============================================================
# Variant Correction Store
# ============================================================

@dataclass
class VariantEntry:
    """A single variant: at BWT position `pos`, the original char differs from collapsed."""
    pos: int           # Position in BWT
    orig_char: str     # Original BWT character
    collapsed_char: str  # Collapsed (consensus) character


class VariantCorrectionStore:
    """Stores variant entries sorted by position.

    Supports efficient correction queries:
      correction_c(i) = positives_c(i) - negatives_c(i)
    where:
      positives_c(i) = |{j < i : BWT[j]=c, collapsed[j]!=c}|
      negatives_c(i) = |{j < i : collapsed[j]=c, BWT[j]!=c}|

    Uses prefix sums per character for O(log V) query time.
    """

    def __init__(self, variants: List[VariantEntry]):
        self.variants = sorted(variants, key=lambda v: v.pos)
        self.positions = [v.pos for v in self.variants]
        self.size = len(self.variants)

        # Build prefix sums per character
        # positives_prefix[c][i] = count of variants in [0..i-1] where orig_char = c
        # negatives_prefix[c][i] = count of variants in [0..i-1] where collapsed_char = c
        chars = set()
        for v in self.variants:
            chars.add(v.orig_char)
            chars.add(v.collapsed_char)

        self.positives_prefix: Dict[str, List[int]] = {}
        self.negatives_prefix: Dict[str, List[int]] = {}

        for c in chars:
            pos_list = [0] * (self.size + 1)
            neg_list = [0] * (self.size + 1)
            for i, v in enumerate(self.variants):
                pos_list[i + 1] = pos_list[i] + (1 if v.orig_char == c else 0)
                neg_list[i + 1] = neg_list[i] + (1 if v.collapsed_char == c else 0)
            self.positives_prefix[c] = pos_list
            self.negatives_prefix[c] = neg_list

    def correction(self, c: str, i: int) -> int:
        """Compute correction_c(i) = positives_c(i) - negatives_c(i).

        This gives: rank_c(original, i) = rank_c(collapsed, i) + correction_c(i)

        Time: O(log V)
        """
        # Count variants with position < i
        idx = bisect_left(self.positions, i)

        positives = self.positives_prefix.get(c, [0] * (self.size + 1))[idx]
        negatives = self.negatives_prefix.get(c, [0] * (self.size + 1))[idx]

        return positives - negatives

    def corrected_char_at(self, pos: int, collapsed_char: str) -> str:
        """Get the original character at BWT position `pos`.

        If there's a variant at this position, return the original char.
        Otherwise, return the collapsed char.
        """
        idx = bisect_left(self.positions, pos)
        if idx < self.size and self.positions[idx] == pos:
            return self.variants[idx].orig_char
        return collapsed_char


# ============================================================
# Collapsed RLBWT with Variant Corrections
# ============================================================

@dataclass
class CollapsedRun:
    """A run in the collapsed BWT."""
    char: str         # Consensus character
    length: int       # Run length
    start_pos: int    # Start position in collapsed BWT
    sources: Set[int] = field(default_factory=set)  # Contributing strings


class CollapsedRLBWT:
    """Run-length encoded collapsed BWT with per-character prefix sums.

    Supports rank queries in O(log r_collapse) time.
    """

    def __init__(self, runs: List[CollapsedRun]):
        self.runs = runs
        self.r = len(runs)
        self.total_length = sum(r.length for r in runs) if runs else 0

        # Build prefix sums of run lengths for binary search
        self.run_starts = [r.start_pos for r in runs]

        # Build per-character prefix sums
        chars = set(r.char for r in runs)
        self.char_prefix: Dict[str, List[int]] = {}
        for c in chars:
            psums = [0] * (self.r + 1)
            for i, r in enumerate(runs):
                psums[i + 1] = psums[i] + (r.length if r.char == c else 0)
            self.char_prefix[c] = psums

    def rank(self, c: str, i: int) -> int:
        """rank_c(collapsed, i): count of c in collapsed[0..i-1]."""
        if i == 0 or c not in self.char_prefix:
            return 0

        # Find which run position i-1 is in
        run_idx = self.find_run(i - 1)

        # Complete runs [0..run_idx-1]
        count = self.char_prefix[c][run_idx]

        # Partial count in current run
        if self.runs[run_idx].char == c:
            offset = (i - 1) - self.runs[run_idx].start_pos
            count += offset + 1

        return count

    def find_run(self, i: int) -> int:
        """Find which run contains position i."""
        idx = bisect_right(self.run_starts, i) - 1
        return max(0, idx)

    def char_at(self, i: int) -> str:
        """Get the collapsed character at position i."""
        return self.runs[self.find_run(i)].char


# ============================================================
# Multi-String r-Index v3
# ============================================================

@dataclass
class MsRIndexV3Stats:
    r_concat: int
    r_collapse: int
    r_proj: int
    V: int  # variant count
    total_space: int  # r_collapse + V
    compression: float  # total_space / r_concat


class MsRIndexV3:
    """Multi-String r-Index v3: Variant-Corrected Collapsed RLBWT.

    Components:
      1. Collapsed RLBWT: r_collapse runs (consensus BWT)
      2. Variant correction store: V entries for exact rank
      3. C-array: character counts
      4. SA samples: at original run boundaries (for locate)
      5. Source bitvectors: in collapsed runs (for doc listing)
    """

    def __init__(self):
        self.collapsed_rlbwt: Optional[CollapsedRLBWT] = None
        self.variant_store: Optional[VariantCorrectionStore] = None
        self.c_array: Dict[str, int] = {}
        self.c_array_orig: Dict[str, int] = {}
        self.samples: Dict[int, Tuple[int, int]] = {}
        self.k = 0
        self.N = 0
        self.r_concat = 0
        self.r_collapse = 0
        self.r_proj = 0
        self._bwt = ""  # stored for debugging; in production, not needed
        self._collapsed_str = ""
        self._source_array: List[int] = []

    @staticmethod
    def build(strings: List[str]) -> 'MsRIndexV3':
        idx = MsRIndexV3()
        idx.k = len(strings)
        text = concatenate_collection(strings)
        idx.N = len(text)
        sa = build_suffix_array(text)
        bwt = build_bwt(text, sa)
        idx._bwt = bwt

        # Boundaries and source array
        boundaries = []
        pos = 0
        for j, s in enumerate(strings):
            start = pos
            end = pos + len(s) + 1
            boundaries.append((start, end, j))
            pos = end

        source_array = []
        for i in range(idx.N):
            p = sa[i]
            for start, end, j in boundaries:
                if start <= p < end:
                    source_array.append(j)
                    break
        idx._source_array = source_array

        # Compute (string_id, offset_within_string) for each SA entry
        sa_info = []
        for i in range(idx.N):
            p = sa[i]
            for start, end, j in boundaries:
                if start <= p < end:
                    sa_info.append((j, p - start))
                    break

        # Group BWT positions by offset (homologous positions)
        offset_groups: Dict[int, List[Tuple[int, int, str]]] = {}
        for i in range(idx.N):
            sid, offset = sa_info[i]
            if offset not in offset_groups:
                offset_groups[offset] = []
            offset_groups[offset].append((i, sid, bwt[i]))

        # Build collapsed BWT: replace each character with group consensus
        collapsed = list(bwt)
        variant_entries = []

        for offset, group in offset_groups.items():
            # Determine consensus (most frequent non-sentinel char)
            non_sentinel = [(i, c) for i, _, c in group if not is_sentinel(c)]
            sentinel_positions = [(i, sid) for i, sid, c in group if is_sentinel(c)]

            if non_sentinel:
                counter = Counter(c for _, c in non_sentinel)
                consensus = counter.most_common(1)[0][0]
            else:
                consensus = UNIFIED_SENTINEL

            # Replace all non-sentinel positions with consensus
            for bwt_pos, orig_char in non_sentinel:
                if orig_char != consensus:
                    variant_entries.append(VariantEntry(
                        pos=bwt_pos,
                        orig_char=orig_char,
                        collapsed_char=consensus
                    ))
                collapsed[bwt_pos] = consensus

            # Replace sentinel positions with unified sentinel
            for bwt_pos, _ in sentinel_positions:
                orig_char = bwt[bwt_pos]
                if orig_char != UNIFIED_SENTINEL:
                    variant_entries.append(VariantEntry(
                        pos=bwt_pos,
                        orig_char=orig_char,
                        collapsed_char=UNIFIED_SENTINEL
                    ))
                collapsed[bwt_pos] = UNIFIED_SENTINEL

        collapsed_str = ''.join(collapsed)
        idx._collapsed_str = collapsed_str

        # Build collapsed RLBWT
        rlbwt_collapsed = compute_rlbwt(collapsed_str)
        collapsed_runs = []
        run_pos = 0
        bwt_pos_iter = 0
        for char, length in rlbwt_collapsed:
            sources = set()
            for j in range(bwt_pos_iter, bwt_pos_iter + length):
                sources.add(source_array[j])
            collapsed_runs.append(CollapsedRun(char, length, run_pos, sources))
            run_pos += length
            bwt_pos_iter += length

        idx.collapsed_rlbwt = CollapsedRLBWT(collapsed_runs)
        idx.r_collapse = len(rlbwt_collapsed)

        # Original RLBWT stats
        idx.r_concat = len(compute_rlbwt(bwt))

        # Projection BWT stats
        bwt_proj = ''.join(UNIFIED_SENTINEL if is_sentinel(c) else c for c in bwt)
        idx.r_proj = count_runs(bwt_proj)

        # Build variant store
        idx.variant_store = VariantCorrectionStore(variant_entries)

        # Build C-arrays
        # Original C-array (for correct backward search and LF-walk)
        char_counts: Dict[str, int] = {}
        for c in text:
            char_counts[c] = char_counts.get(c, 0) + 1
        idx.c_array_orig = {}
        cum = 0
        for c in sorted(char_counts.keys()):
            idx.c_array_orig[c] = cum
            cum += char_counts[c]

        # C-array for collapsed BWT (used with corrections)
        # IMPORTANT: For backward search, we need the ORIGINAL C-array
        # because the pattern exists in the original text, not the collapsed one.
        # The rank correction handles the BWT character differences.
        idx.c_array = idx.c_array_orig  # Use original C-array!

        # SA samples at original run boundaries
        orig_rlbwt = compute_rlbwt(bwt)
        samples: Dict[int, Tuple[int, int]] = {}
        spos = 0
        for char, length in orig_rlbwt:
            samples[spos] = (sa[spos], source_array[spos])
            if length > 1:
                samples[spos + length - 1] = (
                    sa[spos + length - 1], source_array[spos + length - 1])
            spos += length
        idx.samples = samples

        return idx

    def corrected_rank(self, c: str, i: int) -> int:
        """Compute rank_c(original BWT, i) using collapsed RLBWT + corrections.

        rank_c(BWT, i) = rank_c(collapsed, i) + correction_c(i)

        Time: O(log r_collapse + log V)
        """
        base_rank = self.collapsed_rlbwt.rank(c, i)
        correction = self.variant_store.correction(c, i)
        return base_rank + correction

    def original_char_at(self, i: int) -> str:
        """Get the original BWT character at position i.

        Uses collapsed char + variant lookup.
        """
        collapsed_char = self.collapsed_rlbwt.char_at(i)
        return self.variant_store.corrected_char_at(i, collapsed_char)

    def lf_mapping(self, i: int) -> int:
        """LF-mapping using corrected rank.

        LF(i) = C[BWT[i]] + rank_{BWT[i]}(BWT, i)
        """
        c = self.original_char_at(i)
        return self.c_array[c] + self.corrected_rank(c, i)

    def backward_search(self, pattern: str) -> Tuple[int, int]:
        """Backward search using corrected rank on collapsed RLBWT.

        Returns (sp, ep) or (1, 0) if not found.
        """
        sp = 0
        ep = self.N - 1

        for i in range(len(pattern) - 1, -1, -1):
            c = pattern[i]
            if c not in self.c_array:
                return (1, 0)
            new_sp = self.c_array[c] + self.corrected_rank(c, sp)
            new_ep = self.c_array[c] + self.corrected_rank(c, ep + 1) - 1
            if new_sp > new_ep:
                return (1, 0)
            sp, ep = new_sp, new_ep

        return (sp, ep)

    def count(self, pattern: str) -> int:
        """Count occurrences using corrected backward search."""
        sp, ep = self.backward_search(pattern)
        if sp > ep:
            return 0
        return ep - sp + 1

    def locate(self, pattern: str) -> List[Tuple[int, int]]:
        """Locate all occurrences using LF-walk with corrected rank."""
        sp, ep = self.backward_search(pattern)
        if sp > ep:
            return []

        results = []
        for i in range(sp, ep + 1):
            j = i
            steps = 0
            while j not in self.samples:
                j = self.lf_mapping(j)
                steps += 1
                if steps > self.N:
                    raise RuntimeError("LF-walk exceeded text length")
            sa_val = (self.samples[j][0] + steps) % self.N
            source_id = self._source_array[i]
            results.append((sa_val, source_id))

        return sorted(results)

    def list_documents(self, pattern: str) -> Set[int]:
        """Document listing using collapsed run source bitvectors."""
        sp, ep = self.backward_search(pattern)
        if sp > ep:
            return set()

        doc_set: Set[int] = set()
        for run in self.collapsed_rlbwt.runs:
            run_end = run.start_pos + run.length - 1
            if run_end < sp:
                continue
            if run.start_pos > ep:
                break
            doc_set.update(run.sources)

        return doc_set

    def stats(self) -> MsRIndexV3Stats:
        V = self.variant_store.size
        total = self.r_collapse + V
        return MsRIndexV3Stats(
            r_concat=self.r_concat,
            r_collapse=self.r_collapse,
            r_proj=self.r_proj,
            V=V,
            total_space=total,
            compression=total / self.r_concat if self.r_concat > 0 else 0,
        )


# ============================================================
# Synthetic data generators
# ============================================================

def generate_similar_strings(ref_length, k, d, alphabet="ACGT", seed=42):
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


def generate_shared_variant_strings(ref_length, k, D, freq=0.5,
                                     alphabet="ACGT", seed=42):
    rng = random.Random(seed)
    ref = ''.join(rng.choice(alphabet) for _ in range(ref_length))
    var_positions = rng.sample(range(ref_length), min(D, ref_length))
    variants = {}
    for p in var_positions:
        orig = ref[p]
        choices = [c for c in alphabet if c != orig]
        alt = rng.choice(choices)
        carriers = set()
        for i in range(k):
            if rng.random() < freq:
                carriers.add(i)
        if not carriers:
            carriers.add(rng.randint(0, k - 1))
        variants[p] = (alt, carriers)
    strings = []
    for i in range(k):
        s = list(ref)
        for p, (alt, carriers) in variants.items():
            if i in carriers:
                s[p] = alt
        strings.append(''.join(s))
    return ref, strings


# ============================================================
# Tests
# ============================================================

def run_tests():
    print("=" * 90)
    print("CORRECTNESS TESTS: v3 (Variant-Corrected Collapsed RLBWT)")
    print("=" * 90)
    all_passed = True

    # Test 1: Count
    print("\n--- Test 1: Count correctness ---")
    for test_strings, label in [
        (["ACGTACGTAC", "ACGTACGTAT", "ACGTACGTAG"], "3 similar strings"),
        (["AAACCC", "AAAGGG", "AAATTT"], "3 strings with different suffixes"),
        (["ABCABC", "ABCABD", "ABCABE"], "3 strings differing at end"),
        (["AAAA", "AAAA", "AAAA", "AAAA"], "4 identical strings"),
    ]:
        idx = MsRIndexV3.build(test_strings)
        text = concatenate_collection(test_strings)

        patterns = set()
        for s in test_strings:
            for l in range(1, min(6, len(s) + 1)):
                for start in range(len(s) - l + 1):
                    patterns.add(s[start:start + l])
        patterns.add("ZZZZZ")  # not found

        for pat in sorted(patterns):
            # Naive count in concatenation (including across boundaries)
            naive = 0
            for s in test_strings:
                p = 0
                while (p := s.find(pat, p)) != -1:
                    naive += 1
                    p += 1

            v3_count = idx.count(pat)
            if v3_count != naive:
                print(f"  FAIL [{label}]: count('{pat}') = {v3_count} (expected {naive})")
                all_passed = False

        st = idx.stats()
        print(f"  OK [{label}]: all patterns correct. "
              f"r_concat={st.r_concat} r_collapse={st.r_collapse} V={st.V}")

    # Test 2: Locate
    print("\n--- Test 2: Locate correctness ---")
    for test_strings, label in [
        (["ABCABC", "ABCABD", "ABCABE"], "3 similar"),
        (["ACGTACGTAC", "ACGTACGTAT"], "2 similar"),
    ]:
        idx = MsRIndexV3.build(test_strings)
        text = concatenate_collection(test_strings)

        for pat in ["ABC", "AB", "A", "ACGT", "AC"]:
            # Naive locate in concatenation
            naive_pos = []
            p = 0
            while (p := text.find(pat, p)) != -1:
                naive_pos.append(p)
                p += 1
            naive_pos.sort()

            v3_results = idx.locate(pat)
            v3_pos = sorted(pos for pos, src in v3_results)

            if v3_pos != naive_pos:
                print(f"  FAIL [{label}]: locate('{pat}') = {v3_pos} (expected {naive_pos})")
                all_passed = False
            elif naive_pos:
                print(f"  OK [{label}]: locate('{pat}') = {v3_pos}")

    # Test 3: Document listing
    print("\n--- Test 3: Document listing ---")
    strings = ["AAACCC", "AAAGGG", "AAATTT"]
    idx = MsRIndexV3.build(strings)

    for pat, expected in [("AAA", {0,1,2}), ("CCC", {0}), ("GGG", {1}), ("TTT", {2})]:
        docs = idx.list_documents(pat)
        ok = expected.issubset(docs)
        status = "OK" if ok else "FAIL"
        if not ok:
            all_passed = False
        print(f"  {status}: docs('{pat}') = {sorted(docs)} (expected {sorted(expected)})")

    # Test 4: Stress test with random strings
    print("\n--- Test 4: Stress test (random similar strings) ---")
    for k in [2, 4, 8]:
        for d in [1, 3, 5]:
            ref, strings = generate_similar_strings(80, k, d, seed=123 + k + d)
            idx = MsRIndexV3.build(strings)

            # Test 50 random substrings of the reference
            rng = random.Random(999)
            test_ok = True
            for _ in range(50):
                plen = rng.randint(2, 8)
                pstart = rng.randint(0, len(ref) - plen)
                pat = ref[pstart:pstart + plen]

                naive = sum(
                    sum(1 for j in range(len(s) - len(pat) + 1) if s[j:j+len(pat)] == pat)
                    for s in strings
                )
                v3_count = idx.count(pat)
                if v3_count != naive:
                    print(f"    FAIL k={k} d={d}: count('{pat}') = {v3_count} (expected {naive})")
                    test_ok = False
                    all_passed = False

            if test_ok:
                st = idx.stats()
                print(f"  OK k={k} d={d}: all 50 patterns correct. "
                      f"r_concat={st.r_concat} r_collapse={st.r_collapse} "
                      f"V={st.V} compression={st.compression:.3f}")

    print()
    if all_passed:
        print("ALL TESTS PASSED [OK]")
    else:
        print("SOME TESTS FAILED [X]")
    return all_passed


def run_experiments():
    """Run comprehensive experiments comparing all approaches."""
    print()
    print("=" * 110)
    print("COMPREHENSIVE EXPERIMENT: Space Analysis")
    print("=" * 110)

    # Experiment: Shared variants at different frequencies
    print()
    print("--- Shared Variants: r_collapse + V vs r_concat ---")
    print(f"{'k':>4} {'D':>4} {'freq':>5} {'r_concat':>10} {'r_proj':>8} "
          f"{'r_coll':>8} {'V':>6} {'r_coll+V':>9} {'savings':>8}")
    print("-" * 85)

    for D in [5, 10, 20]:
        for freq in [0.1, 0.3, 0.5]:
            for k in [4, 8, 16, 32]:
                ref, strings = generate_shared_variant_strings(
                    300, k, D, freq=freq, seed=42)
                idx = MsRIndexV3.build(strings)
                st = idx.stats()

                savings = 1.0 - st.compression
                print(f"{k:>4} {D:>4} {freq:>5.1f} {st.r_concat:>10} "
                      f"{st.r_proj:>8} {st.r_collapse:>8} {st.V:>6} "
                      f"{st.total_space:>9} {savings:>7.1%}")
        print()

    # Experiment: k-independence of r_collapse
    print()
    print("--- k-Independence Test (D=15 shared variants, freq=0.3) ---")
    print(f"{'k':>5} {'r_concat':>10} {'r_collapse':>12} {'V':>6} "
          f"{'r_coll+V':>9} {'savings':>8}")
    print("-" * 60)

    for k in [2, 4, 8, 16, 32, 48, 64]:
        ref, strings = generate_shared_variant_strings(
            300, k, 15, freq=0.3, seed=42)
        idx = MsRIndexV3.build(strings)
        st = idx.stats()
        savings = 1.0 - st.compression
        print(f"{k:>5} {st.r_concat:>10} {st.r_collapse:>12} {st.V:>6} "
              f"{st.total_space:>9} {savings:>7.1%}")


def main():
    passed = run_tests()
    if passed:
        run_experiments()
    else:
        print("\nSkipping experiments due to test failures.")
        sys.exit(1)


if __name__ == "__main__":
    main()
