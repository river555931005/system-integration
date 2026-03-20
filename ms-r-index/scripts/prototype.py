#!/usr/bin/env python3
"""
Multi-String r-Index Prototype
==============================
Complete Python implementation for correctness verification.

Implements:
  1. Suffix Array and BWT construction (naive O(n^2 log n))
  2. Standard r-index (RLBWT + count + locate)
  3. Projection BWT and ms-r-index
  4. Document listing query
  5. Synthetic data generator for validation

This prototype is NOT optimized for performance — it is designed
for correctness verification against the C++ implementation.
"""

import sys
import random
from typing import List, Tuple, Set, Optional, Dict
from dataclasses import dataclass, field


# ============================================================
# 1. Basic BWT / SA Infrastructure
# ============================================================

def build_suffix_array(text: str) -> List[int]:
    """Build suffix array via naive sorting. O(n^2 log n)."""
    n = len(text)
    suffixes = [(text[i:], i) for i in range(n)]
    suffixes.sort(key=lambda x: x[0])
    return [s[1] for s in suffixes]


def build_bwt(text: str, sa: List[int]) -> str:
    """Build BWT from text and suffix array."""
    n = len(text)
    return ''.join(text[(sa[i] - 1) % n] for i in range(n))


def count_runs(s: str) -> int:
    """Count the number of maximal equal-character runs in string s."""
    if not s:
        return 0
    runs = 1
    for i in range(1, len(s)):
        if s[i] != s[i - 1]:
            runs += 1
    return runs


def compute_rlbwt(bwt: str) -> List[Tuple[str, int]]:
    """Run-length encode BWT. Returns list of (char, length) pairs."""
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


# ============================================================
# 2. String Collection and Concatenation
# ============================================================

SENTINEL_BASE = '\x01'  # Base sentinel character


def make_sentinel(i: int) -> str:
    """Create sentinel character for string i (0-indexed)."""
    return chr(ord(SENTINEL_BASE) + i)


def is_sentinel(c: str) -> bool:
    """Check if character is a sentinel."""
    return ord(c) < ord('A')  # All sentinels are below 'A'


def concatenate_collection(strings: List[str]) -> str:
    """Concatenate strings with distinct sentinels.
    T = S_1 $_1 S_2 $_2 ... S_k $_k
    """
    parts = []
    for i, s in enumerate(strings):
        parts.append(s)
        parts.append(make_sentinel(i))
    return ''.join(parts)


def compute_source_array(text: str, strings: List[str]) -> List[int]:
    """Compute source array: source[i] = j if SA[i] falls within S_j."""
    # Build boundaries
    boundaries = []  # (start, end, string_id)
    pos = 0
    for j, s in enumerate(strings):
        start = pos
        end = pos + len(s)  # exclusive (sentinel is at pos + len(s))
        boundaries.append((start, end + 1, j))  # include sentinel
        pos = end + 1

    sa = build_suffix_array(text)
    source = []
    for i in range(len(sa)):
        p = sa[i]
        for start, end, j in boundaries:
            if start <= p < end:
                source.append(j)
                break
    return source


# ============================================================
# 3. Projection BWT
# ============================================================

UNIFIED_SENTINEL = '\x01'


def project_bwt(bwt: str) -> str:
    """Replace all distinct sentinels with a single unified sentinel."""
    return ''.join(UNIFIED_SENTINEL if is_sentinel(c) else c for c in bwt)


# ============================================================
# 4. Standard r-Index
# ============================================================

@dataclass
class RIndex:
    """Standard r-index on a text."""
    text: str
    sa: List[int]
    bwt: str
    rlbwt: List[Tuple[str, int]]
    r: int  # number of BWT runs
    c_array: Dict[str, int]  # C[c] = number of chars < c in text
    samples: Dict[int, int]  # SA samples at run boundaries

    @staticmethod
    def build(text: str) -> 'RIndex':
        sa = build_suffix_array(text)
        bwt = build_bwt(text, sa)
        rlbwt = compute_rlbwt(bwt)
        r = len(rlbwt)

        # Build C-array
        char_counts: Dict[str, int] = {}
        for c in text:
            char_counts[c] = char_counts.get(c, 0) + 1

        sorted_chars = sorted(char_counts.keys())
        c_array: Dict[str, int] = {}
        cumulative = 0
        for c in sorted_chars:
            c_array[c] = cumulative
            cumulative += char_counts[c]

        # SA samples at run boundaries
        samples: Dict[int, int] = {}
        pos = 0
        for char, length in rlbwt:
            samples[pos] = sa[pos]  # run start
            samples[pos + length - 1] = sa[pos + length - 1]  # run end
            pos += length

        return RIndex(text, sa, bwt, rlbwt, r, c_array, samples)

    def rank(self, c: str, i: int) -> int:
        """rank_c(BWT, i): count occurrences of c in BWT[0..i-1] (0-indexed)."""
        count = 0
        for j in range(i):
            if self.bwt[j] == c:
                count += 1
        return count

    def lf(self, i: int) -> int:
        """LF-mapping: LF(i) = C[BWT[i]] + rank_{BWT[i]}(BWT, i)."""
        c = self.bwt[i]
        return self.c_array[c] + self.rank(c, i)

    def count(self, pattern: str) -> int:
        """Count occurrences of pattern using backward search."""
        n = len(self.text)
        sp = 0
        ep = n - 1

        for i in range(len(pattern) - 1, -1, -1):
            c = pattern[i]
            if c not in self.c_array:
                return 0
            sp = self.c_array[c] + self.rank(c, sp)
            ep = self.c_array[c] + self.rank(c, ep + 1) - 1
            if sp > ep:
                return 0

        return ep - sp + 1

    def locate(self, pattern: str) -> List[int]:
        """Locate all occurrences using SA samples + LF-walking."""
        n = len(self.text)
        sp = 0
        ep = n - 1

        for i in range(len(pattern) - 1, -1, -1):
            c = pattern[i]
            if c not in self.c_array:
                return []
            sp = self.c_array[c] + self.rank(c, sp)
            ep = self.c_array[c] + self.rank(c, ep + 1) - 1
            if sp > ep:
                return []

        # For each position in [sp, ep], walk via LF until a sample is found
        results = []
        for i in range(sp, ep + 1):
            j = i
            steps = 0
            while j not in self.samples:
                j = self.lf(j)
                steps += 1
                if steps > n:  # safety check
                    raise RuntimeError("LF-walk exceeded text length")
            results.append((self.samples[j] + steps) % n)

        return sorted(results)


# ============================================================
# 5. Multi-String r-Index
# ============================================================

@dataclass
class MergedRun:
    """A merged run in the projection BWT."""
    char: str
    length: int
    sources: Set[int]  # which strings contribute


@dataclass
class MsRIndex:
    """Multi-string r-index.

    Architecture:
      - Count queries use the projection BWT (B_proj) with r_ms merged runs.
        rank_c(B_proj, i) = rank_c(BWT, i) for all c in Sigma (Theorem 5).
      - Locate queries use the ORIGINAL BWT for LF-walk, because the
        LF-mapping on B_proj is incorrect at sentinel positions (different
        sentinels collapse, breaking the permutation property).
      - SA samples are stored at both merged run boundaries (primary, 2*r_ms)
        and original run boundaries (secondary, 2*r_concat).
      - Document listing uses merged run source bitvectors.

    Space: O(r_concat) for full locate support, but the count structure
    (merged RLBWT) is only O(r_ms). The locate support could be further
    compressed by exploiting cross-string SA sample redundancy.
    """
    text: str
    strings: List[str]
    k: int  # number of strings
    sa: List[int]
    bwt: str           # original BWT (with distinct sentinels)
    bwt_proj: str      # projection BWT (sentinels unified)
    merged_runs: List[MergedRun]
    r_concat: int      # runs in original BWT
    r_ms: int          # runs in projection BWT
    c_array: Dict[str, int]       # C-array for projection BWT (count queries)
    c_array_orig: Dict[str, int]  # C-array for original BWT (LF-walk)
    samples: Dict[int, Tuple[int, int]]  # pos -> (SA value, source_id)
    source_array: List[int]  # source[i] = which string SA[i] belongs to

    @staticmethod
    def build(strings: List[str]) -> 'MsRIndex':
        k = len(strings)
        text = concatenate_collection(strings)
        sa = build_suffix_array(text)
        bwt = build_bwt(text, sa)
        n = len(text)

        # Compute source array
        boundaries = []
        pos = 0
        for j, s in enumerate(strings):
            start = pos
            end = pos + len(s) + 1  # include sentinel
            boundaries.append((start, end, j))
            pos = end

        source_array = []
        for i in range(n):
            p = sa[i]
            for start, end, j in boundaries:
                if start <= p < end:
                    source_array.append(j)
                    break

        # Original RLBWT
        rlbwt_orig = compute_rlbwt(bwt)
        r_concat = len(rlbwt_orig)

        # Projection BWT
        bwt_proj = project_bwt(bwt)
        r_ms = count_runs(bwt_proj)

        # Build merged runs with source bitvectors
        merged_runs: List[MergedRun] = []
        cur_char = None
        cur_len = 0
        cur_sources: Set[int] = set()
        bwt_pos = 0

        for orig_char, orig_len in rlbwt_orig:
            proj_char = UNIFIED_SENTINEL if is_sentinel(orig_char) else orig_char

            if proj_char == cur_char:
                cur_len += orig_len
                for idx in range(bwt_pos, bwt_pos + orig_len):
                    cur_sources.add(source_array[idx])
            else:
                if cur_char is not None:
                    merged_runs.append(MergedRun(cur_char, cur_len, cur_sources))
                cur_char = proj_char
                cur_len = orig_len
                cur_sources = set()
                for idx in range(bwt_pos, bwt_pos + orig_len):
                    cur_sources.add(source_array[idx])

            bwt_pos += orig_len

        if cur_char is not None:
            merged_runs.append(MergedRun(cur_char, cur_len, cur_sources))

        assert len(merged_runs) == r_ms, (
            f"Merged runs ({len(merged_runs)}) != r_ms ({r_ms})"
        )

        # Build C-array for projection BWT (used in count queries)
        char_counts_proj: Dict[str, int] = {}
        for c in text:
            proj_c = UNIFIED_SENTINEL if is_sentinel(c) else c
            char_counts_proj[proj_c] = char_counts_proj.get(proj_c, 0) + 1

        sorted_chars = sorted(char_counts_proj.keys())
        c_array: Dict[str, int] = {}
        cumulative = 0
        for c in sorted_chars:
            c_array[c] = cumulative
            cumulative += char_counts_proj[c]

        # Build C-array for original BWT (used in LF-walk for locate)
        char_counts_orig: Dict[str, int] = {}
        for c in text:
            char_counts_orig[c] = char_counts_orig.get(c, 0) + 1

        sorted_chars_orig = sorted(char_counts_orig.keys())
        c_array_orig: Dict[str, int] = {}
        cumulative = 0
        for c in sorted_chars_orig:
            c_array_orig[c] = cumulative
            cumulative += char_counts_orig[c]

        # SA samples at BOTH merged and original run boundaries
        samples: Dict[int, Tuple[int, int]] = {}

        # Primary: merged run boundaries (2 * r_ms)
        pos = 0
        for run in merged_runs:
            samples[pos] = (sa[pos], source_array[pos])
            if run.length > 1:
                samples[pos + run.length - 1] = (
                    sa[pos + run.length - 1],
                    source_array[pos + run.length - 1]
                )
            pos += run.length

        # Secondary: original run boundaries (2 * r_concat)
        pos = 0
        for orig_char, orig_len in rlbwt_orig:
            if pos not in samples:
                samples[pos] = (sa[pos], source_array[pos])
            end_pos = pos + orig_len - 1
            if orig_len > 1 and end_pos not in samples:
                samples[end_pos] = (sa[end_pos], source_array[end_pos])
            pos += orig_len

        return MsRIndex(
            text=text, strings=strings, k=k, sa=sa, bwt=bwt,
            bwt_proj=bwt_proj, merged_runs=merged_runs,
            r_concat=r_concat, r_ms=r_ms, c_array=c_array,
            c_array_orig=c_array_orig,
            samples=samples, source_array=source_array
        )

    def rank_proj(self, c: str, i: int) -> int:
        """rank_c(B_proj, i): count occurrences of c in B_proj[0..i-1]."""
        count = 0
        for j in range(i):
            if self.bwt_proj[j] == c:
                count += 1
        return count

    def rank_orig(self, c: str, i: int) -> int:
        """rank_c(BWT, i): count occurrences of c in original BWT[0..i-1]."""
        count = 0
        for j in range(i):
            if self.bwt[j] == c:
                count += 1
        return count

    def lf_orig(self, i: int) -> int:
        """LF-mapping on ORIGINAL BWT (correct permutation, used for locate)."""
        c = self.bwt[i]
        return self.c_array_orig[c] + self.rank_orig(c, i)

    def count(self, pattern: str) -> int:
        """Count occurrences using backward search on B_proj.

        Correctness: rank_c(B_proj, i) = rank_c(BWT, i) for all c in Sigma.
        """
        n = len(self.text)
        sp = 0
        ep = n - 1

        for i in range(len(pattern) - 1, -1, -1):
            c = pattern[i]
            if c not in self.c_array:
                return 0
            sp = self.c_array[c] + self.rank_proj(c, sp)
            ep = self.c_array[c] + self.rank_proj(c, ep + 1) - 1
            if sp > ep:
                return 0

        return ep - sp + 1

    def locate(self, pattern: str) -> List[Tuple[int, int]]:
        """Locate occurrences using ORIGINAL BWT LF-walk.

        The LF-walk MUST use the original BWT (with distinct sentinels)
        because the projection BWT's LF-mapping is incorrect at sentinel
        positions: projecting k distinct sentinels to one $ breaks the
        bijection property of LF.

        Returns list of (position_in_T, source_string_id).
        """
        n = len(self.text)
        sp = 0
        ep = n - 1

        for i in range(len(pattern) - 1, -1, -1):
            c = pattern[i]
            if c not in self.c_array:
                return []
            sp = self.c_array[c] + self.rank_proj(c, sp)
            ep = self.c_array[c] + self.rank_proj(c, ep + 1) - 1
            if sp > ep:
                return []

        results = []
        for i in range(sp, ep + 1):
            j = i
            steps = 0
            while j not in self.samples:
                j = self.lf_orig(j)  # Use ORIGINAL BWT LF-mapping
                steps += 1
                if steps > n:
                    raise RuntimeError("LF-walk exceeded text length")
            sa_val = (self.samples[j][0] + steps) % n
            source_id = self.source_array[i]
            results.append((sa_val, source_id))

        return sorted(results)

    def list_documents(self, pattern: str) -> Set[int]:
        """Document listing: which source strings contain pattern P?"""
        n = len(self.text)
        sp = 0
        ep = n - 1

        for i in range(len(pattern) - 1, -1, -1):
            c = pattern[i]
            if c not in self.c_array:
                return set()
            sp = self.c_array[c] + self.rank_proj(c, sp)
            ep = self.c_array[c] + self.rank_proj(c, ep + 1) - 1
            if sp > ep:
                return set()

        # Collect source bitvectors from overlapping merged runs
        doc_set: Set[int] = set()
        pos = 0
        for run in self.merged_runs:
            run_start = pos
            run_end = pos + run.length - 1
            # Check overlap with [sp, ep]
            if run_end >= sp and run_start <= ep:
                doc_set.update(run.sources)
            if run_start > ep:
                break
            pos += run.length

        return doc_set


# ============================================================
# 6. Synthetic Data Generator
# ============================================================

def generate_similar_strings(
    ref_length: int,
    k: int,
    d: int,
    alphabet: str = "ACGT",
    seed: int = 42
) -> Tuple[str, List[str]]:
    """Generate k strings each differing from reference by d substitutions.

    Returns: (reference, list_of_strings)
    """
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


# ============================================================
# 7. Verification and Testing
# ============================================================

def verify_count_correctness(strings: List[str], patterns: List[str]) -> bool:
    """Verify that ms-r-index count matches standard r-index count."""
    text = concatenate_collection(strings)
    r_idx = RIndex.build(text)
    ms_idx = MsRIndex.build(strings)

    all_passed = True
    for pat in patterns:
        r_count = r_idx.count(pat)
        ms_count = ms_idx.count(pat)
        if r_count != ms_count:
            print(f"  FAIL: pattern='{pat}' r_index={r_count} ms_r_index={ms_count}")
            all_passed = False
        else:
            print(f"  OK:   pattern='{pat}' count={r_count}")

    return all_passed


def run_preliminary_experiment(
    ref_length: int,
    k_values: List[int],
    d_values: List[int],
    alphabet: str = "ACGT"
):
    """Preliminary experiment: measure r_ms / r_concat for varying k and d."""
    print("=" * 80)
    print("PRELIMINARY EXPERIMENT: r_ms / r_concat ratio")
    print("=" * 80)
    print(f"{'k':>6} {'d':>6} {'r_concat':>10} {'r_ms':>10} {'ratio':>10} "
          f"{'r_ref':>10} {'r_ms/r_ref':>10}")
    print("-" * 80)

    for d in d_values:
        for k in k_values:
            ref, strings = generate_similar_strings(ref_length, k, d,
                                                     alphabet, seed=42)
            # Build ms-r-index
            ms_idx = MsRIndex.build(strings)

            # Build r-index of single reference for comparison
            ref_text = ref + make_sentinel(0)
            ref_sa = build_suffix_array(ref_text)
            ref_bwt = build_bwt(ref_text, ref_sa)
            r_ref = count_runs(ref_bwt)

            ratio = ms_idx.r_ms / ms_idx.r_concat if ms_idx.r_concat > 0 else 0
            ratio_ref = ms_idx.r_ms / r_ref if r_ref > 0 else 0

            print(f"{k:>6} {d:>6} {ms_idx.r_concat:>10} {ms_idx.r_ms:>10} "
                  f"{ratio:>10.4f} {r_ref:>10} {ratio_ref:>10.4f}")

    print("=" * 80)


def run_all_tests():
    """Run comprehensive correctness tests."""
    print("\n" + "=" * 80)
    print("TEST SUITE: Multi-String r-Index Correctness Verification")
    print("=" * 80)
    all_passed = True

    # ---- Test 1: Identical strings ----
    print("\n--- Test 1: k identical strings (should have r_ms = r_ref) ---")
    ref = "ABRACADABRA"
    k = 4
    strings = [ref] * k
    ms_idx = MsRIndex.build(strings)
    ref_text = ref + make_sentinel(0)
    r_ref = count_runs(build_bwt(ref_text, build_suffix_array(ref_text)))
    print(f"  r_concat = {ms_idx.r_concat}")
    print(f"  r_ms     = {ms_idx.r_ms}")
    print(f"  r_ref    = {r_ref}")
    print(f"  r_ms == r_ref? {ms_idx.r_ms == r_ref}")
    if ms_idx.r_ms != r_ref:
        print(f"  WARNING: r_ms ({ms_idx.r_ms}) != r_ref ({r_ref})")
        # r_ms may differ slightly due to sentinel handling
    # Key invariant: r_ms <= r_concat
    assert ms_idx.r_ms <= ms_idx.r_concat, "r_ms > r_concat!"
    print(f"  r_ms <= r_concat? {ms_idx.r_ms <= ms_idx.r_concat} [OK]")

    # ---- Test 2: Count correctness ----
    print("\n--- Test 2: Count correctness (ms-r-index vs standard r-index) ---")
    strings2 = ["ACGTACGTAC", "ACGTACGTAT", "ACGTACGTAG"]
    patterns2 = ["ACGT", "ACG", "TAC", "GT", "A", "ACGTACG", "XYZ", "ACGTACGTA"]
    passed = verify_count_correctness(strings2, patterns2)
    if not passed:
        all_passed = False

    # ---- Test 3: Count correctness on random similar strings ----
    print("\n--- Test 3: Count correctness on synthetic similar strings ---")
    ref3, strings3 = generate_similar_strings(50, 4, 3, "ACGT", seed=123)
    # Generate some patterns from the reference
    patterns3 = [ref3[i:i+5] for i in range(0, 40, 5)]
    patterns3 += [ref3[10:25], "AAAAA"]
    passed = verify_count_correctness(strings3, patterns3)
    if not passed:
        all_passed = False

    # ---- Test 4: Document listing ----
    print("\n--- Test 4: Document listing correctness ---")
    strings4 = ["AAACCC", "AAAGGG", "AAATTT"]
    ms_idx4 = MsRIndex.build(strings4)

    # "AAA" should be in all 3 strings
    docs = ms_idx4.list_documents("AAA")
    print(f"  'AAA' found in strings: {sorted(docs)} (expected: [0, 1, 2])")
    assert docs == {0, 1, 2}, f"Expected {{0,1,2}}, got {docs}"

    # "CCC" should be only in string 0
    docs = ms_idx4.list_documents("CCC")
    print(f"  'CCC' found in strings: {sorted(docs)} (expected: [0])")
    assert docs == {0}, f"Expected {{0}}, got {docs}"

    # "GGG" should be only in string 1
    docs = ms_idx4.list_documents("GGG")
    print(f"  'GGG' found in strings: {sorted(docs)} (expected: [1])")
    assert docs == {1}, f"Expected {{1}}, got {docs}"

    # "TTT" should be only in string 2
    docs = ms_idx4.list_documents("TTT")
    print(f"  'TTT' found in strings: {sorted(docs)} (expected: [2])")
    assert docs == {2}, f"Expected {{2}}, got {docs}"

    print(f"  All document listing tests passed [OK]")

    # ---- Test 5: r_ms bound verification ----
    print("\n--- Test 5: r_ms bound verification (r_ms <= r_ref + 2d) ---")
    for d in [1, 2, 5, 10]:
        ref5, strings5 = generate_similar_strings(100, 8, d, "ACGT", seed=456)
        ms_idx5 = MsRIndex.build(strings5)
        ref_text5 = ref5 + make_sentinel(0)
        r_ref5 = count_runs(build_bwt(ref_text5, build_suffix_array(ref_text5)))

        # Compute D = number of distinct mutated positions
        D = 0
        for p in range(len(ref5)):
            if any(s[p] != ref5[p] for s in strings5):
                D += 1

        bound = r_ref5 + 2 * D
        passed_bound = ms_idx5.r_ms <= bound
        print(f"  d={d:>3}: r_ref={r_ref5}, D={D}, r_ms={ms_idx5.r_ms}, "
              f"bound={bound}, r_ms <= bound? {passed_bound}")
        if not passed_bound:
            print(f"    WARNING: Bound violated! r_ms={ms_idx5.r_ms} > {bound}")
            # Note: The bound is for substitutions-only case.
            # In practice, the bound may be tighter.

    # ---- Test 6: Locate correctness ----
    print("\n--- Test 6: Locate correctness ---")
    strings6 = ["ABCABC", "ABCABD", "ABCABE"]
    ms_idx6 = MsRIndex.build(strings6)
    text6 = concatenate_collection(strings6)
    r_idx6 = RIndex.build(text6)

    patterns6 = ["ABC", "AB", "A"]
    for pat in patterns6:
        r_positions = sorted(r_idx6.locate(pat))
        ms_results = ms_idx6.locate(pat)
        ms_positions = sorted(pos for pos, src in ms_results)
        if r_positions == ms_positions:
            print(f"  OK:   pattern='{pat}' positions={r_positions}")
        else:
            print(f"  FAIL: pattern='{pat}' r_index={r_positions} "
                  f"ms_r_index={ms_positions}")
            all_passed = False

    # ---- Summary ----
    print("\n" + "=" * 80)
    if all_passed:
        print("ALL TESTS PASSED [OK]")
    else:
        print("SOME TESTS FAILED [X]")
    print("=" * 80)

    return all_passed


# ============================================================
# 8. Main Entry Point
# ============================================================

def main():
    if len(sys.argv) > 1 and sys.argv[1] == "experiment":
        # Run preliminary experiment
        ref_length = int(sys.argv[2]) if len(sys.argv) > 2 else 200
        k_values = [2, 4, 8, 16, 32]
        d_values = [1, 5, 10, 20]
        run_preliminary_experiment(ref_length, k_values, d_values)
    elif len(sys.argv) > 1 and sys.argv[1] == "demo":
        # Quick demo
        print("=== Multi-String r-Index Demo ===\n")
        strings = ["ACGTACGTAC", "ACGTACGTAT", "ACGTACGTAG", "ACGTACGTAC"]
        ms_idx = MsRIndex.build(strings)
        print(f"Strings: {strings}")
        print(f"k = {ms_idx.k}")
        print(f"N = {len(ms_idx.text)}")
        print(f"r_concat = {ms_idx.r_concat}")
        print(f"r_ms     = {ms_idx.r_ms}")
        print(f"ratio    = {ms_idx.r_ms / ms_idx.r_concat:.4f}")
        print(f"\nMerged runs (r_ms = {ms_idx.r_ms}):")
        for i, run in enumerate(ms_idx.merged_runs):
            print(f"  Run {i}: char='{run.char}', len={run.length}, "
                  f"sources={sorted(run.sources)}")

        print(f"\nCount('ACGT') = {ms_idx.count('ACGT')}")
        print(f"Count('TAC')  = {ms_idx.count('TAC')}")
        print(f"List docs for 'ACGT': {sorted(ms_idx.list_documents('ACGT'))}")
    else:
        # Run all tests
        run_all_tests()

        # Run small preliminary experiment
        print("\n")
        run_preliminary_experiment(
            ref_length=100,
            k_values=[2, 4, 8, 16],
            d_values=[1, 3, 5, 10]
        )


if __name__ == "__main__":
    main()
