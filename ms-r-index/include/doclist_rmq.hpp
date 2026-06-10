#pragma once

#include <vector>
#include <set>
#include <cstdint>
#include <algorithm>

namespace msridx {

/**
 * @brief Output-sensitive range-distinct (document listing) via RMQ over the
 *        previous-occurrence array C (Muthukrishnan / Sadakane), with
 *        already-seen pruning so that NO C values are read at query time.
 *
 * Given the document array DA (DA[p] = source of SA position p), reports the
 * distinct values of DA in [a, b] in O(ndoc) range-minimum queries and O(ndoc)
 * DA accesses -- INDEPENDENT of the range length (b - a + 1). This removes the
 * boundary-run-length dependence of the core boundary-walk method (Theorem A):
 * even a long, source-poor boundary run is resolved in O(ndoc) work.
 *
 * Two query variants are provided and verified to agree:
 *   - range_distinct_seen():  uses RMQ + a k-bit "seen" array, reading NO C
 *     values. This is the variant whose space the paper's Theorem B charges
 *     (2N + o(N) bits for the RMQ over C; DA[m] from the core via locate).
 *   - range_distinct_ctest(): the textbook variant using the explicit test
 *     C[m] < a. Kept only as an independent cross-check in the test suite.
 *
 * NOTE (space). This reference realization keeps DA and an O(N log N)-word
 * sparse-table RMQ for simplicity of verification; what the tests exercise is
 * the QUERY behaviour (correctness and the O(ndoc) operation count). The
 * succinct 2N+o(N)-bit RMQ and locate-based DA access asserted by Theorem B do
 * not change the query's operation count, which is what is measured here.
 */
class DocListRMQ {
public:
    void build(const std::vector<uint32_t>& da) {
        da_ = da;
        const size_t n = da_.size();
        c_.assign(n, -1);
        uint32_t maxs = 0;
        for (auto v : da_) maxs = std::max(maxs, v);
        k_ = static_cast<size_t>(maxs) + 1;
        std::vector<int64_t> last(k_, -1);
        for (size_t p = 0; p < n; ++p) {
            c_[p] = last[da_[p]];
            last[da_[p]] = static_cast<int64_t>(p);
        }
        build_sparse_();
    }

    /// Distinct DA values in [a, b] (inclusive). No C values are read.
    std::set<uint32_t> range_distinct_seen(uint64_t a, uint64_t b,
                                           size_t* ops = nullptr) const {
        std::set<uint32_t> out;
        if (da_.empty() || a > b || b >= da_.size()) return out;
        std::vector<uint8_t> seen(k_, 0);
        recurse_seen_(a, b, seen, out, ops);
        return out;
    }

    /// The document array DA (DA[p] = source of SA position p).
    const std::vector<uint32_t>& da() const { return da_; }

    /// The previous-occurrence array C (C[p] = prev pos with same source, or -1).
    const std::vector<int64_t>& c() const { return c_; }

    /// Textbook variant using the explicit C[m] < a test (cross-check only).
    std::set<uint32_t> range_distinct_ctest(uint64_t a, uint64_t b,
                                            size_t* ops = nullptr) const {
        std::set<uint32_t> out;
        if (da_.empty() || a > b || b >= da_.size()) return out;
        recurse_ctest_(a, b, a, out, ops);
        return out;
    }

private:
    std::vector<uint32_t> da_;
    std::vector<int64_t> c_;
    std::vector<std::vector<uint32_t>> sp_;  // sparse table of argmin index over c_
    std::vector<uint32_t> log_;
    size_t k_ = 0;

    void build_sparse_() {
        const size_t n = c_.size();
        log_.assign(n + 1, 0);
        for (size_t i = 2; i <= n; ++i) log_[i] = log_[i / 2] + 1;
        const size_t levels = (n ? log_[n] : 0) + 1;
        sp_.assign(levels, std::vector<uint32_t>(n));
        for (size_t i = 0; i < n; ++i) sp_[0][i] = static_cast<uint32_t>(i);
        for (size_t j = 1; j < levels; ++j) {
            const size_t len = static_cast<size_t>(1) << j;
            for (size_t i = 0; i + len <= n; ++i) {
                uint32_t l = sp_[j - 1][i];
                uint32_t r = sp_[j - 1][i + (len >> 1)];
                sp_[j][i] = (c_[l] <= c_[r]) ? l : r;  // ties -> leftmost
            }
        }
    }

    uint32_t argmin_(uint64_t a, uint64_t b) const {  // inclusive
        const size_t j = log_[b - a + 1];
        uint32_t l = sp_[j][a];
        uint32_t r = sp_[j][b - (static_cast<size_t>(1) << j) + 1];
        return (c_[l] <= c_[r]) ? l : r;
    }

    void recurse_seen_(uint64_t l, uint64_t r, std::vector<uint8_t>& seen,
                       std::set<uint32_t>& out, size_t* ops) const {
        if (l > r) return;
        if (ops) ++*ops;
        const uint32_t m = argmin_(l, r);
        const uint32_t d = da_[m];
        if (seen[d]) return;  // min already seen => all C>=a here => prune
        seen[d] = 1;
        out.insert(d);
        if (m > l) recurse_seen_(l, m - 1, seen, out, ops);
        recurse_seen_(m + 1, r, seen, out, ops);
    }

    void recurse_ctest_(uint64_t l, uint64_t r, uint64_t a,
                        std::set<uint32_t>& out, size_t* ops) const {
        if (l > r) return;
        if (ops) ++*ops;
        const uint32_t m = argmin_(l, r);
        if (c_[m] >= static_cast<int64_t>(a)) return;  // no first-occurrence here
        out.insert(da_[m]);
        if (m > l) recurse_ctest_(l, m - 1, a, out, ops);
        recurse_ctest_(m + 1, r, a, out, ops);
    }
};

}  // namespace msridx
