#pragma once
/**
 * @file source_bitvectors.hpp
 * @brief Dynamic-width per-run source bitvectors for arbitrary k (resolves
 *        ISSUES I3 "k > 64" and I7 "source_bitvectors.hpp missing").
 *
 * Each collapsed run records which source strings (haplotypes) contribute to
 * it. The previous design stored this as a single inline uint64_t, capping the
 * collection at k <= 64. The target application (human pangenome, HPRC chr20 =
 * 94 haplotypes, full pangenomes in the thousands) needs k well beyond 64.
 *
 * This structure stores all runs' bitvectors in ONE flat array of
 * ceil(k / 64) words per run:
 *
 *     bits_[run * words_per_ + (j >> 6)] bit (j & 63)  ==  "source j in run"
 *
 * Total space O(r * ceil(k / w)) words, matching the paper's stated bound. For
 * a pangenome a collapsed run is a consensus shared by most haplotypes, so its
 * bitvector is dense and this representation is near-optimal. (For variant-heavy
 * runs touching few sources, a sparse list would be smaller; see notes.)
 */

#include <cstdint>
#include <vector>
#include <cassert>
#ifdef _MSC_VER
#include <intrin.h>
#endif

namespace msridx {

/// Portable 64-bit popcount.
inline uint32_t popcount64(uint64_t x) {
#ifdef _MSC_VER
    return static_cast<uint32_t>(__popcnt64(x));
#else
    return static_cast<uint32_t>(__builtin_popcountll(x));
#endif
}

/// Portable 64-bit count-trailing-zeros (x must be non-zero).
inline uint32_t ctz64(uint64_t x) {
    assert(x != 0);
#ifdef _MSC_VER
    unsigned long idx;
    _BitScanForward64(&idx, x);
    return static_cast<uint32_t>(idx);
#else
    return static_cast<uint32_t>(__builtin_ctzll(x));
#endif
}

/**
 * @brief Flat per-run source bitvectors, dynamic-width (any k).
 */
class SourceBitvectors {
public:
    SourceBitvectors() = default;

    /// Allocate num_runs bitvectors over a k-symbol source alphabet.
    void init(size_t num_runs, uint32_t k) {
        k_ = k;
        num_runs_ = num_runs;
        words_per_ = (k_ + 63) / 64;
        bits_.assign(num_runs_ * words_per_, 0ULL);
    }

    /// Mark that source j contributes to run.
    void set(size_t run, uint32_t j) {
        assert(run < num_runs_ && j < k_);
        bits_[run * words_per_ + (j >> 6)] |= (1ULL << (j & 63));
    }

    /// Test whether source j contributes to run.
    bool test(size_t run, uint32_t j) const {
        assert(run < num_runs_ && j < k_);
        return (bits_[run * words_per_ + (j >> 6)] >> (j & 63)) & 1ULL;
    }

    /// Number of sources contributing to run.
    uint32_t popcount(size_t run) const {
        assert(run < num_runs_);
        const uint64_t* w = &bits_[run * words_per_];
        uint32_t c = 0;
        for (size_t t = 0; t < words_per_; ++t) c += popcount64(w[t]);
        return c;
    }

    /// Invoke f(j) for each source j contributing to run (ascending order).
    template <class F>
    void for_each(size_t run, F&& f) const {
        assert(run < num_runs_);
        const uint64_t* w = &bits_[run * words_per_];
        for (size_t t = 0; t < words_per_; ++t) {
            uint64_t x = w[t];
            while (x) {
                uint32_t b = ctz64(x);
                f(static_cast<uint32_t>(t * 64 + b));
                x &= (x - 1);
            }
        }
    }

    uint32_t k() const { return k_; }
    size_t num_runs() const { return num_runs_; }
    size_t words_per_run() const { return words_per_; }
    size_t space_bytes() const { return bits_.size() * sizeof(uint64_t); }

private:
    std::vector<uint64_t> bits_;
    uint32_t k_ = 0;
    size_t num_runs_ = 0;
    size_t words_per_ = 0;
};

} // namespace msridx
