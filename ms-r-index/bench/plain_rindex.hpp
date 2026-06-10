#pragma once

/**
 * @file plain_rindex.hpp
 * @brief A self-contained, run-length r-index baseline (Gagie--Navarro--Prezza
 *        style) over the concatenation, for an apples-to-apples comparison
 *        against the ms-r-index on identical data.
 *
 * This is the standard competitor the paper compares to analytically: an index
 * of O(r_concat) words supporting count by backward search with run-based rank
 * (O(log r) per step). It reuses the validated suffix_array.hpp builder; rank is
 * computed from the run structure of the concatenation BWT. Count is verified
 * 3-way (baseline == ms-r-index == naive) in compare_baseline.cpp.
 *
 * Scope: count + space. (Locate adds SA samples + phi exactly as in the
 * ms-r-index and is benchmarked there; here we isolate the count/space axes,
 * which are the cleanest competitor metrics.)
 */

#include "../include/suffix_array.hpp"

#include <string>
#include <vector>
#include <cstdint>
#include <array>
#include <algorithm>

namespace msridx {

class PlainRIndex {
public:
    void build(const std::string& text) {
        n_ = text.size();
        std::vector<uint64_t> sa = build_suffix_array(text);

        // BWT[i] = text[(SA[i]-1+n) mod n]
        std::string bwt(n_, 0);
        for (uint64_t i = 0; i < n_; ++i) {
            uint64_t j = (sa[i] == 0) ? (n_ - 1) : (sa[i] - 1);
            bwt[i] = text[j];
        }

        // Distinct alphabet (compacted) + C-array.
        std::array<uint64_t, 256> freq{};
        for (uint64_t i = 0; i < n_; ++i) freq[(uint8_t)bwt[i]]++;
        alpha_.clear();
        for (int c = 0; c < 256; ++c) if (freq[c]) alpha_.push_back((uint8_t)c);
        idx_of_.fill(255);
        for (size_t a = 0; a < alpha_.size(); ++a) idx_of_[alpha_[a]] = (uint8_t)a;
        const size_t S = alpha_.size();
        C_.assign(256, 0);
        uint64_t acc = 0;
        for (uint8_t c : alpha_) { C_[c] = acc; acc += freq[c]; }

        // Run-length encode the BWT; store, per run, the cumulative per-symbol
        // counts BEFORE the run starts (O(r * sigma) words).
        run_start_.clear();
        run_char_.clear();
        cum_.clear();
        std::vector<uint64_t> running(S, 0);
        for (uint64_t i = 0; i < n_; ++i) {
            if (i == 0 || bwt[i] != bwt[i - 1]) {
                run_start_.push_back(i);
                run_char_.push_back((uint8_t)bwt[i]);
                cum_.insert(cum_.end(), running.begin(), running.end());  // snapshot
            }
            running[idx_of_[(uint8_t)bwt[i]]]++;
        }
        r_ = run_start_.size();
    }

    uint64_t num_runs() const { return r_; }
    uint64_t length() const { return n_; }

    /// O(r * sigma) words for the run structure (+ O(sigma) C-array).
    uint64_t space_words() const {
        return run_start_.size() + run_char_.size()
             + cum_.size() + C_.size() / 8;
    }

    /// rank_c(i) = number of occurrences of c in BWT[0..i-1].
    uint64_t rank(uint8_t c, uint64_t i) const {
        if (i == 0) return 0;
        uint8_t a = idx_of_[c];
        if (a == 255) return 0;  // c not in BWT
        const size_t S = alpha_.size();
        // last run whose start <= i-1
        uint64_t lo = 0, hi = r_;  // find first run_start > i-1
        while (lo < hi) {
            uint64_t mid = (lo + hi) / 2;
            if (run_start_[mid] <= i - 1) lo = mid + 1; else hi = mid;
        }
        uint64_t ri = lo - 1;
        uint64_t base = cum_[ri * S + a];
        if (run_char_[ri] == c) base += (i - run_start_[ri]);
        return base;
    }

    uint64_t count(const std::string& pattern) const {
        if (pattern.empty() || n_ == 0) return 0;
        uint64_t sp = 0, ep = n_ - 1;
        for (int i = (int)pattern.size() - 1; i >= 0; --i) {
            uint8_t c = (uint8_t)pattern[i];
            if (idx_of_[c] == 255) return 0;
            sp = C_[c] + rank(c, sp);
            ep = C_[c] + rank(c, ep + 1) - 1;
            if (sp > ep) return 0;
        }
        return ep - sp + 1;
    }

private:
    uint64_t n_ = 0, r_ = 0;
    std::vector<uint8_t> alpha_;
    std::array<uint8_t, 256> idx_of_{};
    std::vector<uint64_t> C_;
    std::vector<uint64_t> run_start_;
    std::vector<uint8_t> run_char_;
    std::vector<uint64_t> cum_;  // r * sigma, row-major: cum_[run*S + a]
};

}  // namespace msridx
