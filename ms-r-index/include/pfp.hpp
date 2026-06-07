#pragma once
/**
 * @file pfp.hpp
 * @brief Prefix-Free Parsing (Boucher et al. 2019) front-end for scalable,
 *        repetition-aware construction (toward ISSUES I4 / D2 and Theorem 5.1).
 *
 * PFP parses a text T into a dictionary D of distinct phrases and a parse P (a
 * sequence of phrase ids). On highly repetitive collections (pangenomes) the
 * combined size |D| + |P| is far smaller than |T|, which is what lets BigBWT /
 * PFP build the BWT in space proportional to the parse rather than to T.
 *
 * SCOPE (honest): this module implements the genuine PARSER -- rolling
 * Karp-Rabin hash, trigger windows, overlapping phrases, dictionary, parse --
 * and verifies it by lossless reconstruction of T from (D, P). It also reports
 * the compression of the parse, which is the precondition for efficient
 * construction. The dictionary-only BWT merge (computing the BWT directly from
 * D and P without materializing the suffix array) is the remaining genome-scale
 * step; until then, MsRIndex builds the suffix array with the scalable
 * prefix-doubling routine (suffix_array.hpp).
 *
 * The parse is defined so that consecutive phrases overlap by exactly w
 * characters (each phrase begins and ends on a trigger window), giving the
 * prefix-free property the BWT merge relies on. Both ends are padded with w
 * copies of a 0x00 byte (smaller than every real symbol) so the first and last
 * windows are well-defined; these pads are forced triggers.
 */

#include <cstdint>
#include <string>
#include <vector>
#include <map>
#include <algorithm>
#include <numeric>
#include <utility>
#include <cassert>

namespace msridx {

struct PFPStats {
    uint64_t text_length = 0;   ///< |T|
    uint64_t padded_length = 0; ///< |A| = |T| + 2w
    uint64_t num_phrases = 0;   ///< |P| (parse length, with multiplicity)
    uint64_t dict_size = 0;     ///< |D| (distinct phrases)
    uint64_t dict_total_len = 0;///< sum of phrase lengths in D
    uint32_t w = 0;             ///< window size
    uint32_t p = 0;             ///< trigger modulus

    /// Rough footprint of the PFP representation in bytes (dict chars + parse ids).
    uint64_t pfp_bytes() const {
        return dict_total_len + num_phrases * sizeof(uint32_t);
    }
};

class PFPParser {
public:
    /// Byte used to pad both ends; must not occur in the real text.
    static constexpr char PAD = '\x00';

    /**
     * @brief Parse `text` with window size w and trigger modulus p.
     *        Requires that PAD (0x00) does not occur in text.
     */
    void parse(const std::string& text, uint32_t w = 4, uint32_t p = 20) {
        text_len_ = text.size();
        w_ = w;
        p_ = p;
        for (char c : text) assert(c != PAD && "text must not contain 0x00");

        // Pad both ends so the first/last windows are defined; pads are triggers.
        A_.assign(w_, PAD);
        A_ += text;
        A_.append(w_, PAD);
        const uint64_t n = A_.size();

        // Trigger positions: i = 0, i = n - w, and any i with KR(window) % p == 0.
        std::vector<uint64_t> trig;
        trig.push_back(0);
        if (n >= w_) {
            // Rolling Karp-Rabin over windows of length w.
            const uint64_t M = 1000000007ULL;
            uint64_t base = 256ULL, pw = 1, h = 0;
            for (uint32_t t = 0; t < w_; ++t) {
                h = (h * base + static_cast<uint8_t>(A_[t])) % M;
                if (t + 1 < w_) pw = (pw * base) % M;
            }
            uint64_t last = n - w_;
            for (uint64_t i = 0; ; ++i) {
                if (i != 0 && i < last && (h % p_) == 0) trig.push_back(i);
                if (i == last) break;
                // roll: remove A_[i], add A_[i+w]
                h = (h + M - (static_cast<uint8_t>(A_[i]) * pw) % M) % M;
                h = (h * base + static_cast<uint8_t>(A_[i + w_])) % M;
            }
            if (trig.back() != last) trig.push_back(last);
        }

        // Build overlapping phrases: phrase_j = A[t_j .. t_{j+1}+w-1].
        std::map<std::string, uint32_t> dict;
        std::vector<std::string> distinct;
        parse_.clear();
        phrases_.clear();
        phrase_start_.clear();
        for (size_t j = 0; j + 1 < trig.size(); ++j) {
            uint64_t a = trig[j];
            uint64_t b = trig[j + 1] + w_; // exclusive end
            std::string phrase = A_.substr(a, b - a);
            phrases_.push_back(phrase);
            phrase_start_.push_back(a); // start of occurrence j in A coordinates
        }

        // Assign ids by sorted dictionary order (stable, reproducible).
        std::vector<std::string> uniq(phrases_.begin(), phrases_.end());
        std::sort(uniq.begin(), uniq.end());
        uniq.erase(std::unique(uniq.begin(), uniq.end()), uniq.end());
        for (uint32_t id = 0; id < uniq.size(); ++id) dict[uniq[id]] = id;
        dictionary_ = std::move(uniq);
        for (const auto& ph : phrases_) parse_.push_back(dict[ph]);
    }

    /**
     * @brief Reconstruct T from (dictionary, parse). Consecutive phrases overlap
     *        by w, so each phrase after the first contributes only its tail.
     *        Used to verify the parse is lossless.
     */
    std::string reconstruct() const {
        if (parse_.empty()) return std::string();
        std::string A = dictionary_[parse_[0]];
        for (size_t j = 1; j < parse_.size(); ++j) {
            const std::string& ph = dictionary_[parse_[j]];
            A += ph.substr(w_); // drop overlapping prefix
        }
        // Strip the w pads from both ends.
        if (A.size() < 2ULL * w_) return std::string();
        return A.substr(w_, A.size() - 2ULL * w_);
    }

    const std::vector<std::string>& dictionary() const { return dictionary_; }
    const std::vector<uint32_t>& parse() const { return parse_; }
    const std::string& padded_text() const { return A_; }
    const std::vector<uint64_t>& phrase_starts() const { return phrase_start_; }
    uint32_t window() const { return w_; }

    PFPStats stats() const {
        PFPStats s;
        s.text_length = text_len_;
        s.padded_length = A_.size();
        s.num_phrases = parse_.size();
        s.dict_size = dictionary_.size();
        s.dict_total_len = 0;
        for (const auto& d : dictionary_) s.dict_total_len += d.size();
        s.w = w_;
        s.p = p_;
        return s;
    }

private:
    std::string A_;                          ///< padded text
    std::vector<std::string> phrases_;       ///< phrases in text order (with dup)
    std::vector<std::string> dictionary_;    ///< distinct phrases, sorted
    std::vector<uint32_t> parse_;            ///< phrase ids in text order
    std::vector<uint64_t> phrase_start_;     ///< A-coordinate start of each occurrence
    uint64_t text_len_ = 0;
    uint32_t w_ = 4;
    uint32_t p_ = 20;
};

// ============================================================
// Dictionary-only SA/BWT construction (the PFP merge)
// ============================================================

/// Prefix-doubling suffix array of an integer sequence, implicit smallest
/// terminator (a suffix that is a prefix of another sorts smaller).
inline std::vector<uint32_t> pfp_int_sa(const std::vector<uint32_t>& s) {
    int64_t n = static_cast<int64_t>(s.size());
    std::vector<uint32_t> sa(n);
    if (n == 0) return sa;
    std::iota(sa.begin(), sa.end(), 0u);
    if (n == 1) return sa;
    std::vector<int64_t> rank(n), tmp(n);
    for (int64_t i = 0; i < n; ++i) rank[i] = s[i];
    for (int64_t k = 1; ; k <<= 1) {
        auto key2 = [&](uint32_t i) -> int64_t {
            return (static_cast<int64_t>(i) + k < n) ? rank[i + k] : -1;
        };
        auto cmp = [&](uint32_t a, uint32_t b) {
            if (rank[a] != rank[b]) return rank[a] < rank[b];
            return key2(a) < key2(b);
        };
        std::sort(sa.begin(), sa.end(), cmp);
        tmp[sa[0]] = 0;
        for (int64_t i = 1; i < n; ++i)
            tmp[sa[i]] = tmp[sa[i - 1]] + (cmp(sa[i - 1], sa[i]) ? 1 : 0);
        for (int64_t i = 0; i < n; ++i) rank[i] = tmp[i];
        if (rank[sa[n - 1]] == n - 1) break;
        if (k >= n) break;
    }
    return sa;
}

/**
 * @brief Build the suffix array of T via the PFP merge: sort only the dictionary
 *        suffixes (length > w) and the parse, never the N full-text suffixes.
 *
 * Correctness rests on the prefix-free property: every dictionary suffix of
 * length > w ends with a trigger window that occurs only at phrase boundaries,
 * so these suffixes are mutually prefix-free and sort by their string alone;
 * occurrences sharing an identical suffix string are ordered by the following
 * parse context (the suffix array of the parse, since phrase ids are ranked by
 * phrase lexicographic order). The result is verified byte-for-byte against
 * build_suffix_array(T).
 *
 * @return SA(T), the suffix array of the original (unpadded) text T.
 */
inline std::vector<uint64_t> pfp_build_sa(const std::string& T,
                                          uint32_t w = 4, uint32_t p = 20) {
    PFPParser parser;
    parser.parse(T, w, p);
    const std::string& A = parser.padded_text();
    const std::vector<uint32_t>& P = parser.parse();
    const std::vector<std::string>& D = parser.dictionary();
    const std::vector<uint64_t>& tstart = parser.phrase_starts();
    const uint64_t n = A.size();
    const uint32_t W = parser.window();
    const uint64_t m = P.size();

    std::vector<uint64_t> saT;
    if (m == 0) return saT;

    // (1) Parse-suffix ranks: isaP[j] = rank of P[j..]; position m = empty
    //     (smallest), so the continuation after the last phrase sorts first.
    std::vector<uint32_t> saP = pfp_int_sa(P);
    std::vector<int64_t> isaP(m + 1);
    isaP[m] = -1;
    for (uint32_t r = 0; r < saP.size(); ++r) isaP[saP[r]] = static_cast<int64_t>(r);

    // (2) Occurrences of each phrase id in the parse.
    std::vector<std::vector<uint32_t>> occ(D.size());
    for (uint32_t j = 0; j < m; ++j) occ[P[j]].push_back(j);

    // (3) Dictionary suffixes (id, o) with |d_id[o..]| > w.
    std::vector<std::pair<uint32_t, uint32_t>> entries;
    for (uint32_t id = 0; id < D.size(); ++id) {
        int64_t L = static_cast<int64_t>(D[id].size());
        for (int64_t o = 0; o + static_cast<int64_t>(W) < L; ++o)
            entries.emplace_back(id, static_cast<uint32_t>(o));
    }
    auto alpha_less = [&](const std::pair<uint32_t, uint32_t>& x,
                          const std::pair<uint32_t, uint32_t>& y) {
        const std::string& a = D[x.first];
        const std::string& b = D[y.first];
        return std::lexicographical_compare(a.begin() + x.second, a.end(),
                                            b.begin() + y.second, b.end());
    };
    std::sort(entries.begin(), entries.end(), alpha_less);
    auto alpha_eq = [&](const std::pair<uint32_t, uint32_t>& x,
                        const std::pair<uint32_t, uint32_t>& y) {
        const std::string& a = D[x.first];
        const std::string& b = D[y.first];
        return (a.size() - x.second) == (b.size() - y.second) &&
               std::equal(a.begin() + x.second, a.end(), b.begin() + y.second);
    };

    // (4) Emit positions in suffix order; within an equal-suffix group, order
    //     occurrences by the following parse context.
    std::vector<uint64_t> out;
    out.reserve(n);
    size_t i = 0;
    while (i < entries.size()) {
        size_t g1 = i + 1;
        while (g1 < entries.size() && alpha_eq(entries[i], entries[g1])) ++g1;
        std::vector<std::pair<int64_t, uint64_t>> grp;
        for (size_t e = i; e < g1; ++e) {
            uint32_t id = entries[e].first, o = entries[e].second;
            for (uint32_t j : occ[id])
                grp.emplace_back(isaP[j + 1], tstart[j] + o);
        }
        std::sort(grp.begin(), grp.end());
        for (auto& pr : grp) out.push_back(pr.second);
        i = g1;
    }

    // (5) Restrict to the original-T region A[w .. n-w) and shift to T coords.
    saT.reserve(T.size());
    for (uint64_t pos : out)
        if (pos >= W && pos < n - W) saT.push_back(pos - W);
    return saT;
}

} // namespace msridx
