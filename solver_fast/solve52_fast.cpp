// Exhaustive 4x4 grid search for A(52,14,8), with 256-bit local masks.
// Only the C22 branch is required for the proof.
// Build with assertions enabled. Use a fresh out/ for a complete run.
// The log lock covers all access to the shared core stream, including flush.

#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <mutex>
#include <set>
#include <string>
#include <vector>
#include <omp.h>

static inline int popcnt64(uint64_t x) { return __builtin_popcountll(x); }
static inline int ctz64(uint64_t x) { return __builtin_ctzll(x); }

struct Mask256 {
    uint64_t w0, w1, w2, w3;
    Mask256() : w0(0), w1(0), w2(0), w3(0) {}
    Mask256(uint64_t a, uint64_t b, uint64_t c, uint64_t d) : w0(a), w1(b), w2(c), w3(d) {}
    inline bool any() const { return (w0 | w1 | w2 | w3) != 0; }
    inline int count() const { return popcnt64(w0) + popcnt64(w1) + popcnt64(w2) + popcnt64(w3); }
    inline Mask256 operator&(const Mask256& o) const {
        return Mask256(w0 & o.w0, w1 & o.w1, w2 & o.w2, w3 & o.w3);
    }
    inline void flip(int i) {
        if (i < 64) w0 ^= (1ULL << i);
        else if (i < 128) w1 ^= (1ULL << (i - 64));
        else if (i < 192) w2 ^= (1ULL << (i - 128));
        else w3 ^= (1ULL << (i - 192));
    }
    inline int pop_lsb() {
        if (w0) { int b = ctz64(w0); w0 &= w0 - 1; return b; }
        if (w1) { int b = ctz64(w1); w1 &= w1 - 1; return 64 + b; }
        if (w2) { int b = ctz64(w2); w2 &= w2 - 1; return 128 + b; }
        int b = ctz64(w3); w3 &= w3 - 1; return 192 + b;
    }
    static inline Mask256 prefix(int n) {
        if (n <= 0) return Mask256(0, 0, 0, 0);
        if (n < 64) return Mask256((1ULL << n) - 1ULL, 0, 0, 0);
        if (n == 64) return Mask256(~0ULL, 0, 0, 0);
        if (n < 128) return Mask256(~0ULL, (1ULL << (n - 64)) - 1ULL, 0, 0);
        if (n == 128) return Mask256(~0ULL, ~0ULL, 0, 0);
        if (n < 192) return Mask256(~0ULL, ~0ULL, (1ULL << (n - 128)) - 1ULL, 0);
        if (n == 192) return Mask256(~0ULL, ~0ULL, ~0ULL, 0);
        if (n < 256) return Mask256(~0ULL, ~0ULL, ~0ULL, (1ULL << (n - 192)) - 1ULL);
        return Mask256(~0ULL, ~0ULL, ~0ULL, ~0ULL);
    }
    static inline Mask256 suffix_gt(int idx) {
        int s = idx + 1;
        if (s < 64) return Mask256(~((1ULL << s) - 1ULL), ~0ULL, ~0ULL, ~0ULL);
        if (s < 128) return Mask256(0, ~((1ULL << (s - 64)) - 1ULL), ~0ULL, ~0ULL);
        if (s < 192) return Mask256(0, 0, ~((1ULL << (s - 128)) - 1ULL), ~0ULL);
        if (s < 256) return Mask256(0, 0, 0, ~((1ULL << (s - 192)) - 1ULL));
        return Mask256(0, 0, 0, 0);
    }
};

struct Matching {
    uint16_t gm;
    uint8_t rm, cm, k;
};

static std::vector<uint64_t> g_all_rows;
static std::vector<Matching> g_matchings;
static std::vector<std::array<int, 4>> g_canon4;
static std::vector<std::array<uint64_t, 4>> g_c1_rows;
static std::mutex g_log_mtx;
static std::ofstream g_cores_ofs;

static void generate_all_full_rows() {
    g_all_rows.clear();
    g_all_rows.reserve(40272);
    uint64_t H_mask[4] = {0}, V_mask[4] = {0};
    for (int r = 0; r < 4; r++) {
        for (int c = 0; c < 4; c++) H_mask[r] |= (1ULL << (4 * r + c));
        for (int t = 0; t < 3; t++) H_mask[r] |= (1ULL << (16 + 3 * r + t));
    }
    for (int c = 0; c < 4; c++) {
        for (int r = 0; r < 4; r++) V_mask[c] |= (1ULL << (4 * r + c));
        for (int t = 0; t < 3; t++) V_mask[c] |= (1ULL << (28 + 3 * c + t));
    }
    for (int k = 1; k <= 4; k++) {
        for (int rmask = 0; rmask < 16; rmask++) {
            if (__builtin_popcount(rmask) != k) continue;
            int r_sel[4], r_rem[4], nr = 0, nrr = 0;
            for (int r = 0; r < 4; r++) { if ((rmask >> r) & 1) r_sel[nr++] = r; else r_rem[nrr++] = r; }
            for (int cmask = 0; cmask < 16; cmask++) {
                if (__builtin_popcount(cmask) != k) continue;
                int c_sel[4], c_rem[4], nc = 0, ncr = 0;
                for (int c = 0; c < 4; c++) { if ((cmask >> c) & 1) c_sel[nc++] = c; else c_rem[ncr++] = c; }
                int perm[4];
                for (int i = 0; i < k; i++) perm[i] = c_sel[i];
                do {
                    uint64_t gm = 0;
                    for (int i = 0; i < k; i++) gm |= (1ULL << (4 * r_sel[i] + perm[i]));
                    int n_h = 1;
                    for (int i = 0; i < 4 - k; i++) n_h *= 3;
                    for (int hc = 0; hc < n_h; hc++) {
                        uint64_t hm = gm;
                        int tmp = hc;
                        for (int i = 0; i < 4 - k; i++) { hm |= (1ULL << (16 + 3 * r_rem[i] + (tmp % 3))); tmp /= 3; }
                        for (int vc = 0; vc < n_h; vc++) {
                            uint64_t vm = hm;
                            int tmp2 = vc;
                            for (int i = 0; i < 4 - k; i++) { vm |= (1ULL << (28 + 3 * c_rem[i] + (tmp2 % 3))); tmp2 /= 3; }
                            for (int umask = 0; umask < 16; umask++) {
                                if (__builtin_popcount(umask) != k - 1) continue;
                                g_all_rows.push_back(vm | (uint64_t(umask) << 40));
                            }
                        }
                    }
                } while (std::next_permutation(perm, perm + k));
            }
        }
    }
    std::sort(g_all_rows.begin(), g_all_rows.end());
    g_all_rows.erase(std::unique(g_all_rows.begin(), g_all_rows.end()), g_all_rows.end());
    assert(g_all_rows.size() == 40272);
    for (uint64_t R : g_all_rows) {
        assert(popcnt64(R) == 7);
        for (int r = 0; r < 4; r++) assert(popcnt64(R & H_mask[r]) == 1);
        for (int c = 0; c < 4; c++) assert(popcnt64(R & V_mask[c]) == 1);
    }
}

static void generate_canonical_class1() {
    g_matchings.clear();
    std::map<uint16_t, int> m_to_id;
    for (int k = 1; k <= 4; k++) {
        for (int rmask = 0; rmask < 16; rmask++) {
            if (__builtin_popcount(rmask) != k) continue;
            int r_sel[4], nr = 0;
            for (int r = 0; r < 4; r++) if ((rmask >> r) & 1) r_sel[nr++] = r;
            for (int cmask = 0; cmask < 16; cmask++) {
                if (__builtin_popcount(cmask) != k) continue;
                int c_sel[4], nc = 0;
                for (int c = 0; c < 4; c++) if ((cmask >> c) & 1) c_sel[nc++] = c;
                int perm[4];
                for (int i = 0; i < k; i++) perm[i] = c_sel[i];
                do {
                    uint16_t gm = 0;
                    for (int i = 0; i < k; i++) gm |= (1U << (4 * r_sel[i] + perm[i]));
                    int id = (int)g_matchings.size();
                    m_to_id[gm] = id;
                    g_matchings.push_back({gm, (uint8_t)rmask, (uint8_t)cmask, (uint8_t)k});
                } while (std::next_permutation(perm, perm + k));
            }
        }
    }
    assert(g_matchings.size() == 208);

    std::vector<std::array<uint8_t, 208>> sym_table;
    sym_table.reserve(1152);
    int pr[4] = {0, 1, 2, 3};
    do {
        int pc[4] = {0, 1, 2, 3};
        do {
            for (int tr = 0; tr < 2; tr++) {
                uint16_t bmap[16];
                for (int r = 0; r < 4; r++)
                    for (int c = 0; c < 4; c++)
                        bmap[4 * r + c] = (uint16_t)(1U << (4 * (tr ? pc[c] : pr[r]) + (tr ? pr[r] : pc[c])));
                std::array<uint8_t, 208> st;
                for (int i = 0; i < 208; i++) {
                    uint16_t gm = g_matchings[i].gm, out = 0;
                    while (gm) { int b = __builtin_ctz(gm); gm &= gm - 1; out |= bmap[b]; }
                    st[i] = (uint8_t)m_to_id[out];
                }
                sym_table.push_back(st);
            }
        } while (std::next_permutation(pc, pc + 4));
    } while (std::next_permutation(pr, pr + 4));
    assert(sym_table.size() == 1152);

    int canon_M0[5];
    canon_M0[1] = m_to_id[1 << 0];
    canon_M0[2] = m_to_id[(1 << 0) | (1 << 5)];
    canon_M0[3] = m_to_id[(1 << 0) | (1 << 5) | (1 << 10)];
    canon_M0[4] = m_to_id[(1 << 0) | (1 << 5) | (1 << 10) | (1 << 15)];

    std::vector<int> by_k[5];
    for (int i = 0; i < 208; i++) by_k[g_matchings[i].k].push_back(i);

    std::set<std::array<int, 4>> canon_set;
    for (int k0 = 1; k0 <= 4; k0++) {
        int i0 = canon_M0[k0];
        uint16_t gm0 = g_matchings[i0].gm;
        uint8_t rm0 = g_matchings[i0].rm, cm0 = g_matchings[i0].cm;
        for (int k1 = 1; k1 <= std::min(k0, 6 - k0); k1++) {
            for (int i1 : by_k[k1]) {
                uint16_t gm1 = g_matchings[i1].gm;
                if (gm0 & gm1) continue;
                uint16_t gm01 = gm0 | gm1;
                uint8_t rm01 = rm0 | g_matchings[i1].rm, cm01 = cm0 | g_matchings[i1].cm;
                for (int k2 = 1; k2 <= std::min(k1, 7 - k0 - k1); k2++) {
                    for (int i2 : by_k[k2]) {
                        if (k2 == k1 && i2 <= i1) continue;
                        uint16_t gm2 = g_matchings[i2].gm;
                        if (gm01 & gm2) continue;
                        uint16_t gm012 = gm01 | gm2;
                        uint8_t rm012 = rm01 | g_matchings[i2].rm, cm012 = cm01 | g_matchings[i2].cm;
                        int k3_min = std::max({1, __builtin_popcount(15 ^ rm012), __builtin_popcount(15 ^ cm012)});
                        int k3_max = std::min(k2, 8 - k0 - k1 - k2);
                        for (int k3 = k3_min; k3 <= k3_max; k3++) {
                            for (int i3 : by_k[k3]) {
                                if (k3 == k2 && i3 <= i2) continue;
                                uint16_t gm3 = g_matchings[i3].gm;
                                if (gm012 & gm3) continue;
                                if ((rm012 | g_matchings[i3].rm) != 15 || (cm012 | g_matchings[i3].cm) != 15) continue;
                                std::array<int, 4> best = {999, 999, 999, 999};
                                for (const auto& st : sym_table) {
                                    std::array<int, 4> t = {st[i0], st[i1], st[i2], st[i3]};
                                    std::sort(t.begin(), t.end());
                                    if (t < best) best = t;
                                }
                                canon_set.insert(best);
                            }
                        }
                    }
                }
            }
        }
    }
    g_canon4.assign(canon_set.begin(), canon_set.end());
    assert(g_canon4.size() == 1270);

    long long sum_orbits = 0;
    for (const auto& tup : g_canon4) {
        std::set<std::array<int, 4>> orb;
        for (const auto& st : sym_table) {
            std::array<int, 4> t = {st[tup[0]], st[tup[1]], st[tup[2]], st[tup[3]]};
            std::sort(t.begin(), t.end());
            orb.insert(t);
        }
        assert(*orb.begin() == tup);
        sum_orbits += (long long)orb.size();
    }
    assert(sum_orbits == 1276986LL);

    g_c1_rows.resize(1270);
    for (int idx = 0; idx < 1270; idx++) {
        int hu[4] = {0}, vu[4] = {0}, uu = 0;
        for (int t = 0; t < 4; t++) {
            const Matching& M = g_matchings[g_canon4[idx][t]];
            uint64_t R = M.gm;
            for (int r = 0; r < 4; r++) if (!((M.rm >> r) & 1)) R |= (1ULL << (16 + 3 * r + hu[r]++));
            for (int c = 0; c < 4; c++) if (!((M.cm >> c) & 1)) R |= (1ULL << (28 + 3 * c + vu[c]++));
            for (int q = 0; q < M.k - 1; q++) R |= (1ULL << (40 + uu++));
            assert(popcnt64(R) == 7);
            g_c1_rows[idx][t] = R;
        }
    }
}

static void log_core(const std::string& tag, const std::vector<std::vector<uint64_t>>& cls,
                     std::set<std::vector<std::vector<uint64_t>>>& seen_local) {
    std::lock_guard<std::mutex> lk(g_log_mtx);
    if (!g_cores_ofs.is_open()) return;
    auto key = cls;
    for (auto& c : key) std::sort(c.begin(), c.end());
    std::sort(key.begin(), key.end());
    if (!seen_local.insert(key).second) return;
    g_cores_ofs << tag;
    for (const auto& c : cls) {
        g_cores_ofs << " |";
        for (uint64_t r : c) g_cores_ofs << " " << std::hex << r;
    }
    g_cores_ofs << std::dec << "\n";
}

static bool verify_and_save_28(const std::vector<std::vector<uint64_t>>& classes, const std::string& tag) {
    std::vector<uint64_t> blks;
    uint64_t B = 0;
    for (int i = 44; i < 52; i++) B |= (1ULL << i);
    blks.push_back(B);
    for (int r = 0; r < 4; r++) {
        uint64_t m = (1ULL << 44);
        for (int c = 0; c < 4; c++) m |= (1ULL << (4 * r + c));
        for (int t = 0; t < 3; t++) m |= (1ULL << (16 + 3 * r + t));
        blks.push_back(m);
    }
    for (int c = 0; c < 4; c++) {
        uint64_t m = (1ULL << 45);
        for (int r = 0; r < 4; r++) m |= (1ULL << (4 * r + c));
        for (int t = 0; t < 3; t++) m |= (1ULL << (28 + 3 * c + t));
        blks.push_back(m);
    }
    for (int ci = 0; ci < 6; ci++)
        for (uint64_t R : classes[ci]) blks.push_back(R | (1ULL << (46 + ci)));
    if (blks.size() != 28) return false;
    for (size_t i = 0; i < 28; i++) {
        if (popcnt64(blks[i]) != 8) return false;
        for (size_t j = i + 1; j < 28; j++)
            if (popcnt64(blks[i] & blks[j]) > 1) return false;
    }
    std::lock_guard<std::mutex> lk(g_log_mtx);
    std::ofstream ofs("out/FOUND_28_" + tag + ".json");
    ofs << "{\n  \"n\": 52, \"w\": 8, \"b\": 28, \"tag\": \"" << tag << "\", \"blocks\": [\n";
    for (size_t i = 0; i < 28; i++) {
        ofs << "    [";
        bool first = true;
        for (int p = 0; p < 52; p++) {
            if ((blks[i] >> p) & 1ULL) { if (!first) ofs << ", "; ofs << p; first = false; }
        }
        ofs << "]" << (i + 1 < 28 ? "," : "") << "\n";
    }
    ofs << "  ]\n}\n";
    std::cout << "!!! VERIFIED 28-BLOCK PACKING FOUND (" << tag << ") !!!\n" << std::flush;
    return true;
}

static std::vector<uint64_t> find_restore_candidates(
    const std::vector<uint64_t>& same_class,
    const std::vector<uint64_t>& other_rows) {
    uint64_t forb = 0;
    for (uint64_t r : same_class) forb |= r;
    std::vector<uint64_t> cands;
    for (uint64_t R : g_all_rows) {
        if (R & forb) continue;
        bool ok = true;
        for (uint64_t o : other_rows) if (popcnt64(R & o) > 1) { ok = false; break; }
        if (ok) cands.push_back(R);
    }
    return cands;
}

static int test_restore_1(const std::vector<std::vector<uint64_t>>& classes, const std::vector<int>& targets, const std::string& tag) {
    int found = 0;
    for (int t : targets) {
        std::vector<uint64_t> others;
        for (int ci = 0; ci < 6; ci++) if (ci != t) for (uint64_t r : classes[ci]) others.push_back(r);
        for (uint64_t s : find_restore_candidates(classes[t], others)) {
            auto full = classes; full[t].push_back(s);
            if (verify_and_save_28(full, tag + "_r1_c" + std::to_string(t))) found++;
        }
    }
    return found;
}

static int test_restore_2_split(const std::vector<std::vector<uint64_t>>& classes, const std::string& tag) {
    std::vector<uint64_t> oth4, oth5;
    for (int ci = 0; ci < 6; ci++) for (uint64_t r : classes[ci]) { if (ci != 4) oth4.push_back(r); if (ci != 5) oth5.push_back(r); }
    auto c4 = find_restore_candidates(classes[4], oth4);
    if (c4.empty()) return 0;
    auto c5 = find_restore_candidates(classes[5], oth5);
    if (c5.empty()) return 0;
    int found = 0;
    for (uint64_t s1 : c4) for (uint64_t s2 : c5) if (popcnt64(s1 & s2) <= 1) {
        auto full = classes; full[4].push_back(s1); full[5].push_back(s2);
        if (verify_and_save_28(full, tag + "_r2split")) found++;
    }
    return found;
}

static int test_restore_2_same(const std::vector<std::vector<uint64_t>>& classes, const std::string& tag) {
    std::vector<uint64_t> oth5;
    for (int ci = 0; ci < 5; ci++) for (uint64_t r : classes[ci]) oth5.push_back(r);
    auto c5 = find_restore_candidates(classes[5], oth5);
    if (c5.size() < 2) return 0;
    int found = 0;
    for (size_t i = 0; i < c5.size(); i++) for (size_t j = i + 1; j < c5.size(); j++) if ((c5[i] & c5[j]) == 0) {
        auto full = classes; full[5].push_back(c5[i]); full[5].push_back(c5[j]);
        if (verify_and_save_28(full, tag + "_r2same")) found++;
    }
    return found;
}

struct RepStats {
    int rep_id;
    int compat_n;
    long long patA_c2, patA_hits10, patA_hits11;
    long long patBC_c2, patBC_c3, patBC_c4, patBC_hits13_22, patBC_hits13_31, patBC_hits14;
    long long found28;
    int max_remA, max_remBC;
    double secs;
};

static RepStats solve_rep(int rep_id, const std::array<uint64_t, 4>& c1) {
    auto t0 = std::chrono::steady_clock::now();
    RepStats st{};
    st.rep_id = rep_id;

    std::vector<uint64_t> compat;
    compat.reserve(1200);
    uint64_t r0 = c1[0], r1 = c1[1], r2 = c1[2], r3 = c1[3];
    for (uint64_t R : g_all_rows) {
        if (popcnt64(R & r0) == 1 && popcnt64(R & r1) == 1 &&
            popcnt64(R & r2) == 1 && popcnt64(R & r3) == 1) compat.push_back(R);
    }
    const int m = (int)compat.size();
    st.compat_n = m;
    const int W = (m + 63) >> 6;
    assert(W <= 32);

    // Compact byte adjacency matrix (m*m bytes) + bitsets
    std::vector<uint8_t> adj((size_t)m * m, 0);
    std::vector<uint64_t> disj((size_t)m * W, 0ULL);
    std::vector<uint64_t> meet1((size_t)m * W, 0ULL);
    for (int i = 0; i < m; i++) {
        uint64_t ri = compat[i];
        uint8_t* ai = &adj[(size_t)i * m];
        uint64_t* di = &disj[(size_t)i * W];
        uint64_t* mi = &meet1[(size_t)i * W];
        for (int j = i + 1; j < m; j++) {
            int k = popcnt64(ri & compat[j]);
            if (k == 0) {
                ai[j] = 1; adj[(size_t)j * m + i] = 1;
                di[j >> 6] |= (1ULL << (j & 63));
                disj[(size_t)j * W + (i >> 6)] |= (1ULL << (i & 63));
            } else if (k == 1) {
                ai[j] = 2; adj[(size_t)j * m + i] = 2;
                mi[j >> 6] |= (1ULL << (j & 63));
                meet1[(size_t)j * W + (i >> 6)] |= (1ULL << (i & 63));
            }
        }
    }

    std::vector<uint64_t> c1_vec = {r0, r1, r2, r3};
    std::string tag_base = "rep" + std::to_string(rep_id);
    std::set<std::vector<std::vector<uint64_t>>> seen_cores_local;

    // =========================================================================
    // PATTERN A (Branchless Mask256! Hard-asserts cnt <= 256)
    // =========================================================================
    {
        int rem_idx[256];
        Mask256 ld[256], lm[256];
        uint64_t m_ij[32], m_ijk[32];
        for (int i = 0; i < m; i++) {
            const uint64_t* di = &disj[(size_t)i * W];
            const uint64_t* mi = &meet1[(size_t)i * W];
            int wi0 = i >> 6;
            uint64_t mask_after_i = ((i & 63) < 63) ? ~((1ULL << ((i & 63) + 1)) - 1ULL) : 0ULL;
            for (int wj = wi0; wj < W; wj++) {
                uint64_t bj = di[wj];
                if (wj == wi0) bj &= mask_after_i;
                while (bj) {
                    int j = (wj << 6) + ctz64(bj); bj &= bj - 1;
                    const uint64_t* dj = &disj[(size_t)j * W];
                    const uint64_t* mj = &meet1[(size_t)j * W];
                    int cij = 0;
                    for (int w = 0; w < W; w++) { uint64_t v = mi[w] & mj[w]; m_ij[w] = v; cij += popcnt64(v); }
                    if (cij < 10) continue;
                    int wj0 = j >> 6;
                    uint64_t mask_after_j = ((j & 63) < 63) ? ~((1ULL << ((j & 63) + 1)) - 1ULL) : 0ULL;
                    for (int wk = wj0; wk < W; wk++) {
                        uint64_t bk = di[wk] & dj[wk];
                        if (wk == wj0) bk &= mask_after_j;
                        while (bk) {
                            int k = (wk << 6) + ctz64(bk); bk &= bk - 1;
                            const uint64_t* dk = &disj[(size_t)k * W];
                            const uint64_t* mk = &meet1[(size_t)k * W];
                            int cijk = 0;
                            for (int w = 0; w < W; w++) { uint64_t v = m_ij[w] & mk[w]; m_ijk[w] = v; cijk += popcnt64(v); }
                            if (cijk < 10) continue;
                            int wk0 = k >> 6;
                            uint64_t mask_after_k = ((k & 63) < 63) ? ~((1ULL << ((k & 63) + 1)) - 1ULL) : 0ULL;
                            for (int wl = wk0; wl < W; wl++) {
                                uint64_t bl = di[wl] & dj[wl] & dk[wl];
                                if (wl == wk0) bl &= mask_after_k;
                                while (bl) {
                                    int l = (wl << 6) + ctz64(bl); bl &= bl - 1;
                                    st.patA_c2++;
                                    const uint64_t* ml = &meet1[(size_t)l * W];
                                    int cnt = 0;
                                    for (int w = 0; w < W; w++) {
                                        uint64_t bm = m_ijk[w] & ml[w];
                                        while (bm) {
                                            assert(cnt < 256);
                                            rem_idx[cnt++] = (w << 6) + ctz64(bm);
                                            bm &= bm - 1;
                                        }
                                    }
                                    if (cnt > st.max_remA) st.max_remA = cnt;
                                    if (cnt < 10) continue;

                                    // Fast 1-pass meet1 degree count using byte table -> skip immediately if < 10 pass!
                                    int pass7 = 0;
                                    int lim0 = cnt < 64 ? cnt : 64;
                                    int lim1 = cnt < 128 ? cnt : 128;
                                    int lim2 = cnt < 192 ? cnt : 192;
                                    for (int a = 0; a < cnt; a++) {
                                        const uint8_t* row = &adj[(size_t)rem_idx[a] * m];
                                        uint64_t ld0 = 0, ld1 = 0, ld2 = 0, ld3 = 0;
                                        uint64_t lm0 = 0, lm1 = 0, lm2 = 0, lm3 = 0;
                                        for (int b = 0; b < lim0; b++) {
                                            uint8_t t = row[rem_idx[b]]; uint64_t bit = 1ULL << b;
                                            ld0 |= (uint64_t)(-(int64_t)(t == 1)) & bit;
                                            lm0 |= (uint64_t)(-(int64_t)(t == 2)) & bit;
                                        }
                                        for (int b = 64; b < lim1; b++) {
                                            uint8_t t = row[rem_idx[b]]; uint64_t bit = 1ULL << (b - 64);
                                            ld1 |= (uint64_t)(-(int64_t)(t == 1)) & bit;
                                            lm1 |= (uint64_t)(-(int64_t)(t == 2)) & bit;
                                        }
                                        for (int b = 128; b < lim2; b++) {
                                            uint8_t t = row[rem_idx[b]]; uint64_t bit = 1ULL << (b - 128);
                                            ld2 |= (uint64_t)(-(int64_t)(t == 1)) & bit;
                                            lm2 |= (uint64_t)(-(int64_t)(t == 2)) & bit;
                                        }
                                        for (int b = 192; b < cnt; b++) {
                                            uint8_t t = row[rem_idx[b]]; uint64_t bit = 1ULL << (b - 192);
                                            ld3 |= (uint64_t)(-(int64_t)(t == 1)) & bit;
                                            lm3 |= (uint64_t)(-(int64_t)(t == 2)) & bit;
                                        }
                                        ld[a] = Mask256(ld0, ld1, ld2, ld3);
                                        lm[a] = Mask256(lm0, lm1, lm2, lm3);
                                        if (popcnt64(lm0) + popcnt64(lm1) + popcnt64(lm2) + popcnt64(lm3) >= 7) pass7++;
                                    }
                                    if (pass7 < 10) continue;

                                    Mask256 active = Mask256::prefix(cnt);
                                    while (true) {
                                        bool changed = false;
                                        Mask256 tmp = active;
                                        while (tmp.any()) {
                                            int a = tmp.pop_lsb();
                                            if ((lm[a] & active).count() < 7) { active.flip(a); changed = true; }
                                        }
                                        if (!changed) break;
                                    }
                                    if (active.count() < 10) continue;

                                    Mask256 tu = active;
                                    while (tu.any()) {
                                        int u = tu.pop_lsb();
                                        Mask256 m_u = lm[u] & active;
                                        if (m_u.count() < 7) continue;
                                        Mask256 tv = ld[u] & active & Mask256::suffix_gt(u);
                                        while (tv.any()) {
                                            int v = tv.pop_lsb();
                                            Mask256 m_uv = m_u & lm[v];
                                            if (m_uv.count() < 7) continue;
                                            Mask256 tw = tv & ld[v];
                                            while (tw.any()) {
                                                int w3 = tw.pop_lsb();
                                                Mask256 rem1 = m_uv & lm[w3];
                                                if (rem1.count() < 7) continue;
                                                Mask256 ta = rem1;
                                                while (ta.any()) {
                                                    int a = ta.pop_lsb();
                                                    Mask256 m_a = lm[a] & rem1;
                                                    if (m_a.count() < 4) continue;
                                                    Mask256 tb = ld[a] & rem1 & Mask256::suffix_gt(a);
                                                    while (tb.any()) {
                                                        int b = tb.pop_lsb();
                                                        Mask256 m_ab = m_a & lm[b];
                                                        if (m_ab.count() < 4) continue;
                                                        Mask256 tc = tb & ld[b];
                                                        while (tc.any()) {
                                                            int c = tc.pop_lsb();
                                                            Mask256 rem2 = m_ab & lm[c];
                                                            if (rem2.count() < 4) continue;
                                                            Mask256 tp = rem2;
                                                            while (tp.any()) {
                                                                int p = tp.pop_lsb();
                                                                Mask256 tq = ld[p] & rem2 & Mask256::suffix_gt(p);
                                                                while (tq.any()) {
                                                                    int q = tq.pop_lsb();
                                                                    Mask256 rem3 = lm[p] & lm[q] & rem2;
                                                                    if (!rem3.any()) continue;
                                                                    Mask256 tr = rem3;
                                                                    while (tr.any()) {
                                                                        int r = tr.pop_lsb();
                                                                        Mask256 ts = ld[r] & rem3 & Mask256::suffix_gt(r);
                                                                        while (ts.any()) {
                                                                            int s = ts.pop_lsb();
                                                                            st.patA_hits10++;
                                                                            std::vector<std::vector<uint64_t>> cls = {
                                                                                c1_vec, {compat[i], compat[j], compat[k], compat[l]},
                                                                                {compat[rem_idx[u]], compat[rem_idx[v]], compat[rem_idx[w3]]},
                                                                                {compat[rem_idx[a]], compat[rem_idx[b]], compat[rem_idx[c]]},
                                                                                {compat[rem_idx[p]], compat[rem_idx[q]]},
                                                                                {compat[rem_idx[r]], compat[rem_idx[s]]}
                                                                            };
                                                                            log_core(tag_base + "_pA22", cls, seen_cores_local);
                                                                            st.found28 += test_restore_1(cls, {2, 3, 4, 5}, tag_base + "_pA22");
                                                                            Mask256 extA = ld[u] & ld[v] & ld[w3] & active &
                                                                                           lm[a] & lm[b] & lm[c] & lm[p] & lm[q] & lm[r] & lm[s];
                                                                            while (extA.any()) {
                                                                                int z4 = extA.pop_lsb();
                                                                                st.patA_hits11++;
                                                                                auto cls11 = cls; cls11[2].push_back(compat[rem_idx[z4]]);
                                                                                log_core(tag_base + "_pA4322", cls11, seen_cores_local);
                                                                                if (verify_and_save_28(cls11, tag_base + "_pA4322")) st.found28++;
                                                                            }
                                                                        }
                                                                    }
                                                                    Mask256 te = ld[p] & ld[q] & rem2 & Mask256::suffix_gt(q);
                                                                    while (te.any()) {
                                                                        int e3 = te.pop_lsb();
                                                                        Mask256 rem3b = rem3 & lm[e3];
                                                                        Mask256 td1 = rem3b;
                                                                        while (td1.any()) {
                                                                            int d1 = td1.pop_lsb();
                                                                            st.patA_hits10++;
                                                                            std::vector<std::vector<uint64_t>> cls = {
                                                                                c1_vec, {compat[i], compat[j], compat[k], compat[l]},
                                                                                {compat[rem_idx[u]], compat[rem_idx[v]], compat[rem_idx[w3]]},
                                                                                {compat[rem_idx[a]], compat[rem_idx[b]], compat[rem_idx[c]]},
                                                                                {compat[rem_idx[p]], compat[rem_idx[q]], compat[rem_idx[e3]]},
                                                                                {compat[rem_idx[d1]]}
                                                                            };
                                                                            log_core(tag_base + "_pA31", cls, seen_cores_local);
                                                                            st.found28 += test_restore_1(cls, {2, 3, 4, 5}, tag_base + "_pA31");
                                                                            Mask256 td2 = ld[d1] & rem3b & Mask256::suffix_gt(d1);
                                                                            while (td2.any()) {
                                                                                int d2 = td2.pop_lsb();
                                                                                st.patA_hits11++;
                                                                                auto cls11 = cls; cls11[5].push_back(compat[rem_idx[d2]]);
                                                                                log_core(tag_base + "_pA3332", cls11, seen_cores_local);
                                                                                if (verify_and_save_28(cls11, tag_base + "_pA3332")) st.found28++;
                                                                            }
                                                                        }
                                                                    }
                                                                }
                                                            }
                                                        }
                                                    }
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    // =========================================================================
    // PATTERN B + C (Branchless Mask256! Hard-asserts cnt1 <= 256)
    // =========================================================================
    {
        int rem1_idx[256];
        Mask256 ld[256], lm[256];
        uint64_t m_ki[32];
        for (int k = 6; k < m; k++) {
            const uint64_t* dk = &disj[(size_t)k * W];
            const uint64_t* mk = &meet1[(size_t)k * W];
            int wk_max = k >> 6;
            uint64_t k_low = (1ULL << (k & 63)) - 1ULL;
            for (int wi = 0; wi <= wk_max; wi++) {
                uint64_t bi = dk[wi];
                if (wi == wk_max) bi &= k_low;
                while (bi) {
                    int i = (wi << 6) + ctz64(bi); bi &= bi - 1;
                    const uint64_t* di = &disj[(size_t)i * W];
                    const uint64_t* mi = &meet1[(size_t)i * W];
                    int cki = 0;
                    for (int w = 0; w < W; w++) { uint64_t v = mk[w] & mi[w]; m_ki[w] = v; cki += popcnt64(v); }
                    if (cki < 10) continue;
                    uint64_t mask_after_i = ((i & 63) < 63) ? ~((1ULL << ((i & 63) + 1)) - 1ULL) : 0ULL;
                    for (int wj = wi; wj <= wk_max; wj++) {
                        uint64_t bj = dk[wj] & di[wj];
                        if (wj == wi) bj &= mask_after_i;
                        if (wj == wk_max) bj &= k_low;
                        while (bj) {
                            int j = (wj << 6) + ctz64(bj); bj &= bj - 1;
                            st.patBC_c2++;
                            const uint64_t* mj = &meet1[(size_t)j * W];
                            int cnt1 = 0, cnt1_lt_k = 0;
                            for (int w = 0; w < W; w++) {
                                uint64_t bm = m_ki[w] & mj[w];
                                while (bm) {
                                    int idx = (w << 6) + ctz64(bm); bm &= bm - 1;
                                    assert(cnt1 < 256);
                                    rem1_idx[cnt1++] = idx;
                                    if (idx < k) cnt1_lt_k++;
                                }
                            }
                            if (cnt1 > st.max_remBC) st.max_remBC = cnt1;
                            if (cnt1 < 10 || cnt1_lt_k < 6) continue;

                            // Branchless register-accumulated Mask256 construction!
                            int lim0 = cnt1 < 64 ? cnt1 : 64;
                            int lim1 = cnt1 < 128 ? cnt1 : 128;
                            int lim2 = cnt1 < 192 ? cnt1 : 192;
                            for (int a = 0; a < cnt1; a++) {
                                const uint8_t* row = &adj[(size_t)rem1_idx[a] * m];
                                uint64_t ld0 = 0, ld1 = 0, ld2 = 0, ld3 = 0;
                                uint64_t lm0 = 0, lm1 = 0, lm2 = 0, lm3 = 0;
                                for (int b = 0; b < lim0; b++) {
                                    uint8_t t = row[rem1_idx[b]]; uint64_t bit = 1ULL << b;
                                    ld0 |= (uint64_t)(-(int64_t)(t == 1)) & bit;
                                    lm0 |= (uint64_t)(-(int64_t)(t == 2)) & bit;
                                }
                                for (int b = 64; b < lim1; b++) {
                                    uint8_t t = row[rem1_idx[b]]; uint64_t bit = 1ULL << (b - 64);
                                    ld1 |= (uint64_t)(-(int64_t)(t == 1)) & bit;
                                    lm1 |= (uint64_t)(-(int64_t)(t == 2)) & bit;
                                }
                                for (int b = 128; b < lim2; b++) {
                                    uint8_t t = row[rem1_idx[b]]; uint64_t bit = 1ULL << (b - 128);
                                    ld2 |= (uint64_t)(-(int64_t)(t == 1)) & bit;
                                    lm2 |= (uint64_t)(-(int64_t)(t == 2)) & bit;
                                }
                                for (int b = 192; b < cnt1; b++) {
                                    uint8_t t = row[rem1_idx[b]]; uint64_t bit = 1ULL << (b - 192);
                                    ld3 |= (uint64_t)(-(int64_t)(t == 1)) & bit;
                                    lm3 |= (uint64_t)(-(int64_t)(t == 2)) & bit;
                                }
                                ld[a] = Mask256(ld0, ld1, ld2, ld3);
                                lm[a] = Mask256(lm0, lm1, lm2, lm3);
                            }

                            Mask256 active = Mask256::prefix(cnt1);
                            while (true) {
                                bool changed = false;
                                Mask256 tmp = active;
                                while (tmp.any()) {
                                    int a = tmp.pop_lsb();
                                    if ((lm[a] & active).count() < 7) { active.flip(a); changed = true; }
                                }
                                if (!changed) break;
                            }
                            if (active.count() < 10) continue;
                            Mask256 lt_k_mask = Mask256::prefix(cnt1_lt_k) & active;
                            if (lt_k_mask.count() < 6) continue;

                            Mask256 tw3 = lt_k_mask;
                            while (tw3.any()) {
                                int w3 = tw3.pop_lsb();
                                if (w3 < 5) continue;
                                Mask256 below_w3 = Mask256::prefix(w3) & active;
                                Mask256 c3_cands = ld[w3] & below_w3;
                                if (c3_cands.count() < 2) continue;
                                Mask256 m_w3 = lm[w3] & active;
                                if (m_w3.count() < 7) continue;

                                Mask256 tu = c3_cands;
                                while (tu.any()) {
                                    int u = tu.pop_lsb();
                                    Mask256 m_uw3 = m_w3 & lm[u];
                                    if (m_uw3.count() < 7) continue;
                                    Mask256 tv = tu & ld[u];
                                    while (tv.any()) {
                                        int v = tv.pop_lsb();
                                        Mask256 rem2 = m_uw3 & lm[v];
                                        if (rem2.count() < 7) continue;
                                        Mask256 rem2_lt = rem2 & below_w3;
                                        if (rem2_lt.count() < 3) continue;
                                        st.patBC_c3++;

                                        Mask256 ta = rem2_lt;
                                        while (ta.any()) {
                                            int a = ta.pop_lsb();
                                            Mask256 m_a = lm[a] & rem2;
                                            if (m_a.count() < 4) continue;
                                            Mask256 tb = ld[a] & rem2_lt & Mask256::suffix_gt(a);
                                            while (tb.any()) {
                                                int b = tb.pop_lsb();
                                                Mask256 m_ab = m_a & lm[b];
                                                if (m_ab.count() < 4) continue;
                                                Mask256 tc = tb & ld[b];
                                                while (tc.any()) {
                                                    int c = tc.pop_lsb();
                                                    Mask256 rem3 = m_ab & lm[c];
                                                    if (rem3.count() < 4) continue;
                                                    st.patBC_c4++;

                                                    Mask256 tp = rem3;
                                                    while (tp.any()) {
                                                        int p = tp.pop_lsb();
                                                        Mask256 tq = ld[p] & rem3 & Mask256::suffix_gt(p);
                                                        while (tq.any()) {
                                                            int q = tq.pop_lsb();
                                                            Mask256 rem4 = lm[p] & lm[q] & rem3;
                                                            if (!rem4.any()) continue;

                                                            Mask256 tr = rem4 & Mask256::suffix_gt(p);
                                                            while (tr.any()) {
                                                                int r = tr.pop_lsb();
                                                                Mask256 ts = ld[r] & rem4 & Mask256::suffix_gt(r);
                                                                while (ts.any()) {
                                                                    int s = ts.pop_lsb();
                                                                    st.patBC_hits13_22++;
                                                                    std::vector<std::vector<uint64_t>> cls = {
                                                                        c1_vec, {compat[i], compat[j], compat[k]},
                                                                        {compat[rem1_idx[u]], compat[rem1_idx[v]], compat[rem1_idx[w3]]},
                                                                        {compat[rem1_idx[a]], compat[rem1_idx[b]], compat[rem1_idx[c]]},
                                                                        {compat[rem1_idx[p]], compat[rem1_idx[q]]},
                                                                        {compat[rem1_idx[r]], compat[rem1_idx[s]]}
                                                                    };
                                                                    log_core(tag_base + "_pC22", cls, seen_cores_local);
                                                                    st.found28 += test_restore_2_split(cls, tag_base + "_pC22");

                                                                    Mask256 ext5 = ld[p] & ld[q] & lm[r] & lm[s] & rem3 & Mask256::suffix_gt(q);
                                                                    while (ext5.any()) {
                                                                        int t3 = ext5.pop_lsb();
                                                                        st.patBC_hits14++;
                                                                        auto cls14 = cls; cls14[4].push_back(compat[rem1_idx[t3]]);
                                                                        log_core(tag_base + "_pB5", cls14, seen_cores_local);
                                                                        st.found28 += test_restore_1(cls14, {1, 2, 3, 4, 5}, tag_base + "_pB5");
                                                                    }
                                                                    Mask256 ext6 = ld[r] & ld[s] & rem4 & Mask256::suffix_gt(s);
                                                                    while (ext6.any()) {
                                                                        int t3 = ext6.pop_lsb();
                                                                        st.patBC_hits14++;
                                                                        auto cls14 = cls; cls14[5].push_back(compat[rem1_idx[t3]]);
                                                                        log_core(tag_base + "_pB6", cls14, seen_cores_local);
                                                                        st.found28 += test_restore_1(cls14, {1, 2, 3, 4, 5}, tag_base + "_pB6");
                                                                    }
                                                                }
                                                            }

                                                            Mask256 te3 = ld[p] & ld[q] & rem3 & Mask256::suffix_gt(q);
                                                            while (te3.any()) {
                                                                int t3 = te3.pop_lsb();
                                                                Mask256 rem4b = rem4 & lm[t3];
                                                                Mask256 tr1 = rem4b;
                                                                while (tr1.any()) {
                                                                    int r = tr1.pop_lsb();
                                                                    st.patBC_hits13_31++;
                                                                    std::vector<std::vector<uint64_t>> cls = {
                                                                        c1_vec, {compat[i], compat[j], compat[k]},
                                                                        {compat[rem1_idx[u]], compat[rem1_idx[v]], compat[rem1_idx[w3]]},
                                                                        {compat[rem1_idx[a]], compat[rem1_idx[b]], compat[rem1_idx[c]]},
                                                                        {compat[rem1_idx[p]], compat[rem1_idx[q]], compat[rem1_idx[t3]]},
                                                                        {compat[rem1_idx[r]]}
                                                                    };
                                                                    log_core(tag_base + "_pC31", cls, seen_cores_local);
                                                                    st.found28 += test_restore_2_same(cls, tag_base + "_pC31");
                                                                }
                                                            }
                                                        }
                                                    }
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    st.secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return st;
}

static void run_positive_controls() {
    std::vector<std::array<int, 3>> pts;
    for (int x = 0; x < 7; x++)
        for (int y = 0; y < 7; y++)
            for (int z = 0; z < 7; z++) {
                if (!x && !y && !z) continue;
                int c = x ? x : (y ? y : z);
                int inv = 1;
                for (int t = 0; t < 5; t++) inv = (inv * c) % 7;
                std::array<int, 3> p = {(x * inv) % 7, (y * inv) % 7, (z * inv) % 7};
                if (std::find(pts.begin(), pts.end(), p) == pts.end()) pts.push_back(p);
            }
    std::set<int> arc;
    for (int t = 0; t < 5; t++) {
        std::array<int, 3> p = {1, t, (t * t) % 7};
        arc.insert((int)(std::find(pts.begin(), pts.end(), p) - pts.begin()));
    }
    std::vector<int> rem_pts;
    for (int i = 0; i < 57; i++) if (!arc.count(i)) rem_pts.push_back(i);
    int remap[57];
    for (int i = 0; i < 52; i++) remap[rem_pts[i]] = i;
    std::vector<uint64_t> blks;
    for (const auto& u : pts) {
        bool hit_arc = false;
        uint64_t m = 0;
        for (int i = 0; i < 57; i++) {
            if ((u[0]*pts[i][0] + u[1]*pts[i][1] + u[2]*pts[i][2]) % 7 == 0) {
                if (arc.count(i)) { hit_arc = true; break; }
                m |= (1ULL << remap[i]);
            }
        }
        if (!hit_arc) blks.push_back(m);
    }
    int deg[52] = {0};
    for (uint64_t b : blks) for (int p = 0; p < 52; p++) if ((b >> p) & 1ULL) deg[p]++;
    int bi = -1, pH = -1, pV = -1, pC1 = -1;
    for (int i = 0; i < 27; i++) {
        std::vector<int> d5;
        for (int p = 0; p < 52; p++) if (((blks[i] >> p) & 1ULL) && deg[p] == 5) d5.push_back(p);
        if (d5.size() >= 3) { bi = i; pH = d5[0]; pV = d5[1]; pC1 = d5[2]; break; }
    }
    std::vector<uint64_t> H, V, C1;
    for (int i = 0; i < 27; i++) {
        if (i == bi) continue;
        if ((blks[i] >> pH) & 1ULL) H.push_back(blks[i] ^ (1ULL << pH));
        else if ((blks[i] >> pV) & 1ULL) V.push_back(blks[i] ^ (1ULL << pV));
        else if ((blks[i] >> pC1) & 1ULL) C1.push_back(blks[i] ^ (1ULL << pC1));
    }
    int pt_map[52]; std::fill(pt_map, pt_map + 52, -1);
    uint64_t gmask = 0;
    for (int r = 0; r < 4; r++) for (int c = 0; c < 4; c++) {
        uint64_t inter = H[r] & V[c]; pt_map[ctz64(inter)] = 4 * r + c; gmask |= inter;
    }
    for (int r = 0; r < 4; r++) { uint64_t ex = H[r] & ~gmask; int t = 0; while (ex) { pt_map[ctz64(ex)] = 16 + 3*r + t++; ex &= ex - 1; } }
    for (int c = 0; c < 4; c++) { uint64_t ex = V[c] & ~gmask; int t = 0; while (ex) { pt_map[ctz64(ex)] = 28 + 3*c + t++; ex &= ex - 1; } }
    int ut = 0;
    for (int p = 0; p < 52; p++) if (((blks[bi] >> p) & 1ULL) == 0 && pt_map[p] == -1) pt_map[p] = 40 + ut++;
    auto map_row = [&](uint64_t m) { uint64_t out = 0; while (m) { out |= (1ULL << pt_map[ctz64(m)]); m &= m - 1; } return out; };
    std::array<uint64_t, 4> c1_ctrl;
    for (int i = 0; i < 4; i++) c1_ctrl[i] = map_row(C1[i]);

    RepStats st = solve_rep(-1, c1_ctrl);
    std::cout << "[CONTROL PG(2,7)-5arc FAST] secs=" << st.secs
              << " compat=" << st.compat_n
              << " patA_c2=" << st.patA_c2 << " hitsA10=" << st.patA_hits10 << " hitsA11=" << st.patA_hits11
              << " patBC_c2=" << st.patBC_c2 << " C3=" << st.patBC_c3 << " C4=" << st.patBC_c4
              << " hits13_22=" << st.patBC_hits13_22 << " hits13_31=" << st.patBC_hits13_31
              << " hits14=" << st.patBC_hits14 << " found28=" << st.found28
              << " max_remA=" << st.max_remA << " max_remBC=" << st.max_remBC << "\n" << std::flush;
    assert(st.patBC_hits14 == 32 && st.patBC_hits13_22 == 96 && st.patBC_hits13_31 == 64 && st.found28 == 0);

    // 1-block and 2-block restoration positive controls on PG(2,7)-5arc
    std::vector<int> other_B_pts;
    for (int p = 0; p < 52; p++) if (((blks[bi] >> p) & 1ULL) && p != pH && p != pV && p != pC1) other_B_pts.push_back(p);
    std::vector<std::vector<uint64_t>> pg_cls(6);
    pg_cls[0] = {c1_ctrl[0], c1_ctrl[1], c1_ctrl[2], c1_ctrl[3]};
    for (int ci = 0; ci < 5; ci++) {
        int pb = other_B_pts[ci];
        for (int i = 0; i < 27; i++) if (i != bi && ((blks[i] >> pb) & 1ULL)) pg_cls[ci + 1].push_back(map_row(blks[i] ^ (1ULL << pb)));
    }
    uint64_t del1 = pg_cls[1].back();
    auto cls_del1 = pg_cls; cls_del1[1].pop_back();
    std::vector<uint64_t> oth1;
    for (int ci = 0; ci < 6; ci++) if (ci != 1) for (uint64_t r : cls_del1[ci]) oth1.push_back(r);
    auto rec1 = find_restore_candidates(cls_del1[1], oth1);
    assert(std::find(rec1.begin(), rec1.end(), del1) != rec1.end());
    uint64_t del1b = cls_del1[1].back(); cls_del1[1].pop_back();
    auto rec2 = find_restore_candidates(cls_del1[1], oth1);
    assert(std::find(rec2.begin(), rec2.end(), del1) != rec2.end() && std::find(rec2.begin(), rec2.end(), del1b) != rec2.end());
    std::cout << "[CONTROL RESTORE FAST] 1-block and 2-block restoration self-tests PASSED!\n" << std::flush;
}

int main(int argc, char** argv) {
    int start_rep = (argc >= 3) ? std::atoi(argv[1]) : 0;
    int end_rep = (argc >= 3) ? std::atoi(argv[2]) : 1270;
    if (start_rep < 0 || end_rep > 1270 || end_rep < start_rep) return 2;
    generate_all_full_rows();
    generate_canonical_class1();
    std::cout << "Init OK: 40272 rows, 1270 reps (orbit sum 1,276,986), OMP threads=" << omp_get_max_threads() << "\n" << std::flush;
    run_positive_controls();

    std::set<int> done_reps;
    {
        std::ifstream ifs("out/results.csv");
        std::string line;
        while (std::getline(ifs, line)) {
            if (line.empty() || line[0] == '#' || line[0] == 'r') continue;
            done_reps.insert(std::atoi(line.c_str()));
        }
    }
    std::ofstream csv("out/results.csv", std::ios::app);
    if (done_reps.empty()) {
        csv << "rep_id,compat,patA_c2,patA_hits10,patA_hits11,patBC_c2,patBC_c3,patBC_c4,hits13_22,hits13_31,hits14,found28,max_remA,max_remBC,secs\n";
        csv.flush();
    }
    g_cores_ofs.open("out/cores.txt", std::ios::app);

    if (!csv || !g_cores_ofs) return 3;
    std::vector<int> todo;
    for (int r = start_rep; r < end_rep; r++) if (!done_reps.count(r)) todo.push_back(r);
    std::cout << "Running " << todo.size() << " remaining reps [" << start_rep << ".." << end_rep - 1 << "] (already done=" << done_reps.size() << ")\n" << std::flush;

    std::atomic<int> finished{0};
    std::atomic<long long> tot_found28{0}, tot_hits13{0}, tot_hits14{0}, tot_hitsA10{0}, tot_hitsA11{0};
    std::mutex csv_mtx;
    auto t_start = std::chrono::steady_clock::now();

    #pragma omp parallel for schedule(dynamic, 1)
    for (int idx = 0; idx < (int)todo.size(); idx++) {
        int r = todo[idx];
        RepStats st = solve_rep(r, g_c1_rows[r]);
        tot_found28 += st.found28;
        tot_hits13 += st.patBC_hits13_22 + st.patBC_hits13_31;
        tot_hits14 += st.patBC_hits14;
        tot_hitsA10 += st.patA_hits10;
        tot_hitsA11 += st.patA_hits11;
        int f = ++finished;
        std::lock_guard<std::mutex> lk(csv_mtx);
        csv << st.rep_id << "," << st.compat_n << ","
            << st.patA_c2 << "," << st.patA_hits10 << "," << st.patA_hits11 << ","
            << st.patBC_c2 << "," << st.patBC_c3 << "," << st.patBC_c4 << ","
            << st.patBC_hits13_22 << "," << st.patBC_hits13_31 << "," << st.patBC_hits14 << ","
            << st.found28 << "," << st.max_remA << "," << st.max_remBC << "," << st.secs << "\n";
        if (f % 10 == 0 || f == (int)todo.size() || st.found28 > 0) {
            csv.flush();
            { std::lock_guard<std::mutex> log_lock(g_log_mtx); g_cores_ofs.flush(); }
            double elap = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
            double eta = ((int)todo.size() - f) * elap / std::max(f, 1);
            std::cout << "[progress] " << f << "/" << todo.size()
                      << " (" << elap << "s, ETA " << eta << "s) "
                      << "hitsA10=" << tot_hitsA10.load() << " hitsA11=" << tot_hitsA11.load()
                      << " hits13=" << tot_hits13.load() << " hits14=" << tot_hits14.load()
                      << " FOUND28=" << tot_found28.load() << "\n" << std::flush;
        }
    }
    csv.flush();
    g_cores_ofs.flush();
    if (!csv || !g_cores_ofs) return 4;
    double total_elap = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    std::cout << "ALL DONE in " << total_elap << "s! hitsA10=" << tot_hitsA10.load()
              << " hitsA11=" << tot_hitsA11.load()
              << " hits13=" << tot_hits13.load() << " hits14=" << tot_hits14.load()
              << " FOUND28=" << tot_found28.load() << "\n" << std::flush;
    return 0;
}
