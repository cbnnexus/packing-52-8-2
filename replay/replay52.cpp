// INDEPENDENT exact replay program for A(52, 14, 8) = D(52, 8, 2) on the 4x4 common grid.
// Deliberately uses DIFFERENT algorithms and invariants from solver/solve52.cpp:
// 1. Brute-force enumerates ALL 1,276,986 unordered 4-tuples of disjoint K_{4,4} matchings directly
//    (no k0-maximization or diagonal M0 assumption) and takes min-orbit representatives.
// 2. Uses MIN-element class ordering min(C2) < min(C3) < min(C4) (opposite to solve52's max-ordering).
// 3. Uses NO 7-core / iterative degree pruning — only exact remaining-row cardinality bounds.
// 4. Uses general recursive class packing for remaining classes inside rem2/rem3 and independent
//    direct 52-bit packing verification for every candidate restoration.

#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <mutex>
#include <set>
#include <string>
#include <vector>
#include <omp.h>

static inline int pc64(uint64_t x) { return __builtin_popcountll(x); }
static inline int tz64(uint64_t x) { return __builtin_ctzll(x); }

// 256-bit local bitset (completely separate from solve52's Mask192)
struct Bits256 {
    uint64_t a[4];
    Bits256() { a[0] = a[1] = a[2] = a[3] = 0; }
    inline void set(int i) { a[i >> 6] |= (1ULL << (i & 63)); }
    inline bool any() const { return (a[0] | a[1] | a[2] | a[3]) != 0; }
    inline int popcnt() const { return pc64(a[0]) + pc64(a[1]) + pc64(a[2]) + pc64(a[3]); }
    inline Bits256 operator&(const Bits256& o) const {
        Bits256 r;
        for (int t = 0; t < 4; t++) r.a[t] = a[t] & o.a[t];
        return r;
    }
    inline int next_bit() {
        for (int t = 0; t < 4; t++) {
            if (a[t]) { int b = tz64(a[t]); a[t] &= a[t] - 1; return (t << 6) + b; }
        }
        return -1;
    }
    static inline Bits256 range_gt(int idx, int n) {
        // bits in (idx, n) in O(1)
        Bits256 r;
        int lo = idx + 1;
        if (lo >= n) return r;
        for (int t = 0; t < 4; t++) {
            int b0 = t << 6, b1 = b0 + 64;
            if (b1 <= lo || b0 >= n) continue;
            int s = lo > b0 ? (lo - b0) : 0;
            int e = n < b1 ? (n - b0) : 64;
            uint64_t hi_mask = (e == 64) ? ~0ULL : ((1ULL << e) - 1ULL);
            uint64_t lo_mask = ~((1ULL << s) - 1ULL);
            r.a[t] = hi_mask & lo_mask;
        }
        return r;
    }
};

static std::vector<uint64_t> g_rows;
static std::vector<std::array<uint64_t, 4>> g_reps;

static void build_rows_independent() {
    // Build H_r and V_c masks
    uint64_t Hm[4] = {0}, Vm[4] = {0};
    for (int r = 0; r < 4; r++) {
        for (int c = 0; c < 4; c++) Hm[r] |= 1ULL << (4 * r + c);
        for (int t = 0; t < 3; t++) Hm[r] |= 1ULL << (16 + 3 * r + t);
    }
    for (int c = 0; c < 4; c++) {
        for (int r = 0; r < 4; r++) Vm[c] |= 1ULL << (4 * r + c);
        for (int t = 0; t < 3; t++) Vm[c] |= 1ULL << (28 + 3 * c + t);
    }
    // Recursive choice over rows r=0..3: either pick 1 of 4 unused cols (grid cell) or 1 of 3 H-extras;
    // then for each uncovered col, pick 1 of 3 V-extras; then pick (k-1) of 4 unused points.
    g_rows.clear();
    g_rows.reserve(40272);
    auto dfs_r = [&](auto& self, int r, int used_c, int k, uint64_t cur) -> void {
        if (r == 4) {
            if (k == 0) return;
            // Pick V-extras for uncovered cols
            int rem_c[4], nrc = 0;
            for (int c = 0; c < 4; c++) if (!((used_c >> c) & 1)) rem_c[nrc++] = c;
            int nv = 1;
            for (int i = 0; i < nrc; i++) nv *= 3;
            for (int vc = 0; vc < nv; vc++) {
                uint64_t m = cur;
                int tmp = vc;
                for (int i = 0; i < nrc; i++) { m |= 1ULL << (28 + 3 * rem_c[i] + (tmp % 3)); tmp /= 3; }
                for (int u = 0; u < 16; u++) {
                    if (__builtin_popcount(u) == k - 1) g_rows.push_back(m | (uint64_t(u) << 40));
                }
            }
            return;
        }
        // Option 1: pick a grid cell (r, c) with c not in used_c
        for (int c = 0; c < 4; c++) {
            if ((used_c >> c) & 1) continue;
            self(self, r + 1, used_c | (1 << c), k + 1, cur | (1ULL << (4 * r + c)));
        }
        // Option 2: pick one of 3 H-extras for row r
        for (int t = 0; t < 3; t++) {
            self(self, r + 1, used_c, k, cur | (1ULL << (16 + 3 * r + t)));
        }
    };
    dfs_r(dfs_r, 0, 0, 0, 0ULL);
    std::sort(g_rows.begin(), g_rows.end());
    g_rows.erase(std::unique(g_rows.begin(), g_rows.end()), g_rows.end());
    assert(g_rows.size() == 40272);
    for (uint64_t R : g_rows) {
        assert(pc64(R) == 7);
        for (int i = 0; i < 4; i++) assert(pc64(R & Hm[i]) == 1 && pc64(R & Vm[i]) == 1);
    }
}

static void build_reps_bruteforce() {
    // Generate all 208 nonempty matchings in K_{4,4} directly by subset enumeration over 16 grid cells!
    struct MInfo { uint16_t gm; uint8_t rm, cm, k; };
    std::vector<MInfo> ms;
    std::map<uint16_t, int> idmap;
    for (int mask = 1; mask < (1 << 16); mask++) {
        int k = __builtin_popcount(mask);
        if (k > 4) continue;
        uint8_t rm = 0, cm = 0;
        bool ok = true;
        int x = mask;
        while (x) {
            int b = __builtin_ctz(x); x &= x - 1;
            int r = b >> 2, c = b & 3;
            if (((rm >> r) & 1) || ((cm >> c) & 1)) { ok = false; break; }
            rm |= 1U << r; cm |= 1U << c;
        }
        if (ok) {
            idmap[(uint16_t)mask] = (int)ms.size();
            ms.push_back({(uint16_t)mask, rm, cm, (uint8_t)k});
        }
    }
    assert(ms.size() == 208);

    // Build all 1152 symmetries
    std::vector<std::array<uint8_t, 208>> syms;
    int pr[4] = {0,1,2,3};
    do {
        int pc[4] = {0,1,2,3};
        do {
            for (int tr = 0; tr < 2; tr++) {
                uint16_t bm[16];
                for (int r = 0; r < 4; r++)
                    for (int c = 0; c < 4; c++)
                        bm[4*r+c] = 1U << (4*(tr ? pc[c] : pr[r]) + (tr ? pr[r] : pc[c]));
                std::array<uint8_t, 208> st;
                for (int i = 0; i < 208; i++) {
                    uint16_t g = ms[i].gm, o = 0;
                    while (g) { int b = __builtin_ctz(g); g &= g - 1; o |= bm[b]; }
                    st[i] = (uint8_t)idmap[o];
                }
                syms.push_back(st);
            }
        } while (std::next_permutation(pc, pc + 4));
    } while (std::next_permutation(pr, pr + 4));
    assert(syms.size() == 1152);

    // Brute-force ALL 1,276,986 unordered 4-tuples i0 < i1 < i2 < i3 and keep ONLY those that are
    // lexicographically minimal in their own orbit! (Zero assumptions on M0 or k_i ordering!)
    long long total_valid = 0;
    std::vector<std::array<int, 4>> reps_id;
    const int N = 208;
    for (int i0 = 0; i0 < N; i0++) {
        if (ms[i0].k > 5) continue;
        for (int i1 = i0 + 1; i1 < N; i1++) {
            if (ms[i0].gm & ms[i1].gm) continue;
            int k01 = ms[i0].k + ms[i1].k;
            if (k01 > 6) continue;
            uint16_t g01 = ms[i0].gm | ms[i1].gm;
            uint8_t r01 = ms[i0].rm | ms[i1].rm, c01 = ms[i0].cm | ms[i1].cm;
            for (int i2 = i1 + 1; i2 < N; i2++) {
                if (g01 & ms[i2].gm) continue;
                int k012 = k01 + ms[i2].k;
                if (k012 > 7) continue;
                uint16_t g012 = g01 | ms[i2].gm;
                uint8_t r012 = r01 | ms[i2].rm, c012 = c01 | ms[i2].cm;
                int maxk3 = 8 - k012;
                if (__builtin_popcount(15 ^ r012) > maxk3 || __builtin_popcount(15 ^ c012) > maxk3) continue;
                for (int i3 = i2 + 1; i3 < N; i3++) {
                    if (ms[i3].k > maxk3 || (g012 & ms[i3].gm)) continue;
                    if ((r012 | ms[i3].rm) != 15 || (c012 | ms[i3].cm) != 15) continue;
                    total_valid++;
                    std::array<int, 4> cur = {i0, i1, i2, i3};
                    bool is_min = true;
                    for (const auto& st : syms) {
                        std::array<int, 4> img = {st[i0], st[i1], st[i2], st[i3]};
                        std::sort(img.begin(), img.end());
                        if (img < cur) { is_min = false; break; }
                    }
                    if (is_min) reps_id.push_back(cur);
                }
            }
        }
    }
    assert(total_valid == 1276986LL);
    assert(reps_id.size() == 1270);
    g_reps.resize(1270);
    for (int idx = 0; idx < 1270; idx++) {
        int hu[4] = {0}, vu[4] = {0}, uu = 0;
        for (int t = 0; t < 4; t++) {
            const auto& M = ms[reps_id[idx][t]];
            uint64_t R = M.gm;
            for (int r = 0; r < 4; r++) if (!((M.rm >> r) & 1)) R |= 1ULL << (16 + 3*r + hu[r]++);
            for (int c = 0; c < 4; c++) if (!((M.cm >> c) & 1)) R |= 1ULL << (28 + 3*c + vu[c]++);
            for (int q = 0; q < M.k - 1; q++) R |= 1ULL << (40 + uu++);
            g_reps[idx][t] = R;
        }
    }
}

static bool verify28_direct(const std::vector<std::vector<uint64_t>>& cls) {
    std::vector<uint64_t> blks;
    uint64_t B = 0;
    for (int i = 44; i < 52; i++) B |= 1ULL << i;
    blks.push_back(B);
    for (int r = 0; r < 4; r++) {
        uint64_t m = 1ULL << 44;
        for (int c = 0; c < 4; c++) m |= 1ULL << (4*r + c);
        for (int t = 0; t < 3; t++) m |= 1ULL << (16 + 3*r + t);
        blks.push_back(m);
    }
    for (int c = 0; c < 4; c++) {
        uint64_t m = 1ULL << 45;
        for (int r = 0; r < 4; r++) m |= 1ULL << (4*r + c);
        for (int t = 0; t < 3; t++) m |= 1ULL << (28 + 3*c + t);
        blks.push_back(m);
    }
    for (int ci = 0; ci < 6; ci++)
        for (uint64_t R : cls[ci]) blks.push_back(R | (1ULL << (46 + ci)));
    if (blks.size() != 28) return false;
    for (size_t i = 0; i < 28; i++) {
        if (pc64(blks[i]) != 8) return false;
        for (size_t j = i + 1; j < 28; j++)
            if (pc64(blks[i] & blks[j]) > 1) return false;
    }
    static std::mutex save_mtx;
    std::lock_guard<std::mutex> lk(save_mtx);
    std::ofstream ofs("out/REPLAY_FOUND_28.json");
    ofs << "{\n  \"n\": 52, \"w\": 8, \"b\": 28, \"blocks\": [\n";
    for (size_t i = 0; i < 28; i++) {
        ofs << "    [";
        bool first = true;
        for (int p = 0; p < 52; p++) if ((blks[i] >> p) & 1ULL) { if (!first) ofs << ", "; ofs << p; first = false; }
        ofs << "]" << (i + 1 < 28 ? "," : "") << "\n";
    }
    ofs << "  ]\n}\n";
    std::cout << "!!! REPLAY VERIFIED 28-BLOCK PACKING FOUND !!!\n" << std::flush;
    return true;
}

static std::vector<uint64_t> restore_cands(const std::vector<uint64_t>& same, const std::vector<uint64_t>& oth) {
    uint64_t forb = 0;
    for (uint64_t r : same) forb |= r;
    std::vector<uint64_t> out;
    for (uint64_t R : g_rows) {
        if (R & forb) continue;
        bool ok = true;
        for (uint64_t o : oth) if (pc64(R & o) > 1) { ok = false; break; }
        if (ok) out.push_back(R);
    }
    return out;
}

static int check_restore_core(const std::vector<std::vector<uint64_t>>& cls) {
    // Determine total rows in cls[0..5]: 19 (already 28 blocks!), 18 (restore 1), 17 (restore 2)
    int tot = 0;
    for (const auto& v : cls) tot += (int)v.size();
    if (tot == 19) return verify28_direct(cls) ? 1 : 0;
    int found = 0;
    if (tot == 18) {
        // Restore 1 row into ANY class of size <= 3 (indices 1..5)
        for (int t = 1; t < 6; t++) {
            if (cls[t].size() >= 4) continue;
            std::vector<uint64_t> oth;
            for (int ci = 0; ci < 6; ci++) if (ci != t) for (uint64_t r : cls[ci]) oth.push_back(r);
            for (uint64_t s : restore_cands(cls[t], oth)) {
                auto full = cls; full[t].push_back(s);
                if (verify28_direct(full)) found++;
            }
        }
        return found;
    }
    if (tot == 17) {
        // Case 1a: either (4,3,3,3,2,2) [restore 1 into each size-2 class] or (4,3,3,3,3,1) [restore 2 disjoint into size-1 class]
        std::vector<int> sz2, sz1;
        for (int ci = 1; ci < 6; ci++) {
            if (cls[ci].size() == 2) sz2.push_back(ci);
            else if (cls[ci].size() == 1) sz1.push_back(ci);
        }
        if (sz2.size() == 2) {
            int t1 = sz2[0], t2 = sz2[1];
            std::vector<uint64_t> o1, o2;
            for (int ci = 0; ci < 6; ci++) for (uint64_t r : cls[ci]) { if (ci != t1) o1.push_back(r); if (ci != t2) o2.push_back(r); }
            auto c1 = restore_cands(cls[t1], o1);
            if (!c1.empty()) {
                auto c2 = restore_cands(cls[t2], o2);
                for (uint64_t s1 : c1) for (uint64_t s2 : c2) if (pc64(s1 & s2) <= 1) {
                    auto full = cls; full[t1].push_back(s1); full[t2].push_back(s2);
                    if (verify28_direct(full)) found++;
                }
            }
        } else if (sz1.size() == 1) {
            int t = sz1[0];
            std::vector<uint64_t> o;
            for (int ci = 0; ci < 6; ci++) if (ci != t) for (uint64_t r : cls[ci]) o.push_back(r);
            auto c = restore_cands(cls[t], o);
            for (size_t i = 0; i < c.size(); i++) for (size_t j = i + 1; j < c.size(); j++) if ((c[i] & c[j]) == 0) {
                auto full = cls; full[t].push_back(c[i]); full[t].push_back(c[j]);
                if (verify28_direct(full)) found++;
            }
        }
    }
    return found;
}

struct ReplayRes {
    int rep_id;
    long long patA_hits, patBC_hits13, patBC_hits14, found28;
    double secs;
};

static ReplayRes replay_one(int rep_id, const std::array<uint64_t, 4>& c1) {
    auto t0 = std::chrono::steady_clock::now();
    ReplayRes res{rep_id, 0, 0, 0, 0, 0.0};
    std::vector<uint64_t> compat;
    for (uint64_t R : g_rows) {
        if (pc64(R & c1[0]) == 1 && pc64(R & c1[1]) == 1 &&
            pc64(R & c1[2]) == 1 && pc64(R & c1[3]) == 1) compat.push_back(R);
    }
    int m = (int)compat.size();
    int W = (m + 63) >> 6;
    assert(W <= 32);
    std::vector<uint64_t> disj((size_t)m * W, 0), meet1((size_t)m * W, 0);
    for (int i = 0; i < m; i++) {
        for (int j = i + 1; j < m; j++) {
            int k = pc64(compat[i] & compat[j]);
            if (k == 0) {
                disj[(size_t)i * W + (j >> 6)] |= 1ULL << (j & 63);
                disj[(size_t)j * W + (i >> 6)] |= 1ULL << (i & 63);
            } else if (k == 1) {
                meet1[(size_t)i * W + (j >> 6)] |= 1ULL << (j & 63);
                meet1[(size_t)j * W + (i >> 6)] |= 1ULL << (i & 63);
            }
        }
    }
    std::vector<uint64_t> c1v = {c1[0], c1[1], c1[2], c1[3]};

    // Helper: general recursive class packer on a small Bits256 graph (NO k-core pruning!)
    // Finds ALL ordered class tuples matching exact size tuple `sizes[depth..]`!
    auto pack_exact = [&](const std::vector<int>& ridx, const Bits256* ld, const Bits256* lm,
                          const Bits256& pool, const std::vector<int>& sizes,
                          std::vector<std::vector<uint64_t>>& cls_acc, auto&& on_hit) {
        int n = (int)ridx.size();
        auto rec = [&](auto& self, int d, const Bits256& cur_pool, int min_first_for_tie) -> void {
            if (d == (int)sizes.size()) { on_hit(cls_acc); return; }
            int need = sizes[d];
            int rem_need = 0;
            for (int t = d; t < (int)sizes.size(); t++) rem_need += sizes[t];
            if (cur_pool.popcnt() < rem_need) return;
            bool tie_next = (d + 1 < (int)sizes.size() && sizes[d + 1] == need);

            // Pick a `need`-clique in ld inside cur_pool with first element >= min_first_for_tie
            Bits256 p0 = cur_pool & Bits256::range_gt(min_first_for_tie - 1, n);
            while (p0.any()) {
                int v0 = p0.next_bit();
                Bits256 m0 = cur_pool & lm[v0];
                if (m0.popcnt() < rem_need - need) continue;
                if (need == 1) {
                    cls_acc.push_back({compat[ridx[v0]]});
                    self(self, d + 1, m0, tie_next ? (v0 + 1) : 0);
                    cls_acc.pop_back();
                    continue;
                }
                Bits256 p1 = cur_pool & ld[v0] & Bits256::range_gt(v0, n);
                while (p1.any()) {
                    int v1 = p1.next_bit();
                    Bits256 m1 = m0 & lm[v1];
                    if (m1.popcnt() < rem_need - need) continue;
                    if (need == 2) {
                        cls_acc.push_back({compat[ridx[v0]], compat[ridx[v1]]});
                        self(self, d + 1, m1, tie_next ? (v0 + 1) : 0);
                        cls_acc.pop_back();
                        continue;
                    }
                    Bits256 p2 = p1 & ld[v1];
                    while (p2.any()) {
                        int v2 = p2.next_bit();
                        Bits256 m2 = m1 & lm[v2];
                        if (m2.popcnt() < rem_need - need) continue;
                        if (need == 3) {
                            cls_acc.push_back({compat[ridx[v0]], compat[ridx[v1]], compat[ridx[v2]]});
                            self(self, d + 1, m2, tie_next ? (v0 + 1) : 0);
                            cls_acc.pop_back();
                            continue;
                        }
                        Bits256 p3 = p2 & ld[v2];
                        while (p3.any()) {
                            int v3 = p3.next_bit();
                            Bits256 m3 = m2 & lm[v3];
                            if (m3.popcnt() < rem_need - need) continue;
                            cls_acc.push_back({compat[ridx[v0]], compat[ridx[v1]], compat[ridx[v2]], compat[ridx[v3]]});
                            self(self, d + 1, m3, tie_next ? (v0 + 1) : 0);
                            cls_acc.pop_back();
                        }
                    }
                }
            }
        };
        rec(rec, 0, pool, 0);
    };

    // 1. Pattern A: C1(4) + C2(4) + {(4,3,2,2), (3,3,3,2), (3,3,3,1), (3,3,2,2)}
    std::vector<int> ridx;
    ridx.reserve(256);
    Bits256 ld[256], lm[256];
    uint64_t m_ij[32], m_ijk[32];
    for (int i = 0; i < m; i++) {
        for (int wj = i >> 6; wj < W; wj++) {
            uint64_t bj = disj[(size_t)i * W + wj];
            if (wj == (i >> 6)) bj &= ((i & 63) < 63) ? ~((1ULL << ((i & 63) + 1)) - 1ULL) : 0ULL;
            while (bj) {
                int j = (wj << 6) + tz64(bj); bj &= bj - 1;
                int cij = 0;
                for (int w = 0; w < W; w++) { m_ij[w] = meet1[(size_t)i*W+w] & meet1[(size_t)j*W+w]; cij += pc64(m_ij[w]); }
                if (cij < 10) continue;
                for (int wk = j >> 6; wk < W; wk++) {
                    uint64_t bk = disj[(size_t)i*W+wk] & disj[(size_t)j*W+wk];
                    if (wk == (j >> 6)) bk &= ((j & 63) < 63) ? ~((1ULL << ((j & 63) + 1)) - 1ULL) : 0ULL;
                    while (bk) {
                        int k = (wk << 6) + tz64(bk); bk &= bk - 1;
                        int cijk = 0;
                        for (int w = 0; w < W; w++) { m_ijk[w] = m_ij[w] & meet1[(size_t)k*W+w]; cijk += pc64(m_ijk[w]); }
                        if (cijk < 10) continue;
                        for (int wl = k >> 6; wl < W; wl++) {
                            uint64_t bl = disj[(size_t)i*W+wl] & disj[(size_t)j*W+wl] & disj[(size_t)k*W+wl];
                            if (wl == (k >> 6)) bl &= ((k & 63) < 63) ? ~((1ULL << ((k & 63) + 1)) - 1ULL) : 0ULL;
                            while (bl) {
                                int l = (wl << 6) + tz64(bl); bl &= bl - 1;
                                ridx.clear();
                                for (int w = 0; w < W; w++) {
                                    uint64_t bm = m_ijk[w] & meet1[(size_t)l*W+w];
                                    while (bm) { ridx.push_back((w << 6) + tz64(bm)); bm &= bm - 1; }
                                }
                                int cnt = (int)ridx.size();
                                assert(cnt <= 256);
                                if (cnt < 10) continue;
                                Bits256 pool;
                                for (int a = 0; a < cnt; a++) { ld[a] = Bits256(); lm[a] = Bits256(); pool.set(a); }
                                for (int a = 0; a < cnt; a++) {
                                    int ua = ridx[a];
                                    for (int b = a + 1; b < cnt; b++) {
                                        int ub = ridx[b];
                                        if ((disj[(size_t)ua*W+(ub>>6)] >> (ub&63)) & 1ULL) { ld[a].set(b); ld[b].set(a); }
                                        else if ((meet1[(size_t)ua*W+(ub>>6)] >> (ub&63)) & 1ULL) { lm[a].set(b); lm[b].set(a); }
                                    }
                                }
                                std::vector<std::vector<uint64_t>> acc = {c1v, {compat[i], compat[j], compat[k], compat[l]}};
                                for (const auto& pat : std::vector<std::vector<int>>{{4,3,2,2}, {3,3,3,2}, {3,3,3,1}, {3,3,2,2}}) {
                                    pack_exact(ridx, ld, lm, pool, pat, acc, [&](const std::vector<std::vector<uint64_t>>& full) {
                                        res.patA_hits++;
                                        res.found28 += check_restore_core(full);
                                    });
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    // 2. Pattern B + C using MIN-element ordering min(C2) < min(C3) < min(C4) (opposite to solve52.cpp!)
    for (int i = 0; i < m - 6; i++) {
        for (int wj = i >> 6; wj < W; wj++) {
            uint64_t bj = disj[(size_t)i*W+wj];
            if (wj == (i >> 6)) bj &= ((i & 63) < 63) ? ~((1ULL << ((i & 63) + 1)) - 1ULL) : 0ULL;
            while (bj) {
                int j = (wj << 6) + tz64(bj); bj &= bj - 1;
                int cij = 0;
                for (int w = 0; w < W; w++) { m_ij[w] = meet1[(size_t)i*W+w] & meet1[(size_t)j*W+w]; cij += pc64(m_ij[w]); }
                if (cij < 10) continue;
                for (int wk = j >> 6; wk < W; wk++) {
                    uint64_t bk = disj[(size_t)i*W+wk] & disj[(size_t)j*W+wk];
                    if (wk == (j >> 6)) bk &= ((j & 63) < 63) ? ~((1ULL << ((j & 63) + 1)) - 1ULL) : 0ULL;
                    while (bk) {
                        int k = (wk << 6) + tz64(bk); bk &= bk - 1;
                        ridx.clear();
                        int cnt_gt_i = 0;
                        for (int w = 0; w < W; w++) {
                            uint64_t bm = m_ij[w] & meet1[(size_t)k*W+w];
                            while (bm) {
                                int idx = (w << 6) + tz64(bm); bm &= bm - 1;
                                ridx.push_back(idx);
                                if (idx > i) cnt_gt_i++;
                            }
                        }
                        int cnt = (int)ridx.size();
                        assert(cnt <= 256);
                        if (cnt < 10 || cnt_gt_i < 6) continue;
                        Bits256 pool;
                        int first_gt_i = cnt;
                        for (int a = 0; a < cnt; a++) {
                            ld[a] = Bits256(); lm[a] = Bits256(); pool.set(a);
                            if (first_gt_i == cnt && ridx[a] > i) first_gt_i = a;
                        }
                        for (int a = 0; a < cnt; a++) {
                            int ua = ridx[a];
                            for (int b = a + 1; b < cnt; b++) {
                                int ub = ridx[b];
                                if ((disj[(size_t)ua*W+(ub>>6)] >> (ub&63)) & 1ULL) { ld[a].set(b); ld[b].set(a); }
                                else if ((meet1[(size_t)ua*W+(ub>>6)] >> (ub&63)) & 1ULL) { lm[a].set(b); lm[b].set(a); }
                            }
                        }
                        // Choose C3 (size 3) with min(C3) >= first_gt_i (so min(C3) > i = min(C2)),
                        // then C4 (size 3) with min(C4) > min(C3), then remaining 2 classes unrestricted!
                        Bits256 p_u = pool & Bits256::range_gt(first_gt_i - 1, cnt);
                        while (p_u.any()) {
                            int u = p_u.next_bit();
                            Bits256 m_u = pool & lm[u];
                            if (m_u.popcnt() < 7) continue;
                            Bits256 p_v = pool & ld[u] & Bits256::range_gt(u, cnt);
                            while (p_v.any()) {
                                int v = p_v.next_bit();
                                Bits256 m_uv = m_u & lm[v];
                                if (m_uv.popcnt() < 7) continue;
                                Bits256 p_w = p_v & ld[v];
                                while (p_w.any()) {
                                    int w3 = p_w.next_bit();
                                    Bits256 rem2 = m_uv & lm[w3];
                                    if (rem2.popcnt() < 7) continue;
                                    // C4 (size 3) with min(C4) > u
                                    Bits256 p_a = rem2 & Bits256::range_gt(u, cnt);
                                    while (p_a.any()) {
                                        int a = p_a.next_bit();
                                        Bits256 m_a = rem2 & lm[a];
                                        if (m_a.popcnt() < 4) continue;
                                        Bits256 p_b = rem2 & ld[a] & Bits256::range_gt(a, cnt);
                                        while (p_b.any()) {
                                            int b = p_b.next_bit();
                                            Bits256 m_ab = m_a & lm[b];
                                            if (m_ab.popcnt() < 4) continue;
                                            Bits256 p_c = p_b & ld[b];
                                            while (p_c.any()) {
                                                int c = p_c.next_bit();
                                                Bits256 rem3 = m_ab & lm[c];
                                                if (rem3.popcnt() < 4) continue;
                                                std::vector<std::vector<uint64_t>> acc = {
                                                    c1v,
                                                    {compat[i], compat[j], compat[k]},
                                                    {compat[ridx[u]], compat[ridx[v]], compat[ridx[w3]]},
                                                    {compat[ridx[a]], compat[ridx[b]], compat[ridx[c]]}
                                                };
                                                pack_exact(ridx, ld, lm, rem3, {3, 2}, acc, [&](const std::vector<std::vector<uint64_t>>& full) {
                                                    res.patBC_hits14++;
                                                    res.found28 += check_restore_core(full);
                                                });
                                                pack_exact(ridx, ld, lm, rem3, {2, 2}, acc, [&](const std::vector<std::vector<uint64_t>>& full) {
                                                    res.patBC_hits13++;
                                                    res.found28 += check_restore_core(full);
                                                });
                                                pack_exact(ridx, ld, lm, rem3, {3, 1}, acc, [&](const std::vector<std::vector<uint64_t>>& full) {
                                                    res.patBC_hits13++;
                                                    res.found28 += check_restore_core(full);
                                                });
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
    res.secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return res;
}

static void replay_positive_control() {
    // Independently build PG(2,7) - 5arc {(1,t,t^2) : t=0..4} and verify replay_one finds it!
    std::vector<std::array<int, 3>> pts;
    for (int x = 0; x < 7; x++) for (int y = 0; y < 7; y++) for (int z = 0; z < 7; z++) {
        if (!x && !y && !z) continue;
        int c = x ? x : (y ? y : z), inv = 1;
        for (int t = 0; t < 5; t++) inv = (inv * c) % 7;
        std::array<int, 3> p = {(x * inv) % 7, (y * inv) % 7, (z * inv) % 7};
        if (std::find(pts.begin(), pts.end(), p) == pts.end()) pts.push_back(p);
    }
    std::set<int> arc;
    for (int t = 0; t < 5; t++) arc.insert((int)(std::find(pts.begin(), pts.end(), std::array<int,3>{1, t, (t*t)%7}) - pts.begin()));
    std::vector<int> rem;
    for (int i = 0; i < 57; i++) if (!arc.count(i)) rem.push_back(i);
    int rmap[57]; for (int i = 0; i < 52; i++) rmap[rem[i]] = i;
    std::vector<uint64_t> blks;
    for (const auto& u : pts) {
        bool hit = false; uint64_t m = 0;
        for (int i = 0; i < 57; i++) if ((u[0]*pts[i][0]+u[1]*pts[i][1]+u[2]*pts[i][2])%7 == 0) {
            if (arc.count(i)) { hit = true; break; }
            m |= 1ULL << rmap[i];
        }
        if (!hit) blks.push_back(m);
    }
    int deg[52] = {0}; for (uint64_t b : blks) for (int p = 0; p < 52; p++) if ((b >> p) & 1ULL) deg[p]++;
    int bi = -1, pH = -1, pV = -1, pC1 = -1;
    for (int i = 0; i < 27; i++) {
        std::vector<int> d5;
        for (int p = 0; p < 52; p++) if (((blks[i] >> p) & 1ULL) && deg[p] == 5) d5.push_back(p);
        if (d5.size() >= 3) { bi = i; pH = d5[0]; pV = d5[1]; pC1 = d5[2]; break; }
    }
    std::vector<uint64_t> H, V, C1;
    for (int i = 0; i < 27; i++) if (i != bi) {
        if ((blks[i] >> pH) & 1ULL) H.push_back(blks[i] ^ (1ULL << pH));
        else if ((blks[i] >> pV) & 1ULL) V.push_back(blks[i] ^ (1ULL << pV));
        else if ((blks[i] >> pC1) & 1ULL) C1.push_back(blks[i] ^ (1ULL << pC1));
    }
    int pmap[52]; std::fill(pmap, pmap + 52, -1);
    uint64_t gm = 0;
    for (int r = 0; r < 4; r++) for (int c = 0; c < 4; c++) { uint64_t x = H[r] & V[c]; pmap[tz64(x)] = 4*r+c; gm |= x; }
    for (int r = 0; r < 4; r++) { uint64_t e = H[r] & ~gm; int t = 0; while (e) { pmap[tz64(e)] = 16+3*r+t++; e &= e-1; } }
    for (int c = 0; c < 4; c++) { uint64_t e = V[c] & ~gm; int t = 0; while (e) { pmap[tz64(e)] = 28+3*c+t++; e &= e-1; } }
    int ut = 0; for (int p = 0; p < 52; p++) if (!((blks[bi] >> p) & 1ULL) && pmap[p] == -1) pmap[p] = 40 + ut++;
    std::array<uint64_t, 4> c1_ctrl;
    for (int i = 0; i < 4; i++) { uint64_t m = C1[i], o = 0; while (m) { o |= 1ULL << pmap[tz64(m)]; m &= m-1; } c1_ctrl[i] = o; }
    ReplayRes rr = replay_one(-1, c1_ctrl);
    std::cout << "[REPLAY CONTROL PG(2,7)-5arc] secs=" << rr.secs << " patA=" << rr.patA_hits
              << " hits13=" << rr.patBC_hits13 << " hits14=" << rr.patBC_hits14 << " found28=" << rr.found28 << "\n" << std::flush;
    assert(rr.patBC_hits14 > 0 && rr.found28 == 0);
}

int main(int argc, char** argv) {
    int s = (argc >= 3) ? std::atoi(argv[1]) : 0;
    int e = (argc >= 3) ? std::atoi(argv[2]) : 1270;
    build_rows_independent();
    build_reps_bruteforce();
    std::cout << "Independent replay init OK: 40272 rows, 1270 reps (from 1,276,986 brute-force 4-tuples), threads=" << omp_get_max_threads() << "\n" << std::flush;
    replay_positive_control();

    // Resumable: load already-done rep IDs from out/replay_results.csv
    std::set<int> done_ids;
    {
        std::ifstream ifs("out/replay_results.csv");
        std::string line;
        while (std::getline(ifs, line)) {
            if (line.empty() || line[0] == 'r') continue;
            done_ids.insert(std::atoi(line.c_str()));
        }
    }
    std::ofstream csv("out/replay_results.csv", std::ios::app);
    if (done_ids.empty()) {
        csv << "rep_id,patA_hits,patBC_hits13,patBC_hits14,found28,secs\n";
        csv.flush();
    }
    std::vector<int> todo;
    for (int r = s; r < e; r++) if (!done_ids.count(r)) todo.push_back(r);
    std::cout << "Replay running " << todo.size() << " remaining reps (already done=" << done_ids.size() << ")...\n" << std::flush;

    std::atomic<int> done{0};
    std::atomic<long long> totA{0}, tot13{0}, tot14{0}, tot28{0};
    std::mutex mtx;
    auto t0 = std::chrono::steady_clock::now();
    #pragma omp parallel for schedule(dynamic, 1)
    for (int idx = 0; idx < (int)todo.size(); idx++) {
        int r = todo[idx];
        ReplayRes rr = replay_one(r, g_reps[r]);
        totA += rr.patA_hits; tot13 += rr.patBC_hits13; tot14 += rr.patBC_hits14; tot28 += rr.found28;
        int d = ++done;
        std::lock_guard<std::mutex> lk(mtx);
        csv << rr.rep_id << "," << rr.patA_hits << "," << rr.patBC_hits13 << "," << rr.patBC_hits14 << "," << rr.found28 << "," << rr.secs << "\n";
        if (d % 10 == 0 || d == (int)todo.size()) {
            csv.flush();
            double elap = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            std::cout << "[replay] " << d << "/" << todo.size() << " (" << elap << "s) patA=" << totA.load()
                      << " hits13=" << tot13.load() << " hits14=" << tot14.load() << " FOUND28=" << tot28.load() << "\n" << std::flush;
        }
    }
    csv.flush();
    std::cout << "REPLAY COMPLETE: patA=" << totA.load() << " hits13=" << tot13.load()
              << " hits14=" << tot14.load() << " FOUND28=" << tot28.load() << "\n";
    return 0;
}
