
#include <bits/stdc++.h>
using namespace std;
#define MUST(x) do { if (!(x)) { cerr << "FAIL " #x "\n"; abort(); } } while(0)
// MUST is assert() that is always evaluated (also with -DNDEBUG): used where the checked expression has a side effect

// Exact 81-point bit-sliced F3 vector (two uint64_t limbs: lo=bits 0..63, hi=bits 64..80)
struct Vec81 {
    uint64_t p0, m0, p1, m1;
    bool operator==(const Vec81& o) const { return p0==o.p0 && m0==o.m0 && p1==o.p1 && m1==o.m1; }
    bool operator<(const Vec81& o) const {
        if (p0!=o.p0) return p0<o.p0; if (m0!=o.m0) return m0<o.m0;
        if (p1!=o.p1) return p1<o.p1; return m1<o.m1;
    }
};
const uint64_t MASK24 = (1ull << 24) - 1;
const uint64_t MASK36 = (1ull << 36) - 1;
const uint64_t MASK54 = (1ull << 54) - 1;
const uint64_t MASK_HI81 = (1ull << 17) - 1;

static inline Vec81 v_add(Vec81 a, Vec81 b, uint64_t ml, uint64_t mh) {
    uint64_t za0 = ~(a.p0|a.m0)&ml, zb0 = ~(b.p0|b.m0)&ml;
    uint64_t za1 = ~(a.p1|a.m1)&mh, zb1 = ~(b.p1|b.m1)&mh;
    return {
        ((a.p0&zb0)|(za0&b.p0)|(a.m0&b.m0))&ml,
        ((a.m0&zb0)|(za0&b.m0)|(a.p0&b.p0))&ml,
        ((a.p1&zb1)|(za1&b.p1)|(a.m1&b.m1))&mh,
        ((a.m1&zb1)|(za1&b.m1)|(a.p1&b.p1))&mh
    };
}
static inline Vec81 v_neg(Vec81 a) { return {a.m0, a.p0, a.m1, a.p1}; }
static inline Vec81 v_sub(Vec81 a, Vec81 b, uint64_t ml, uint64_t mh) { return v_add(a, v_neg(b), ml, mh); }
static inline Vec81 v_sq(Vec81 a) { return {a.p0|a.m0, 0ull, a.p1|a.m1, 0ull}; }
static inline int v_get(Vec81 a, int i) {
    if (i < 64) return ((a.p0>>i)&1) ? 1 : (((a.m0>>i)&1) ? 2 : 0);
    int j = i - 64; return ((a.p1>>j)&1) ? 1 : (((a.m1>>j)&1) ? 2 : 0);
}
static inline void v_set(Vec81& a, int i, int val) {
    if (i < 64) { a.p0 &= ~(1ull<<i); a.m0 &= ~(1ull<<i); if(val==1)a.p0|=(1ull<<i); else if(val==2)a.m0|=(1ull<<i); }
    else { int j=i-64; a.p1 &= ~(1ull<<j); a.m1 &= ~(1ull<<j); if(val==1)a.p1|=(1ull<<j); else if(val==2)a.m1|=(1ull<<j); }
}
static inline int v_first_nz(Vec81 a) {
    if (a.p0|a.m0) return __builtin_ctzll(a.p0|a.m0);
    if (a.p1|a.m1) return 64 + __builtin_ctzll(a.p1|a.m1);
    return -1;
}
static inline Vec81 v_norm(Vec81 a) {
    int c = v_first_nz(a);
    if (c < 0) return {0,0,0,0};
    return (v_get(a, c) == 2) ? v_neg(a) : a;
}
static inline Vec81 v_mask(Vec81 a, uint64_t ml, uint64_t mh) {
    return {a.p0 & ml, a.m0 & ml, a.p1 & mh, a.m1 & mh};
}

struct Basis {
    int dim;
    uint8_t piv[12];
    Vec81 row[12];
};
static inline Vec81 reduce_vec(Vec81 v, const Basis& B, uint64_t ml, uint64_t mh) {
    for (int i = 0; i < B.dim; ++i) {
        int val = v_get(v, B.piv[i]);
        if (val == 1) v = v_sub(v, B.row[i], ml, mh);
        else if (val == 2) v = v_add(v, B.row[i], ml, mh);
    }
    return v;
}
static inline bool insert_rref(Basis& B, Vec81 v, uint64_t ml, uint64_t mh) {
    v = reduce_vec(v, B, ml, mh);
    int c = v_first_nz(v);
    if (c < 0) return false;
    if (v_get(v, c) == 2) v = v_neg(v);
    for (int i = 0; i < B.dim; ++i) {
        int val = v_get(B.row[i], c);
        if (val == 1) B.row[i] = v_sub(B.row[i], v, ml, mh);
        else if (val == 2) B.row[i] = v_add(B.row[i], v, ml, mh);
    }
    int pos = B.dim;
    while (pos > 0 && B.piv[pos-1] > c) { B.piv[pos] = B.piv[pos-1]; B.row[pos] = B.row[pos-1]; --pos; }
    B.piv[pos] = (uint8_t)c; B.row[pos] = v; B.dim++;
    return true;
}

struct BasisKey {
    int dim;
    uint64_t h1, h2;
    Vec81 r[12];
    bool operator==(const BasisKey& o) const {
        if (dim != o.dim) return false;
        for (int i = 0; i < dim; ++i) if (!(r[i] == o.r[i])) return false;
        return true;
    }
};
struct BasisKeyHash {
    size_t operator()(const BasisKey& k) const { return (size_t)(k.h1 ^ (k.h2 * 0x9e3779b97f4a7c15ULL)); }
};
static inline BasisKey make_key(const Basis& B) {
    BasisKey k{}; k.dim = B.dim;
    uint64_t h1 = 1469598103934665603ULL, h2 = 0x123456789abcdef0ULL;
    for (int i = 0; i < B.dim; ++i) {
        k.r[i] = B.row[i];
        uint64_t vals[4] = {B.row[i].p0, B.row[i].m0, B.row[i].p1, B.row[i].m1};
        for (int z = 0; z < 4; ++z) {
            h1 = (h1 ^ vals[z]) * 1099511628211ULL;
            h2 = (h2 ^ (vals[z] + 0x9e3779b97f4a7c15ULL * (z + 1))) * 0xbf58476d1ce4e5b9ULL;
        }
    }
    k.h1 = h1; k.h2 = h2;
    return k;
}

vector<Vec81> all_forms24(const Basis& B) {
    vector<Vec81> a(1, {0,0,0,0}), out;
    for (int j = 1; j < B.dim; j++) {
        int n = a.size(); Vec81 v = B.row[j];
        for (int i = 0; i < n; i++) out.push_back(v_add(v, a[i], MASK24, 0));
        for (int i = 0; i < n; i++) a.push_back(v_add(v, a[i], MASK24, 0));
        for (int i = 0; i < n; i++) a.push_back(v_sub(a[i], v, MASK24, 0));
    }
    return out;
}
vector<Basis> expand24(const vector<Basis>& src) {
    unordered_set<BasisKey, BasisKeyHash> seen; vector<Basis> dst;
    for (auto& b : src) for (auto u : all_forms24(b)) {
        Basis n = b; if (!insert_rref(n, v_sq(u), MASK24, 0)) continue;
        if (seen.insert(make_key(n)).second) dst.push_back(n);
    }
    return dst;
}
struct Edge { int id; Vec81 u; };

static inline Vec81 klift(Vec81 u, const Basis& B, int d, int a, uint64_t ml, uint64_t mh) {
    Vec81 r{};
    for (int i = 0; i < d; i++) {
        int val = v_get(u, B.piv[i]);
        if (val == 1) r = v_add(r, B.row[i], ml, mh);
        else if (val == 2) r = v_sub(r, B.row[i], ml, mh);
    }
    for (int j = d; j < B.dim; j++) {
        int z = a % 3; a /= 3;
        if (z == 1) r = v_add(r, B.row[j], ml, mh);
        else if (z == 2) r = v_sub(r, B.row[j], ml, mh);
    }
    assert(!a);
    return r;
}

vector<Vec81> binary_roots24(const Basis& B3, Vec81 t) {
    Vec81 sums[256]; sums[0] = {0,0,0,0}; vector<Vec81> out;
    for (int j = 0; j < B3.dim; j++)
        for (int p = 0; p < (1 << j); p++)
            sums[p + (1 << j)] = v_add(sums[p], B3.row[j], MASK24, 0);
    for (int sign = 0; sign < 2; sign++) {
        Vec81 residual = sign ? v_neg(t) : t;
        for (int p = 0; p < (1 << B3.dim); p++) {
            Vec81 w = v_add(sums[p], residual, MASK24, 0);
            if (w.m0 || !w.p0) continue;
            Vec81 roots[128]; int nr = 1; bool first = true; roots[0] = {0,0,0,0};
            for (int j = 0; j < B3.dim; j++) if ((p >> j) & 1) {
                if (first) { roots[0] = B3.row[j]; first = false; }
                else {
                    for (int k = 0; k < nr; k++) {
                        Vec81 v = roots[k];
                        roots[k] = v_add(v, B3.row[j], MASK24, 0);
                        roots[nr + k] = v_sub(v, B3.row[j], MASK24, 0);
                    }
                    nr *= 2;
                }
            }
            for (int k = 0; k < nr; k++) if (v_sq(roots[k]) == w) {
                Vec81 u = roots[k];
                int c = v_get(u, B3.piv[0]);
                if (c == 1) u = v_sub(u, {MASK24, 0, 0, 0}, MASK24, 0);
                if (c == 2) u = v_add(u, {MASK24, 0, 0, 0}, MASK24, 0);
                out.push_back(v_norm(u));
            }
        }
    }
    sort(out.begin(), out.end());
    out.erase(unique(out.begin(), out.end()), out.end());
    return out;
}


// ===================== q2 81-point stage (lift81q2) =====================
// Gate 3 of a q2 circuit is w^2 with w = y_fc + c1*e_j0 + c2*e_j1 (+const), e_j = y_j^2-1 (first-layer kernel functions).
// Nine variants vi = c1 + 3*c2 (c1 on the lower other coordinate j0, c2 on the higher j1). vi=0 is the q3 case.
// Point order Q81: [0,24)=S24 (y0,y1,y2 != 0), [24,36)=face {y_fc=0, others !=0} (so [0,36)=H36), [36,81)=rest.
// Kernel S24->81 has dim 3: rows 5.. of B0_81 = (w-row pivot in [24,36)) , e rows (pivot >= 36).
// Digit a = c36 + 3*c81 with c36 in 0..2 (w-row, the H36 kernel) and c81 in 0..8 (the two e rows, the H36->81 kernel).
static const uint64_t ML = ~0ull, MH = MASK_HI81;
static inline double nowsec() { return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count(); }

static inline Basis trunc36(const Basis& B81) {
    Basis B{}; B.dim = B81.dim - 2;
    assert(B.dim >= 6 && B81.piv[B.dim - 1] < 36 && B81.piv[B.dim] >= 36);
    for (int r = 0; r < B.dim; ++r) { B.piv[r] = B81.piv[r]; B.row[r] = v_mask(B81.row[r], MASK36, 0); }
    return B;
}

int main(int argc, char** argv) {
    string casesFile = "q3_pilot_group.txt", only = "";
    vector<int> variants = {0,1,2,3,4,5,6,7,8};
    bool h36only = false;
    for (int i = 1; i < argc; i++) {
        string a = argv[i];
        if (a == "--cases" && i + 1 < argc) casesFile = argv[++i];
        else if (a == "--only" && i + 1 < argc) only = argv[++i];
        else if (a == "--h36only") h36only = true;
        else if (a == "--variants" && i + 1 < argc) {
            variants.clear(); string s = argv[++i]; stringstream ss(s); string tok;
            while (getline(ss, tok, ',')) variants.push_back(stoi(tok));
        } else { cerr << "bad arg " << a << endl; return 2; }
    }
    int ref_truth[81];
    { ifstream f("q3_face_target.txt"); for (int &v : ref_truth) f >> v; assert(f.good() || f.eof()); }
    vector<array<int,4>> P;
    for (int a=1;a<3;a++) for (int b=1;b<3;b++) for (int c=1;c<3;c++) for (int d=0;d<3;d++) P.push_back({a,b,c,d});
    auto init_lin = [&](const vector<array<int,4>>& Q, uint64_t ml, uint64_t mh) {
        Basis b{}; insert_rref(b, {ml, 0ull, mh, 0ull}, ml, mh);
        for (int j=0;j<4;j++) { Vec81 v{}; for (int i=0;i<(int)Q.size();i++) v_set(v, i, Q[i][j]); insert_rref(b, v, ml, mh); }
        return b;
    };
    auto vec_from_arr = [&](const int arr[81], const vector<array<int,4>>& Q) {
        Vec81 v{}; for (int i=0;i<(int)Q.size();i++) { auto y=Q[i]; v_set(v, i, arr[y[0]*27+y[1]*9+y[2]*3+y[3]]); } return v;
    };
    Vec81 t24 = vec_from_arr(ref_truth, P);
    Basis B0_24 = init_lin(P, MASK24, 0);
    auto V1 = expand24({B0_24}), V2 = expand24(V1);
    assert(V1.size() == 34 && V2.size() == 2791);
    vector<int> selected;
    { ifstream s("q3_terminal_v2_ids.txt"); int x; while (s >> x) selected.push_back(x); }
    assert(!selected.empty());
    unordered_map<BasisKey, int, BasisKeyHash> id1, id2, id3;
    for (int i=0;i<(int)V1.size();i++) id1[make_key(V1[i])] = i;
    for (int i : selected) id2[make_key(V2[i])] = i;
    vector<vector<Vec81>> start(V1.size());
    for (auto u : all_forms24(B0_24)) { Basis B=B0_24; if (insert_rref(B, v_sq(u), MASK24, 0)) start[id1.at(make_key(B))].push_back(u); }
    vector<vector<Edge>> edge12(V1.size()), edge23(V2.size());
    for (int i=0;i<(int)V1.size();i++) for (auto u : all_forms24(V1[i])) {
        Basis B=V1[i]; if (!insert_rref(B, v_sq(u), MASK24, 0)) continue;
        auto it = id2.find(make_key(B)); if (it != id2.end()) edge12[i].push_back({it->second, u});
    }
    vector<Basis> V3; vector<vector<Vec81>> top; unordered_set<BasisKey, BasisKeyHash> failed;
    for (int i : selected) for (auto u : all_forms24(V2[i])) {
        Basis B=V2[i]; if (!insert_rref(B, v_sq(u), MASK24, 0)) continue;
        auto k = make_key(B); auto it = id3.find(k);
        if (it != id3.end()) { edge23[i].push_back({it->second, u}); continue; }
        if (failed.count(k)) continue;
        Vec81 goal = v_norm(reduce_vec(t24, B, MASK24, 0)); assert(v_first_nz(goal) >= 0);
        vector<Vec81> us = binary_roots24(B, goal);
        if (us.empty()) { failed.insert(k); continue; }
        int id = V3.size(); V3.push_back(B); top.push_back(move(us)); id3.emplace(k, id);
        edge23[i].push_back({id, u});
    }
    cout << "Independent compatible W3 count=" << V3.size() << endl;
    assert(!V3.empty());

    ifstream in(casesFile); int count; in >> count; assert(in.good());
    int nExcl = 0, nDone = 0;
    for (int tt = 0; tt < count; tt++) {
        string name; int face; int tr[81];
        in >> name >> face; for (int &v : tr) in >> v; assert(in.good());
        if (!only.empty() && name != only) continue;
        double T0 = nowsec();
        assert(face == 1 || face == 2 || face == 4);
        int fc = __builtin_ctz(face), j0 = -1, j1 = -1;
        for (int j = 0; j < 3; j++) if (j != fc) { if (j0 < 0) j0 = j; else j1 = j; }
        vector<array<int,4>> Q = P; bool seen[81] = {};
        for (auto& y : P) seen[y[0]*27+y[1]*9+y[2]*3+y[3]] = true;
        for (int a=0;a<3;a++) for (int b=0;b<3;b++) for (int c=0;c<3;c++) for (int d=0;d<3;d++) {
            array<int,4> y{a,b,c,d};
            if (y[fc]==0 && y[j0]!=0 && y[j1]!=0) { Q.push_back(y); seen[a*27+b*9+c*3+d] = true; }
        }
        assert(Q.size() == 36);
        for (int a=0;a<3;a++) for (int b=0;b<3;b++) for (int c=0;c<3;c++) for (int d=0;d<3;d++) if (!seen[a*27+b*9+c*3+d]) Q.push_back({a,b,c,d});
        assert(Q.size() == 81);
        Vec81 t81 = vec_from_arr(tr, Q), t36 = v_mask(t81, MASK36, 0);
        { Vec81 chk = reduce_vec(v_sub(v_mask(t81, MASK24, 0), t24, MASK24, 0), B0_24, MASK24, 0); assert(v_first_nz(chk) < 0); }
        auto evec = [&](int j) { Vec81 v{}; for (int i=0;i<81;i++) v_set(v, i, (Q[i][j]*Q[i][j]+2)%3); return v; };
        auto base81 = [&](int c1, int c2) {
            Basis B = init_lin(Q, ML, MH);
            assert(B.dim == 5 && B.piv[4] < 24);
            MUST(insert_rref(B, evec(j0), ML, MH));
            MUST(insert_rref(B, evec(j1), ML, MH));
            Vec81 w{}; for (int i=0;i<81;i++) v_set(w, i, (Q[i][fc] + c1*((Q[i][j0]*Q[i][j0]+2)%3) + c2*((Q[i][j1]*Q[i][j1]+2)%3)) % 3);
            MUST(insert_rref(B, v_sq(w), ML, MH));
            assert(B.dim == 8 && B.piv[4] < 24 && B.piv[5] >= 24 && B.piv[5] < 36 && B.piv[6] >= 36 && B.piv[7] >= 36);
            return B;
        };
        // H36 base: rows 0..5 of any variant (identical subspace on H36)
        Basis B0_36{};
        { Basis b0 = base81(0,0); for (int r = 0; r < 6; ++r) MUST(insert_rref(B0_36, v_mask(b0.row[r], MASK36, 0), MASK36, 0));
          assert(B0_36.dim == 6 && B0_36.piv[4] < 24 && B0_36.piv[5] >= 24); }

        // ---- STAGE H36 pass 1 (as the pack: first hit per W3) ----
        vector<vector<Basis>> l2_36(V2.size());
        vector<unordered_set<BasisKey, BasisKeyHash>> seen2_36(V2.size());
        vector<char> u2_init(V2.size(), 0);
        for (int i : selected) if (!edge23[i].empty()) u2_init[i] = 1;
        for (int i = 0; i < (int)V1.size(); i++) {
            bool useful = false; for (auto& e : edge12[i]) if (u2_init[e.id]) { useful = true; break; }
            if (!useful) continue;
            unordered_set<BasisKey, BasisKeyHash> seen1;
            for (auto u : start[i]) for (int a = 0; a < 3; a++) {
                Basis B1 = B0_36; Vec81 w = klift(u, B0_36, 5, a, MASK36, 0);
                MUST(insert_rref(B1, v_sq(w), MASK36, 0));
                if (!seen1.insert(make_key(B1)).second) continue;
                for (auto& e : edge12[i]) if (u2_init[e.id]) for (int c = 0; c < 3; c++) {
                    Basis B2 = B1; Vec81 w2 = klift(e.u, B1, 6, c, MASK36, 0);
                    MUST(insert_rref(B2, v_sq(w2), MASK36, 0));
                    if (seen2_36[e.id].insert(make_key(B2)).second) l2_36[e.id].push_back(B2);
                }
            }
        }
        vector<char> alive_36(V3.size(), 0);
        for (int i : selected) for (auto& e : edge23[i]) if (!alive_36[e.id]) {
            for (auto& B2 : l2_36[i]) {
                if (alive_36[e.id]) break;
                for (int c = 0; c < 3; c++) {
                    Basis B3 = B2; Vec81 w = klift(e.u, B2, 7, c, MASK36, 0);
                    MUST(insert_rref(B3, v_sq(w), MASK36, 0));
                    Vec81 g = v_norm(reduce_vec(t36, B3, MASK36, 0)); assert(v_first_nz(g) >= 0);
                    for (auto v : top[e.id]) {
                        for (int a = 0; a < 3; a++) {
                            Vec81 w4 = klift(v, B3, 8, a, MASK36, 0);
                            if (v_norm(reduce_vec(v_sq(w4), B3, MASK36, 0)) == g) { alive_36[e.id] = 1; break; }
                        }
                        if (alive_36[e.id]) break;
                    }
                    if (alive_36[e.id]) break;
                }
            }
        }
        int cnt36 = accumulate(alive_36.begin(), alive_36.end(), 0);
        // ---- STAGE H36 pass 2: record every good B2 / (B3 -> hits) for alive W3 ----
        vector<unordered_set<BasisKey, BasisKeyHash>> good_b2(V2.size());
        vector<unordered_map<BasisKey, vector<pair<Vec81,int>>, BasisKeyHash>> good_b3(V3.size());
        long long nb3 = 0, nb2 = 0;
        vector<char> u2_ok(V2.size(), 0);
        for (int i : selected) for (auto& e : edge23[i]) if (alive_36[e.id]) { u2_ok[i] = 1; break; }
        for (int i : selected) if (u2_ok[i]) for (auto& e : edge23[i]) if (alive_36[e.id]) {
            for (auto& B2 : l2_36[i]) {
                bool ok2 = false;
                for (int c = 0; c < 3; c++) {
                    Basis B3 = B2; Vec81 w = klift(e.u, B2, 7, c, MASK36, 0);
                    MUST(insert_rref(B3, v_sq(w), MASK36, 0));
                    Vec81 g = v_norm(reduce_vec(t36, B3, MASK36, 0)); assert(v_first_nz(g) >= 0);
                    vector<pair<Vec81,int>> hits;
                    for (auto v : top[e.id]) for (int a = 0; a < 3; a++) {
                        Vec81 w4 = klift(v, B3, 8, a, MASK36, 0);
                        if (v_norm(reduce_vec(v_sq(w4), B3, MASK36, 0)) == g) hits.push_back({v, a});
                    }
                    if (!hits.empty()) {
                        ok2 = true; auto k3 = make_key(B3);
                        if (!good_b3[e.id].count(k3)) { good_b3[e.id][k3] = move(hits); nb3++; }
                    }
                }
                if (ok2) { if (good_b2[i].insert(make_key(B2)).second) nb2++; }
            }
        }
        double T36 = nowsec() - T0;
        cout << "CASE81 " << name << " face=" << face << " surv36=" << cnt36 << " good_b2_36=" << nb2 << " good_b3_36=" << nb3
             << " sec36=" << fixed << setprecision(2) << T36 << endl;
        int nhit = 0, nhit_q2 = 0, nvar = 0;
        for (int vi : variants) {
            int c1 = vi % 3, c2 = vi / 3; double tv = nowsec(); nvar++;
            bool hit81 = false; long long n_b2_81 = 0, n_b3_81 = 0;
            if (cnt36 > 0 && !h36only) {
                Basis B0_81 = base81(c1, c2);
                vector<vector<Basis>> l2_81(V2.size());
                vector<unordered_set<BasisKey, BasisKeyHash>> seen2_81(V2.size());
                for (int i = 0; i < (int)V1.size(); i++) {
                    bool useful = false;
                    for (auto& e : edge12[i]) if (!good_b2[e.id].empty()) { useful = true; break; }
                    if (!useful) continue;
                    unordered_set<BasisKey, BasisKeyHash> seen1;
                    for (auto u : start[i]) for (int a = 0; a < 27; a++) {
                        Basis B1 = B0_81;
                        Vec81 w = klift(u, B0_81, 5, a, ML, MH);
                        MUST(insert_rref(B1, v_sq(w), ML, MH));
                        assert(B1.dim == 9 && B1.piv[5] < 24 && B1.piv[7] >= 36);
                        if (!seen1.insert(make_key(B1)).second) continue;
                        Basis B1_36 = trunc36(B1);
                        for (auto& e : edge12[i]) if (!good_b2[e.id].empty()) {
                            for (int c36 = 0; c36 < 3; c36++) {
                                Basis B2_36 = B1_36;
                                Vec81 w2_36 = klift(e.u, B1_36, 6, c36, MASK36, 0);
                                MUST(insert_rref(B2_36, v_sq(w2_36), MASK36, 0));
                                if (!good_b2[e.id].count(make_key(B2_36))) continue;
                                for (int c81 = 0; c81 < 9; c81++) {
                                    Basis B2 = B1;
                                    Vec81 w2 = klift(e.u, B1, 6, c36 + 3 * c81, ML, MH);
                                    MUST(insert_rref(B2, v_sq(w2), ML, MH));
                                    assert(B2.dim == 10 && B2.piv[8] >= 36);
                                    if (seen2_81[e.id].insert(make_key(B2)).second) { l2_81[e.id].push_back(B2); n_b2_81++; }
                                }
                            }
                        }
                    }
                }
                for (int i : selected) if (!l2_81[i].empty() && !hit81) {
                    for (auto& e : edge23[i]) if (alive_36[e.id] && !hit81) {
                        for (auto& B2 : l2_81[i]) {
                            if (hit81) break;
                            Basis B2_36 = trunc36(B2);
                            for (int c36 = 0; c36 < 3 && !hit81; c36++) {
                                Basis B3_36 = B2_36;
                                Vec81 w3_36 = klift(e.u, B2_36, 7, c36, MASK36, 0);
                                MUST(insert_rref(B3_36, v_sq(w3_36), MASK36, 0));
                                auto it = good_b3[e.id].find(make_key(B3_36));
                                if (it == good_b3[e.id].end()) continue;
                                for (int c81 = 0; c81 < 9 && !hit81; c81++) {
                                    Basis B3 = B2;
                                    Vec81 w3 = klift(e.u, B2, 7, c36 + 3 * c81, ML, MH);
                                    MUST(insert_rref(B3, v_sq(w3), ML, MH));
                                    assert(B3.dim == 11 && B3.piv[9] >= 36);
                                    n_b3_81++;
                                    Vec81 g81 = v_norm(reduce_vec(t81, B3, ML, MH));
                                    if (v_first_nz(g81) < 0) { hit81 = true; break; }
                                    for (auto& [v, a36] : it->second) {
                                        for (int a81 = 0; a81 < 9; a81++) {
                                            Vec81 w4 = klift(v, B3, 8, a36 + 3 * a81, ML, MH);
                                            if (v_norm(reduce_vec(v_sq(w4), B3, ML, MH)) == g81) { hit81 = true; break; }
                                        }
                                        if (hit81) break;
                                    }
                                }
                            }
                        }
                    }
                }
            }
            bool hit = h36only ? (cnt36 > 0) : hit81;
            if (hit) { nhit++; if (vi != 0) nhit_q2++; }
            cout << "VAR81 " << name << " c1=" << c1 << " c2=" << c2 << " b2_81=" << n_b2_81 << " b3_81=" << n_b3_81
                 << " sec=" << fixed << setprecision(2) << (nowsec() - tv) << " => " << (hit ? "HIT_81" : (cnt36 == 0 ? "EXCLUDED_36" : "EXCLUDED_81")) << endl;
        }
        bool excl = (nhit == 0);
        cout << "VERDICT81 " << name << " " << (excl ? (nvar == 9 ? "EXCLUDED_81" : "EXCLUDED_81_PARTIAL") : "HIT_81") << " variants_run=" << nvar << " hits=" << nhit
             << " hits_nonzero_variants=" << nhit_q2 << " total_sec=" << fixed << setprecision(2) << (nowsec() - T0) << endl;
        if (excl) nExcl++; nDone++;
    }
    cout << "SUMMARY81 EXCLUDED " << nExcl << " / " << nDone << endl;
    return 0;
}
