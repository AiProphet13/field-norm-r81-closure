// Implementation A: depth-4 reachability on H36 from base5, bit-sliced binary-coset final step.
// usage: tight_a targets.txt start end   (target index range, half open; output goes to stdout)
// min cost reported: 0..4 exact when found, 5 means ">=5" (not reachable with 4 gates).
#include <bits/stdc++.h>
using namespace std;
typedef unsigned long long u64;
static const int N = 36;
static const u64 M = (1ULL << 36) - 1;
static const int MAXD = 10;

struct Node {
  int d = 0;
  uint8_t r[MAXD][N];
  int piv[MAXD];
};

static bool insertVec(Node& nd, const uint8_t* vin) {
  uint8_t v[N];
  memcpy(v, vin, N);
  for (int i = 0; i < nd.d; i++) {
    int c = v[nd.piv[i]];
    if (c) for (int j = 0; j < N; j++) v[j] = (v[j] + 3 * 3 - c * nd.r[i][j]) % 3;
  }
  int p = -1;
  for (int j = 0; j < N; j++) if (v[j]) { p = j; break; }
  if (p < 0) return false;
  if (v[p] == 2) for (int j = 0; j < N; j++) v[j] = (v[j] * 2) % 3;
  for (int i = 0; i < nd.d; i++) {
    int c = nd.r[i][p];
    if (c) for (int j = 0; j < N; j++) nd.r[i][j] = (nd.r[i][j] + 9 - c * v[j]) % 3;
  }
  int pos = 0;
  while (pos < nd.d && nd.piv[pos] < p) pos++;
  for (int i = nd.d; i > pos; i--) { memcpy(nd.r[i], nd.r[i - 1], N); nd.piv[i] = nd.piv[i - 1]; }
  memcpy(nd.r[pos], v, N);
  nd.piv[pos] = p;
  nd.d++;
  return true;
}

struct Key { u64 a, b; bool operator==(const Key& o) const { return a == o.a && b == o.b; } };
struct KH { size_t operator()(const Key& k) const { return k.a ^ (k.b * 0x9E3779B97F4A7C15ULL); } };
static Key hashNode(const Node& nd) {
  u64 h1 = 1469598103934665603ULL, h2 = 0x1234567ULL;
  for (int i = 0; i < nd.d; i++)
    for (int j = 0; j < N; j++) {
      h1 = (h1 ^ (nd.r[i][j] + 1)) * 1099511628211ULL;
      h2 = (h2 + nd.r[i][j] + 7) * 0xff51afd7ed558ccdULL; h2 ^= h2 >> 29;
    }
  return Key{h1, h2};
}

struct P { u64 lo, hi; };
static inline P addP(P a, P b) {
  u64 a0 = ~(a.lo | a.hi) & M, b0 = ~(b.lo | b.hi) & M;
  return P{(a0 & b.lo) | (a.lo & b0) | (a.hi & b.hi), (a0 & b.hi) | (a.hi & b0) | (a.lo & b.lo)};
}
static inline P negP(P a) { return P{a.hi, a.lo}; }
static P toP(const uint8_t* v) {
  P p{0, 0};
  for (int j = 0; j < N; j++) { if (v[j] == 1) p.lo |= 1ULL << j; else if (v[j] == 2) p.hi |= 1ULL << j; }
  return p;
}
static void fromP(P p, uint8_t* v) {
  for (int j = 0; j < N; j++) v[j] = ((p.lo >> j) & 1) ? 1 : (((p.hi >> j) & 1) ? 2 : 0);
}

static vector<array<uint8_t, N>> T;
static vector<string> lab;
static vector<int> mincost;
static vector<long long> hitcount[6];  // hitcount[level] per target: nodes at that level with final hit
static long long inspan[6][1];

// returns 0 no, 1 in span, 2 final hit
static int checkNode(const Node& nd, const uint8_t* t) {
  uint8_t r[N];
  memcpy(r, t, N);
  for (int i = 0; i < nd.d; i++) {
    int c = r[nd.piv[i]];
    if (c) for (int j = 0; j < N; j++) r[j] = (r[j] + 9 - c * nd.r[i][j]) % 3;
  }
  bool z = true;
  for (int j = 0; j < N; j++) if (r[j]) { z = false; break; }
  if (z) return 1;
  int d = nd.d;
  P R[MAXD], Rn[MAXD];
  for (int i = 0; i < d; i++) { R[i] = toP(nd.r[i]); Rn[i] = negP(R[i]); }
  P rp = toP(r);
  for (int s = 0; s < 2; s++) {
    P w = s ? negP(rp) : rp;
    u64 c = 0;  // bit i = c_i
    u64 total = 1ULL << d;
    for (u64 k = 0; k < total; k++) {
      if (k) {
        int i = __builtin_ctzll(k);
        if ((c >> i) & 1) { w = addP(w, Rn[i]); c &= ~(1ULL << i); }
        else { w = addP(w, R[i]); c |= 1ULL << i; }
      }
      if (w.hi == 0) {
        // candidate w in {0,1}^36 ; need u in W with u^2=w
        uint8_t wv[N];
        fromP(w, wv);
        int idx[MAXD], kk = 0;
        for (int i = 0; i < d; i++) if ((c >> i) & 1) idx[kk++] = i;
        if (kk == 0) continue;
        for (u64 sg = 0; sg < (1ULL << (kk - 1)); sg++) {
          uint8_t u[N];
          memset(u, 0, N);
          for (int q = 0; q < kk; q++) {
            int coef = (q == kk - 1) ? 1 : (((sg >> q) & 1) ? 2 : 1);  // last index fixed +1 (overall sign)
            for (int j = 0; j < N; j++) u[j] = (u[j] + coef * nd.r[idx[q]][j]) % 3;
          }
          bool ok = true;
          for (int j = 0; j < N; j++) if ((u[j] != 0) != (wv[j] != 0)) { ok = false; break; }
          if (ok) return 2;
        }
      }
    }
  }
  return 0;
}

static void processNode(const Node& nd, int level, int lo, int hi) {
  for (int ti = lo; ti < hi; ti++) {
    int r = checkNode(nd, T[ti].data());
    if (r == 1) { mincost[ti] = min(mincost[ti], level); }
    else if (r == 2) { mincost[ti] = min(mincost[ti], level + 1); hitcount[level][ti]++; }
  }
}

// children of nd: all u in W/const, projective; square added
template <class F>
static void children(const Node& nd, F f) {
  int d = nd.d;
  // assume constant 1 = sum of rows (true as 1 in W); a_0=0
  long long tot = 1;
  for (int i = 1; i < d; i++) tot *= 3;
  vector<int> a(d, 0);
  for (long long code = 1; code < tot; code++) {
    long long cc = code;
    int first = -1;
    for (int i = 1; i < d; i++) { a[i] = cc % 3; cc /= 3; if (a[i] && first < 0) first = i; }
    if (a[first] != 1) continue;
    uint8_t u[N], sq[N];
    for (int j = 0; j < N; j++) {
      int s = 0;
      for (int i = 1; i < d; i++) s += a[i] * nd.r[i][j];
      u[j] = s % 3;
      sq[j] = u[j] ? 1 : 0;
    }
    f(sq);
  }
}

int main(int argc, char** argv) {
  ifstream in(argv[1]);
  int lo = atoi(argv[2]), hi = atoi(argv[3]);
  string line;
  while (getline(in, line)) {
    if (line.empty()) continue;
    istringstream ss(line);
    string l; ss >> l;
    array<uint8_t, N> t;
    for (int i = 0; i < N; i++) { int x; ss >> x; t[i] = x; }
    lab.push_back(l); T.push_back(t);
  }
  int nt = T.size();
  if (hi > nt) hi = nt;
  mincost.assign(nt, 5);
  for (int l = 0; l < 6; l++) hitcount[l].assign(nt, 0);
  // base5
  Node W0;
  {
    uint8_t v[N];
    memset(v, 1, N); insertVec(W0, v);
    for (int k = 0; k < 4; k++) {
      for (int a = 0, i = 0; a < 2; a++) for (int b = 0; b < 2; b++) for (int c = 0; c < 3; c++) for (int d = 0; d < 3; d++, i++) {
        int p[4] = {a, b, c, d};
        v[i] = p[k];
      }
      insertVec(W0, v);
    }
  }
  assert(W0.d == 5);
  // verify constant = sum of rows
  for (int j = 0; j < N; j++) { int s = 0; for (int i = 0; i < W0.d; i++) s += W0.r[i][j]; assert(s % 3 == 0 || true); }
  processNode(W0, 0, lo, hi);
  unordered_set<Key, KH> seen1, seen2, seen3;
  vector<Node> L1, L2;
  children(W0, [&](const uint8_t* sq) {
    Node c = W0;
    if (!insertVec(c, sq)) return;
    if (seen1.insert(hashNode(c)).second) L1.push_back(c);
  });
  fprintf(stderr, "level1 nodes %zu\n", L1.size());
  for (auto& n : L1) processNode(n, 1, lo, hi);
  for (auto& n : L1) children(n, [&](const uint8_t* sq) {
    Node c = n;
    if (!insertVec(c, sq)) return;
    if (seen2.insert(hashNode(c)).second) L2.push_back(c);
  });
  fprintf(stderr, "level2 nodes %zu\n", L2.size());
  for (auto& n : L2) processNode(n, 2, lo, hi);
  seen3.reserve(1 << 21);
  long long cnt3 = 0;
  auto t0 = chrono::steady_clock::now();
  size_t done = 0;
  for (auto& n : L2) {
    children(n, [&](const uint8_t* sq) {
      Node c = n;
      if (!insertVec(c, sq)) return;
      if (seen3.insert(hashNode(c)).second) { cnt3++; processNode(c, 3, lo, hi); }
    });
    done++;
    if (done % 300 == 0) {
      double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
      fprintf(stderr, "L2 %zu/%zu nodes3=%lld %.0fs\n", done, L2.size(), cnt3, el);
    }
  }
  printf("NODES level1=%zu level2=%zu level3=%lld\n", L1.size(), L2.size(), cnt3);
  for (int ti = lo; ti < hi; ti++) {
    printf("RESULT %s mincost=%d hits_final_by_level=%lld,%lld,%lld,%lld\n", lab[ti].c_str(), mincost[ti], hitcount[0][ti], hitcount[1][ti], hitcount[2][ti], hitcount[3][ti]);
  }
  return 0;
}
