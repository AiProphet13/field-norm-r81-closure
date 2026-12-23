// Implementation B (independent of A): generators-in-insertion-order, reverse-pivot RREF used only for reduction/keys,
// final step = residue-of-square comparison (u^2 mod W == +-(T mod W)) over ALL u in W/const, no binary-coset trick,
// no bit-slicing.  usage: tight_b targets.txt idx1 idx2 ...  (target indices, 0-based)
#include <bits/stdc++.h>
using namespace std;
typedef vector<int> V;
static const int N = 36;

struct Sub {
  vector<V> gens;   // generators in insertion order, gens[0] = all ones
  vector<V> rows;   // reduced rows, pivot = LAST nonzero column, normalised to 1
  vector<int> piv;
};

static void reduceVec(const Sub& s, V& v) {
  for (size_t i = 0; i < s.rows.size(); i++) {
    int c = v[s.piv[i]];
    if (c) for (int j = 0; j < N; j++) v[j] = ((v[j] - c * s.rows[i][j]) % 3 + 3) % 3;
  }
}
static bool addGen(Sub& s, const V& g) {
  V v = g;
  reduceVec(s, v);
  int p = -1;
  for (int j = N - 1; j >= 0; j--) if (v[j]) { p = j; break; }
  if (p < 0) return false;
  if (v[p] == 2) for (int j = 0; j < N; j++) v[j] = (v[j] * 2) % 3;
  for (size_t i = 0; i < s.rows.size(); i++) {
    int c = s.rows[i][p];
    if (c) for (int j = 0; j < N; j++) s.rows[i][j] = ((s.rows[i][j] - c * v[j]) % 3 + 3) % 3;
  }
  s.rows.push_back(v);
  s.piv.push_back(p);
  s.gens.push_back(g);
  return true;
}
static string keyOf(const Sub& s) {
  vector<int> ord(s.rows.size());
  iota(ord.begin(), ord.end(), 0);
  sort(ord.begin(), ord.end(), [&](int a, int b) { return s.piv[a] < s.piv[b]; });
  string k;
  for (int i : ord) for (int j = 0; j < N; j++) k.push_back((char)('0' + s.rows[i][j]));
  return k;
}

static vector<V> T;
static vector<string> lab;
static vector<int> sel;
static vector<int> mincost;
static vector<long long> finalhits[5];

static void process(const Sub& s, int level) {
  int d = s.rows.size();
  // residues of targets
  vector<V> res(sel.size());
  vector<char> need(sel.size(), 0);
  for (size_t k = 0; k < sel.size(); k++) {
    res[k] = T[sel[k]];
    reduceVec(s, res[k]);
    bool z = true;
    for (int j = 0; j < N; j++) if (res[k][j]) z = false;
    if (z) mincost[k] = min(mincost[k], level);
    else if (mincost[k] > level + 1) need[k] = 1;
  }
  bool any = false;
  for (char c : need) any |= (c != 0);
  if (!any) return;
  // all u = sum a_i gens[i], a_0 = 0 (constant removed), first nonzero a = 1
  int g = s.gens.size();
  long long tot = 1;
  for (int i = 1; i < g; i++) tot *= 3;
  int a[16] = {0};
  static const int MOD3[64] = {0,1,2,0,1,2,0,1,2,0,1,2,0,1,2,0,1,2,0,1,2,0,1,2,0,1,2,0,1,2,0,1,2,0,1,2,0,1,2,0,1,2,0,1,2,0,1,2,0,1,2,0,1,2,0,1,2,0,1,2,0,1,2,0};
  int gg[16][N], rr[16][N], pv[16];
  for (int i = 0; i < g; i++) for (int j = 0; j < N; j++) gg[i][j] = s.gens[i][j];
  for (int i = 0; i < d; i++) { for (int j = 0; j < N; j++) rr[i][j] = s.rows[i][j]; pv[i] = s.piv[i]; }
  for (long long code = 1; code < tot; code++) {
    long long cc = code;
    int first = -1;
    for (int i = 1; i < g; i++) { a[i] = cc % 3; cc /= 3; if (a[i] && first < 0) first = i; }
    if (a[first] != 1) continue;
    int u[N];
    for (int j = 0; j < N; j++) u[j] = 0;
    for (int i = 1; i < g; i++) if (a[i]) for (int j = 0; j < N; j++) u[j] += a[i] * gg[i][j];
    for (int j = 0; j < N; j++) u[j] = MOD3[u[j]] ? 1 : 0;
    for (int i = 0; i < d; i++) {
      int c = u[pv[i]];
      if (c) for (int j = 0; j < N; j++) u[j] = MOD3[u[j] + 9 - c * rr[i][j]];
    }
    for (size_t k = 0; k < sel.size(); k++) {
      if (!need[k]) continue;
      bool pl = true, mi = true;
      for (int j = 0; j < N && (pl || mi); j++) {
        if (u[j] != res[k][j]) pl = false;
        if ((u[j] + res[k][j]) % 3 != 0) mi = false;
      }
      if (pl || mi) { mincost[k] = min(mincost[k], level + 1); finalhits[level][k]++; }
    }
  }
  (void)d;
}

static vector<V> childSquares(const Sub& s) {
  vector<V> out;
  int g = s.gens.size();
  long long tot = 1;
  for (int i = 1; i < g; i++) tot *= 3;
  vector<int> a(g, 0);
  for (long long code = 1; code < tot; code++) {
    long long cc = code;
    int first = -1;
    for (int i = 1; i < g; i++) { a[i] = cc % 3; cc /= 3; if (a[i] && first < 0) first = i; }
    if (a[first] != 1) continue;
    V u(N, 0);
    for (int i = 1; i < g; i++) if (a[i]) for (int j = 0; j < N; j++) u[j] += a[i] * s.gens[i][j];
    for (int j = 0; j < N; j++) { int x = u[j] % 3; u[j] = (x * x) % 3; }
    out.push_back(u);
  }
  return out;
}

int main(int argc, char** argv) {
  ifstream in(argv[1]);
  string line;
  while (getline(in, line)) {
    if (line.empty()) continue;
    istringstream ss(line);
    string l; ss >> l;
    V t(N);
    for (int i = 0; i < N; i++) ss >> t[i];
    lab.push_back(l); T.push_back(t);
  }
  for (int i = 2; i < argc; i++) sel.push_back(atoi(argv[i]));
  mincost.assign(sel.size(), 5);
  for (int l = 0; l < 5; l++) finalhits[l].assign(sel.size(), 0);
  Sub W0;
  V one(N, 1);
  addGen(W0, one);
  for (int k = 0; k < 4; k++) {
    V v(N);
    int i = 0;
    for (int a = 0; a < 2; a++) for (int b = 0; b < 2; b++) for (int c = 0; c < 3; c++) for (int d = 0; d < 3; d++, i++) {
      int p[4] = {a, b, c, d};
      v[i] = p[k];
    }
    addGen(W0, v);
  }
  process(W0, 0);
  vector<Sub> cur{W0};
  for (int level = 1; level <= 3; level++) {
    unordered_set<string> seen;
    vector<Sub> next;
    long long cnt = 0;
    for (auto& s : cur) {
      for (auto& sq : childSquares(s)) {
        Sub c = s;
        if (!addGen(c, sq)) continue;
        if (!seen.insert(keyOf(c)).second) continue;
        cnt++;
        process(c, level);   // level 3 nodes are processed immediately and not stored
        if (level < 3) next.push_back(c);
      }
    }
    fprintf(stderr, "level %d nodes %lld\n", level, cnt);
    printf("NODES level%d=%lld\n", level, cnt);
    cur.swap(next);
  }
  for (size_t k = 0; k < sel.size(); k++)
    printf("RESULT %s mincost=%d hits_final_by_level=%lld,%lld,%lld,%lld\n", lab[sel[k]].c_str(), mincost[k], finalhits[0][k], finalhits[1][k], finalhits[2][k], finalhits[3][k]);
  return 0;
}
