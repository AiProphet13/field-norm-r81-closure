
#include <bits/stdc++.h>
using namespace std;

// Bit-sliced F3 vector up to 32 coordinates (we use 16 for H16, 24 for T24)
struct Vec {
    uint64_t p, m; // bit i: (1,0)=1, (0,1)=2, (0,0)=0
    bool operator==(const Vec& o) const { return p == o.p && m == o.m; }
    bool operator<(const Vec& o) const { return p != o.p ? p < o.p : m < o.m; }
};

static inline Vec v_add(Vec a, Vec b, uint64_t mask) {
    uint64_t za = ~(a.p | a.m) & mask;
    uint64_t zb = ~(b.p | b.m) & mask;
    return { ((a.p & zb) | (za & b.p) | (a.m & b.m)) & mask,
             ((a.m & zb) | (za & b.m) | (a.p & b.p)) & mask };
}
static inline Vec v_neg(Vec a) { return { a.m, a.p }; }
static inline Vec v_sub(Vec a, Vec b, uint64_t mask) { return v_add(a, v_neg(b), mask); }
static inline Vec v_sq(Vec a) { return { a.p | a.m, 0u }; }
static inline int v_get(Vec a, int i) { return ((a.p >> i) & 1) ? 1 : (((a.m >> i) & 1) ? 2 : 0); }
static inline void v_set(Vec& a, int i, int val) {
    a.p &= ~(1ull << i); a.m &= ~(1ull << i);
    if (val == 1) a.p |= (1ull << i);
    else if (val == 2) a.m |= (1ull << i);
}
static inline Vec v_norm(Vec a) {
    uint64_t nz = a.p | a.m;
    if (!nz) return {0, 0};
    int c = __builtin_ctzll(nz);
    if ((a.m >> c) & 1) return v_neg(a);
    return a;
}

struct Basis {
    int dim;
    uint8_t piv[12];
    Vec row[12];
};

static inline Vec reduce_vec(Vec v, const Basis& B, uint64_t mask) {
    for (int i = 0; i < B.dim; ++i) {
        int c = B.piv[i];
        if ((v.p >> c) & 1) v = v_sub(v, B.row[i], mask);
        else if ((v.m >> c) & 1) v = v_add(v, B.row[i], mask);
    }
    return v;
}

// Insert vector v into RREF basis B; returns false if v is in span(B)
static inline bool insert_rref(Basis& B, Vec v, uint64_t mask) {
    v = reduce_vec(v, B, mask);
    uint64_t nz = v.p | v.m;
    if (!nz) return false;
    int c = __builtin_ctzll(nz);
    if ((v.m >> c) & 1) v = v_neg(v);
    // Eliminate column c from existing rows
    for (int i = 0; i < B.dim; ++i) {
        if ((B.row[i].p >> c) & 1) B.row[i] = v_sub(B.row[i], v, mask);
        else if ((B.row[i].m >> c) & 1) B.row[i] = v_add(B.row[i], v, mask);
    }
    // Insert sorted by pivot column
    int pos = B.dim;
    while (pos > 0 && B.piv[pos - 1] > c) {
        B.piv[pos] = B.piv[pos - 1];
        B.row[pos] = B.row[pos - 1];
        --pos;
    }
    B.piv[pos] = (uint8_t)c;
    B.row[pos] = v;
    B.dim++;
    return true;
}

struct BasisKey {
    int dim;
    uint64_t h1, h2;
    Vec r[12];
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
        uint64_t v = ((uint64_t)B.row[i].p << 32) | B.row[i].m;
        h1 = (h1 ^ v) * 1099511628211ULL;
        h2 = (h2 ^ (v + 0x9e3779b97f4a7c15ULL)) * 0xbf58476d1ce4e5b9ULL;
    }
    k.h1 = h1; k.h2 = h2;
    return k;
}



struct VecHash {size_t operator()(const Vec &a) const {return a.p * 0x9e3779b97f4a7c15ULL ^ a.m * 0xbf58476d1ce4e5b9ULL;}};
// Enumerate all projective inputs modulo constants. B is RREF, first pivot 0.
vector<Vec> all_forms(const Basis& B,uint64_t mask) {
    vector<Vec> a(1,{0,0}); vector<Vec> out;
    for(int j=1;j<B.dim;j++) {
        int n=a.size(); Vec v=B.row[j];
        for(int i=0;i<n;i++) out.push_back(v_add(v,a[i],mask)); // sign normalize LAST nonzero coefficient
        for(int i=0;i<n;i++) a.push_back(v_add(v,a[i],mask));
        for(int i=0;i<n;i++) a.push_back(v_sub(a[i],v,mask));
    }
    return out;
}
vector<Basis> expand(const vector<Basis>& src,uint64_t mask) {
 unordered_set<BasisKey,BasisKeyHash> seen; vector<Basis> dst;
 for(auto& b:src) for(auto u:all_forms(b,mask)) {
    Basis n=b; if(!insert_rref(n,v_sq(u),mask)) continue;
    if(seen.insert(make_key(n)).second) dst.push_back(n);
 }
 return dst;
}
// batch classifier: for each target (24 values on H24, chart w) classify cost over base5':
//   class 3 = reachable with <=3 gates (non-tight), class 4 = cost exactly 4 (tight, writes viable V2 ids),
//   class 5 = needs >=5 gates (viable set empty, EXCLUDED at S24).
// Same expand()/make_key()/binary sieve as the pack's q3_terminal_binary (viable V2 = index in expand(expand(base))).
int main(int argc,char**argv){
 ifstream f(argv[1]); string outdir=argv[2]; int n=24,K; f>>K; uint64_t mask=(1ull<<n)-1;
 // H points
 vector<array<int,4>> Hp; for(int a=1;a<3;a++)for(int b=1;b<3;b++)for(int c=1;c<3;c++)for(int d=0;d<3;d++)Hp.push_back({a,b,c,d});
 Vec y[4]{}; for(int i=0;i<n;i++)for(int j=0;j<4;j++)v_set(y[j],i,Hp[i][j]);
 Basis b{};insert_rref(b,{mask,0},mask);for(auto v:y)insert_rref(b,v,mask);
 auto v1=expand({b},mask),v2=expand(v1,mask);
 unordered_map<BasisKey,int,BasisKeyHash> seen; vector<Basis> B3s; vector<vector<int>> kids(v2.size());
 for(size_t i=0;i<v2.size();i++)for(auto u:all_forms(v2[i],mask)){
   Basis B3=v2[i]; if(!insert_rref(B3,v_sq(u),mask))continue; auto key=make_key(B3);
   auto it=seen.find(key); int id; if(it==seen.end()){id=B3s.size();seen.emplace(key,id);B3s.push_back(B3);}else id=it->second;
   kids[i].push_back(id);
 }
 cerr<<"V1="<<v1.size()<<" V2="<<v2.size()<<" V3="<<B3s.size()<<endl;
 for(int k=0;k<K;k++){
  string id;f>>id;Vec t{};for(int j=0;j<n;j++){int a;f>>a;v_set(t,j,a);}
  int cls=5; long long viable3=0; vector<char> ok(B3s.size(),0);
  for(size_t q=0;q<B3s.size();q++){auto r=reduce_vec(t,B3s[q],mask); if(!(r.p|r.m)){cls=3;break;}}
  if(cls!=3){
   for(size_t q=0;q<B3s.size();q++){const Basis&B3=B3s[q];auto tt=v_norm(reduce_vec(t,B3,mask));
    Vec sums[256]; sums[0]={0,0};
    for(int j=0;j<B3.dim;j++)for(int p=0;p<(1<<j);p++)sums[p+(1<<j)]=v_add(sums[p],B3.row[j],mask);
    bool good=false;
    for(int sign=0;sign<2&&!good;sign++){
     Vec residual=sign?v_neg(tt):tt;
     for(int p=0;p<(1<<B3.dim)&&!good;p++){
      Vec w=v_add(sums[p],residual,mask);
      if(w.m||!w.p)continue;
      Vec roots[128]; int nr=1;bool first=true;roots[0]={0,0};
      for(int j=0;j<B3.dim;j++)if((p>>j)&1){
       if(first){roots[0]=B3.row[j];first=false;}
       else{for(int kk=0;kk<nr;kk++){Vec v=roots[kk];roots[kk]=v_add(v,B3.row[j],mask);roots[nr+kk]=v_sub(v,B3.row[j],mask);}nr*=2;}
      }
      for(int kk=0;kk<nr;kk++)if(v_sq(roots[kk])==w){good=true;break;}
     }
    }
    if(good){ok[q]=1;viable3++;}
   }
   if(viable3)cls=4;
  }
  int viable2=0; vector<int> alive;
  if(cls==4)for(size_t i=0;i<v2.size();i++){bool g=false;for(int q:kids[i])if(ok[q]){g=true;break;}if(g){alive.push_back((int)i);}}
  viable2=alive.size();
  if(cls==4){ofstream o(outdir+"/"+id+".ids");for(int i:alive)o<<i<<"\n";}
  cout<<id<<" class="<<cls<<" viableV3="<<viable3<<" viableV2="<<viable2<<endl;
 }
}
