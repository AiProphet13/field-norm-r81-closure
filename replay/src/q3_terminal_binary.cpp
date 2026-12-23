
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
int main(int argc,char**argv){
 ifstream f(argc>2?argv[2]:"q3.txt");int n,k;f>>n>>k;uint64_t mask=(1ull<<n)-1; Vec y[4]{}; int a;
 for(int i=0;i<n;i++)for(int j=0;j<4;j++){f>>a;v_set(y[j],i,a);}
 Basis b{};insert_rref(b,{mask,0},mask);for(auto v:y)insert_rref(b,v,mask);
 Vec target={0,0};string wanted=argc>1?argv[1]:"q3-0-6-17";
 for(int i=0;i<k;i++){string id;int wt;f>>id>>wt;Vec t{};for(int j=0;j<n;j++){f>>a;v_set(t,j,a);}if(id==wanted)target=t;}
 assert(target.p|target.m);auto v1=expand({b},mask),v2=expand(v1,mask);
 unordered_map<BasisKey,bool,BasisKeyHash> seen; long long candidates=0,hit3=0,hit2=0; vector<int> alive;
 for(size_t i=0;i<v2.size();i++){auto& B2=v2[i];bool good=false;
  for(auto u:all_forms(B2,mask)){
   Basis B3=B2;if(!insert_rref(B3,v_sq(u),mask))continue;auto key=make_key(B3);auto it=seen.find(key);
   if(it!=seen.end()){if(it->second)good=true;continue;}
   ++candidates;auto t=v_norm(reduce_vec(target,B3,mask));assert(t.p|t.m);
   bool ok=false;
   // Binary coset sieve: points at RREF pivots of an actual square are 0/1.
   // For either sign of residual, extend every binary pivot assignment, reject any non-binary entry.
   // A square root, if present in B3, has nonzero pivot entries exactly at the binary ones.
   Vec sums[256]; sums[0]={0,0};
   for(int j=0;j<B3.dim;j++)for(int p=0;p<(1<<j);p++)sums[p+(1<<j)]=v_add(sums[p],B3.row[j],mask);
   for(int sign=0;sign<2&&!ok;sign++){
    Vec residual=sign?v_neg(t):t;
    for(int p=0;p<(1<<B3.dim)&&!ok;p++){
     Vec w=v_add(sums[p],residual,mask);
     if(w.m||!w.p)continue;
     Vec roots[128]; int nr=1;bool first=true;roots[0]={0,0};
     for(int j=0;j<B3.dim;j++)if((p>>j)&1){
      if(first){roots[0]=B3.row[j];first=false;}
      else{for(int k=0;k<nr;k++){Vec v=roots[k];roots[k]=v_add(v,B3.row[j],mask);roots[nr+k]=v_sub(v,B3.row[j],mask);}nr*=2;}
     }
     for(int k=0;k<nr;k++)if(v_sq(roots[k])==w){ok=true;break;}
    }
   }
   seen.emplace(key,ok);if(ok){++hit3;good=true;}
   if(candidates%50000==0)cout<<"V3="<<candidates<<" hit3="<<hit3<<" V2="<<i<<endl;
  }
  if(good){++hit2;alive.push_back(i);}
 }
 cout<<wanted<<" V3 total="<<candidates<<" viable V3="<<hit3<<" viable V2="<<hit2<<" / "<<v2.size()<<endl;
 ofstream o(argc>3?argv[3]:"q3_terminal_binary_v2_ids.txt");for(int i:alive)o<<i<<"\n";
}
