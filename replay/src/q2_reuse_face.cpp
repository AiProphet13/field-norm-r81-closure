
#include <bits/stdc++.h>
using namespace std;
#define MUST(x) do { if (!(x)) { cerr << "FAIL " #x "\n"; abort(); } } while(0)
// MUST is assert() that is always evaluated (also with -DNDEBUG): used where the checked expression has a side effect
using U=unsigned __int128;
static inline int ctz128(U x){uint64_t lo=(uint64_t)x;return lo?__builtin_ctzll(lo):64+__builtin_ctzll((uint64_t)(x>>64));}

// Bit-sliced F3 vector up to 32 coordinates (we use 16 for H16, 24 for T24)
struct Vec {
    U p, m; // bit i: (1,0)=1, (0,1)=2, (0,0)=0
    bool operator==(const Vec& o) const { return p == o.p && m == o.m; }
    bool operator<(const Vec& o) const { return p != o.p ? p < o.p : m < o.m; }
};

static inline Vec v_add(Vec a, Vec b, U mask) {
    U za = ~(a.p | a.m) & mask;
    U zb = ~(b.p | b.m) & mask;
    return { ((a.p & zb) | (za & b.p) | (a.m & b.m)) & mask,
             ((a.m & zb) | (za & b.m) | (a.p & b.p)) & mask };
}
static inline Vec v_neg(Vec a) { return { a.m, a.p }; }
static inline Vec v_sub(Vec a, Vec b, U mask) { return v_add(a, v_neg(b), mask); }
static inline Vec v_sq(Vec a) { return { a.p | a.m, 0u }; }
static inline int v_get(Vec a, int i) { return ((a.p >> i) & 1) ? 1 : (((a.m >> i) & 1) ? 2 : 0); }
static inline void v_set(Vec& a, int i, int val) {
    a.p &= ~(U(1) << i); a.m &= ~(U(1) << i);
    if (val == 1) a.p |= (U(1) << i);
    else if (val == 2) a.m |= (U(1) << i);
}
static inline Vec v_norm(Vec a) {
    U nz = a.p | a.m;
    if (!nz) return {0, 0};
    int c = ctz128(nz);
    if ((a.m >> c) & 1) return v_neg(a);
    return a;
}

struct Basis {
    int dim;
    uint8_t piv[12];
    Vec row[12];
};

static inline Vec reduce_vec(Vec v, const Basis& B, U mask) {
    for (int i = 0; i < B.dim; ++i) {
        int c = B.piv[i];
        if ((v.p >> c) & 1) v = v_sub(v, B.row[i], mask);
        else if ((v.m >> c) & 1) v = v_add(v, B.row[i], mask);
    }
    return v;
}

// Insert vector v into RREF basis B; returns false if v is in span(B)
static inline bool insert_rref(Basis& B, Vec v, U mask) {
    v = reduce_vec(v, B, mask);
    U nz = v.p | v.m;
    if (!nz) return false;
    int c = ctz128(nz);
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
vector<Vec> all_forms(const Basis& B,U mask) {
    vector<Vec> a(1,{0,0}); vector<Vec> out;
    for(int j=1;j<B.dim;j++) {
        int n=a.size(); Vec v=B.row[j];
        for(int i=0;i<n;i++) out.push_back(v_add(v,a[i],mask)); // sign normalize LAST nonzero coefficient
        for(int i=0;i<n;i++) a.push_back(v_add(v,a[i],mask));
        for(int i=0;i<n;i++) a.push_back(v_sub(a[i],v,mask));
    }
    return out;
}
vector<Basis> expand(const vector<Basis>& src,U mask) {
 unordered_set<BasisKey,BasisKeyHash> seen; vector<Basis> dst;
 for(auto& b:src) for(auto u:all_forms(b,mask)) {
    Basis n=b; if(!insert_rref(n,v_sq(u),mask)) continue;
    if(seen.insert(make_key(n)).second) dst.push_back(n);
 }
 return dst;
}
struct Edge{int id;Vec u;};
struct BState {int rid; Basis B;};
U mask24=(U(1)<<24)-1,mask36=(U(1)<<36)-1;
Vec lift(Vec u,const Basis& B,int d){Vec r{};for(int i=0;i<d;i++){int a=v_get(u,B.piv[i]);if(a==1)r=v_add(r,B.row[i],mask36);else if(a==2)r=v_sub(r,B.row[i],mask36);}return r;}
Vec klift(Vec u,const Basis& B,int d,int a){Vec x=lift(u,B,d);for(int j=d;j<B.dim;j++){int z=a%3;a/=3;if(z==1)x=v_add(x,B.row[j],mask36);if(z==2)x=v_sub(x,B.row[j],mask36);}assert(!a);return x;}
Basis init(const vector<array<int,4>>& P,int face=-1){int n=P.size();U mask=(U(1)<<n)-1;Basis b{};insert_rref(b,{mask,0},mask);for(int j=0;j<4;j++){Vec v{};for(int i=0;i<n;i++)v_set(v,i,P[i][j]);insert_rref(b,v,mask);}if(face>=0)for(int j=0;j<3;j++)if(face&(1<<j)){Vec v{};for(int i=0;i<n;i++)v_set(v,i,(P[i][j]*P[i][j]+2)%3);insert_rref(b,v,mask);}return b;}

vector<Vec> binary_roots(const Basis& B3,Vec t){
 Vec sums[256];sums[0]={0,0};vector<Vec> out;
 for(int j=0;j<B3.dim;j++)for(int p=0;p<(1<<j);p++)sums[p+(1<<j)]=v_add(sums[p],B3.row[j],mask24);
 for(int sign=0;sign<2;sign++){
  Vec residual=sign?v_neg(t):t;
  for(int p=0;p<(1<<B3.dim);p++){
   Vec w=v_add(sums[p],residual,mask24);
   if(w.m||!w.p)continue;
   Vec roots[128];int nr=1;bool first=true;roots[0]={0,0};
   for(int j=0;j<B3.dim;j++)if((p>>j)&1){
    if(first){roots[0]=B3.row[j];first=false;}
    else{for(int k=0;k<nr;k++){Vec v=roots[k];roots[k]=v_add(v,B3.row[j],mask24);roots[nr+k]=v_sub(v,B3.row[j],mask24);}nr*=2;}
   }
   for(int k=0;k<nr;k++)if(v_sq(roots[k])==w){
    Vec u=roots[k];int c=v_get(u,B3.piv[0]);if(c==1)u=v_sub(u,{mask24,0},mask24);if(c==2)u=v_add(u,{mask24,0},mask24);
    out.push_back(v_norm(u));
   }
  }
 }
 sort(out.begin(),out.end());out.erase(unique(out.begin(),out.end()),out.end());return out;
}
int main(){
 int truth[81];ifstream f("q3_face_target.txt");for(int &v:truth)f>>v;
 vector<array<int,4>> P;for(int a=1;a<3;a++)for(int b=1;b<3;b++)for(int c=1;c<3;c++)for(int d=0;d<3;d++)P.push_back({a,b,c,d});
 auto target=[&](const vector<array<int,4>>& P){Vec v{};for(int i=0;i<(int)P.size();i++){auto y=P[i];v_set(v,i,truth[y[0]*27+y[1]*9+y[2]*3+y[3]]);}return v;};Vec t24=target(P);Basis B0=init(P);auto V1=expand({B0},mask24),V2=expand(V1,mask24);assert(V1.size()==34 && V2.size()==2791);
 vector<int> selected;ifstream s("q3_terminal_v2_ids.txt");int x;while(s>>x)selected.push_back(x);assert(!selected.empty());
 unordered_map<BasisKey,int,BasisKeyHash> id1,id2,id3;for(int i=0;i<(int)V1.size();i++)id1[make_key(V1[i])]=i;for(int i:selected)id2[make_key(V2[i])]=i;
 vector<vector<Vec>> start(V1.size());for(auto u:all_forms(B0,mask24)){Basis B=B0;if(insert_rref(B,v_sq(u),mask24))start[id1.at(make_key(B))].push_back(u);}
 vector<vector<Edge>> edge12(V1.size()),edge23(V2.size());for(int i=0;i<(int)V1.size();i++)for(auto u:all_forms(V1[i],mask24)){Basis B=V1[i];if(!insert_rref(B,v_sq(u),mask24))continue;auto it=id2.find(make_key(B));if(it!=id2.end())edge12[i].push_back({it->second,u});}
 vector<Basis> V3;vector<vector<Vec>> top;unordered_set<BasisKey,BasisKeyHash> failed;
 for(int i:selected){for(auto u:all_forms(V2[i],mask24)){Basis B=V2[i];if(!insert_rref(B,v_sq(u),mask24))continue;auto k=make_key(B);auto it=id3.find(k);if(it!=id3.end()){edge23[i].push_back({it->second,u});continue;}if(failed.count(k))continue;auto goal=v_norm(reduce_vec(t24,B,mask24));assert(goal.p|goal.m);vector<Vec> us=binary_roots(B,goal);if(us.empty()){failed.insert(k);continue;}int id=V3.size();V3.push_back(B);top.push_back(move(us));id3.emplace(k,id);edge23[i].push_back({id,u});}}
 cout<<"Independent compatible W3 count="<<V3.size()<<endl;assert(!V3.empty());
 ifstream in("q3_pilot_group.txt");int count;in>>count;assert(in.good());int excluded=0;
 for(int tt=0;tt<count;tt++){string bank;int face;in>>bank>>face;for(int &v:truth)in>>v;assert(in.good());auto check=reduce_vec(v_sub(target(P),t24,mask24),B0,mask24);assert(!(check.p|check.m));cout<<"BANK "<<bank<<endl;
 vector<char> alive(V3.size(),1);
 for(int m:{face}){
  int dimker=m==8?3:__builtin_popcount((unsigned)m), nk=dimker==1?3:dimker==2?9:27;
  auto Q=P;for(int a=0;a<3;a++)for(int b=0;b<3;b++)for(int c=0;c<3;c++)for(int d=0;d<3;d++){array<int,4> y{a,b,c,d};int zeros=0;for(int j=0;j<3;j++)if(y[j]==0)zeros|=1<<j;if((m==8&&zeros)||(__builtin_popcount((unsigned)zeros)==1&&(zeros&m)))Q.push_back(y);}assert(Q.size()==(m==8?81:24+12*dimker));
  mask36=(U(1)<<Q.size())-1;Vec t36=target(Q);Basis B036=init(Q,m==8?7:m);assert(B036.dim==5+dimker);vector<vector<Basis>> l2(V2.size());vector<unordered_set<BasisKey,BasisKeyHash>> seen2(V2.size());
  vector<char> useful2(V2.size(),0);for(int i:selected)for(auto e:edge23[i])if(alive[e.id]){useful2[i]=1;break;}
  for(int i=0;i<(int)V1.size();i++){
   bool useful=false;for(auto e:edge12[i])if(useful2[e.id])useful=true;if(!useful)continue;
   unordered_set<BasisKey,BasisKeyHash> seen1;
   for(auto u:start[i])for(int a=0;a<nk;a++){
    Basis B1=B036;Vec w=klift(u,B036,5,a);MUST(insert_rref(B1,v_sq(w),mask36));if(!seen1.insert(make_key(B1)).second)continue;
    for(auto e:edge12[i])if(useful2[e.id])for(int c=0;c<nk;c++){
      Basis B2=B1;auto w2=klift(e.u,B1,6,c);MUST(insert_rref(B2,v_sq(w2),mask36));if(seen2[e.id].insert(make_key(B2)).second)l2[e.id].push_back(B2);
    }
   }
  }
  vector<char> next(V3.size(),0);long long trials=0,total2=0;for(int i:selected)if(useful2[i]){
   total2+=l2[i].size();for(auto e:edge23[i])if(alive[e.id]&&!next[e.id])for(auto& B2:l2[i]){
    if(next[e.id])break;for(int c=0;c<nk;c++){
      Basis B3=B2;auto w=klift(e.u,B2,7,c);MUST(insert_rref(B3,v_sq(w),mask36));++trials;
      auto g=v_norm(reduce_vec(t36,B3,mask36));assert(g.p|g.m);
      for(auto v:top[e.id]){
       for(int a=0;a<nk;a++){auto w4=klift(v,B3,8,a);if(v_norm(reduce_vec(v_sq(w4),B3,mask36))==g){next[e.id]=1;break;}}if(next[e.id])break;
      }if(next[e.id])break;
    }
   }
  }
  alive.swap(next);int cnt=accumulate(alive.begin(),alive.end(),0);cout<<"face_mask="<<m<<" compatible shared W3="<<cnt<<" lifted W2="<<total2<<" trials="<<trials<<endl;if(!cnt){cout<<"EXCLUDED "<<bank<<" by empty W3 intersection"<<endl;excluded++;break;}
 }
 if(accumulate(alive.begin(),alive.end(),0))cout<<"H36_HIT "<<bank<<" requires explicit witness recovery"<<endl;
 }
 cout<<"GROUP EXCLUDED "<<excluded<<" / "<<count<<endl;
}
