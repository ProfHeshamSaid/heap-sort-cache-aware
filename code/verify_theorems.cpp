// verify_theorems.cpp -- checks the exact-count theorems of Section V.
#include "sorts_ext.hpp"
#include <cstdio>
#include <numeric>
Counters C; double now_sec(){return 0;} std::vector<uint32_t> g_perm_id,g_perm_rnd;
typedef unsigned long long U;
static U S(U n){U s=0;for(U m=1;m<=n;m++)s+=__builtin_popcountll(m)-1;return s;}
static U F(U n){U s=0;for(U m=1;m<=n;m++)s+=63-__builtin_clzll(m);return s;}
static U cnt(std::vector<uint32_t>a,int alg){C.reset();std::vector<uint32_t>r=a;std::sort(r.begin(),r.end());(alg==0?bhs_fast:alg==1?bhs_pool:bhs_compact)(a.data(),a.size(),nullptr);if(a!=r){puts("BAD");exit(1);}return C.cmp;}
// worst-case construction: start from a one-node heap and un-extract
struct T{uint32_t key;int deg;std::vector<T*>ch;}; // ch[j] = child of degree j
static void emit(T*t,std::vector<uint32_t>&o){ // insertion order that rebuilds t: older half first
  if(t->deg==0){o.push_back(t->key);return;}
  T*c=t->ch.back();t->ch.pop_back();t->deg--;emit(t,o);emit(c,o);t->ch.push_back(c);t->deg++;}
static std::vector<uint32_t> worst(U n){
  std::vector<T*> H(64,nullptr); H[0]=new T{(uint32_t)n,0,{}};
  for(U m=2;m<=n;m++){ // build heap of m nodes whose EXTRACT-MIN (from the largest tree) gives H
    int k=63-__builtin_clzll(m);U r=m-(1ULL<<k);
    std::vector<T*>c(k,nullptr),R(64,nullptr);
    // forward: add children (degrees 0..k-1) to R (bits of r) like binary addition. reverse from the top.
    // carries: carry into degree j+1 iff j>=t, t = lowest set bit of r (r>0)
    if(r==0){for(int j=0;j<k;j++)c[j]=H[j];}
    else{int t=__builtin_ctzll(r);
      for(int j=0;j<t;j++)c[j]=H[j];
      T*carry=H[k]; // result of carry out of degree k-1
      for(int j=k-1;j>=t;j--){ // split carry (degree j+1) into two trees of degree j
        T*b=carry->ch.back();carry->ch.pop_back();carry->deg--;T*a=carry;
        bool rb=(r>>j)&1;
        if(j==t){R[j]=a;c[j]=b;}
        else if(rb){R[j]=a;c[j]=b;carry=H[j];} // three trees: carry stays, a and b were linked
        else {c[j]=a;carry=b;}
      }}
    T*x=new T{(uint32_t)(n-m+1),k,c};
    R[k]=x;H=R;
  }
  std::vector<uint32_t>o;for(int j=63;j>=0;j--)if(H[j])emit(H[j],o);return o;}
int main(){
  // exhaustive extremes
  for(int n=1;n<=9;n++){std::vector<uint32_t>p(n);std::iota(p.begin(),p.end(),1);U mx=0,mn=~0ULL;double sum=0,c=0;
    do{U v=cnt(p,0);mx=std::max(mx,v);mn=std::min(mn,v);sum+=v;c++;}while(std::next_permutation(p.begin(),p.end()));
    double e=0;for(U m=1;m<=(U)n;m++)for(int k=0;k<20;k++)if(m>>k&1)e+=k*double(1ULL<<k)/m;
    printf("n=%d max=%llu formula=%llu min=%llu formula=%llu mean=%.6f formula=%.6f\n",n,mx,S(n)+F(n),mn,S(n)+n-__builtin_popcount(n),sum/c,S(n)+e);}
  bool ok=true;for(U n=1;n<=600;n++){auto w=worst(n);U f=S(n)+F(n);for(int a=0;a<3;a++)if(cnt(w,a)!=f){ok=false;printf("worst mismatch n=%llu alg %d got %llu want %llu\n",n,a,cnt(w,a),f);break;}if(!ok)break;}
  for(U n:{5000ULL,100000ULL,1000000ULL}){auto w=worst(n);bool k=cnt(w,0)==S(n)+F(n)&&cnt(w,1)==S(n)+F(n);auto z=w;C.reset();hs_clrs(z.data(),n);printf("worst n=%llu ok=%d %.4f nlgn; HS-C on it %.4f\n",n,k,(S(n)+F(n))/(n*__builtin_log2(n)),C.cmp/(n*__builtin_log2(n)));}
  printf("worst all n<=600: %d\n",ok);
  ok=true;for(U n=1;n<=3000;n++){std::vector<uint32_t>d(n);for(U i=0;i<n;i++)d[i]=n-i;for(int a=0;a<3;a++)ok&=cnt(d,a)==S(n)+n-__builtin_popcountll(n);}printf("descending ok %d\n",ok);
  for(auto v:{std::vector<uint32_t>{5,1,1,1},{3,3,2,2,1,1,1,1}}){cnt(v,0);U a=C.link-v.size()+__builtin_popcount(v.size());cnt(v,1);printf("ties: Lx fast=%llu union=%llu\n",a,(U)(C.link-v.size()+__builtin_popcount(v.size())));}
  for(U n:{1000ULL,100000ULL,1000000ULL,4000000ULL}){double e=0;for(U m=1;m<=n;m++)for(int k=0;k<40;k++)if(m>>k&1)e+=k*double(1ULL<<k)/m;
    printf("n=%llu E=%.1f (%.5f nlgn) S=%llu worst %.5f best %.5f\n",n,S(n)+e,(S(n)+e)/(n*__builtin_log2(n)),S(n),(S(n)+F(n))/(n*__builtin_log2(n)),(S(n)+n)/(n*__builtin_log2(n)));}
}
