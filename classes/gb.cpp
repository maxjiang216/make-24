// Reduced Groebner bases over Q (fraction-free over Z, primitive polynomials), port of sympy's _buchberger:
// Buchberger with Gebauer-Moeller criteria and normal selection (Becker-Weispfenning, GROEBNERNEWS2, p.232).
// Monomials: up to 8 variables, exponents < 128, packed one byte per variable (variable 0 in the top byte).
// I/O (stdin -> stdout, any number of systems):  "n order m" (order lex|grevlex), then m polynomials, each
// "t" followed by t lines "coef e0 .. e(n-1)". Output: "k" then k polynomials in the same format (reduced basis,
// sorted by leading monomial descending, each primitive with positive leading coefficient). Then "end".
#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std;
typedef uint64_t M;
static int NV; static bool LEX; static size_t MAXT=200000, MAXBITS=20000; struct Fail{};
static inline int ex(M m,int i){return (m>>(8*(7-i)))&0xff;}
static inline uint64_t key(M m){            // larger key = larger monomial
  if(LEX) return m;
  uint64_t deg=0,k=0; for(int i=0;i<NV;i++)deg+=ex(m,i);
  for(int i=NV-1;i>=0;i--)k=(k<<6)|(63-min(63,ex(m,i)));   // reverse lex part (exponents < 64 in grevlex)
  return (deg<<48)|k;
}
static inline bool mdiv(M a,M b){        // a | b
  const M H=0x8080808080808080ULL; return (((b|H)-a)&H)==H;
}
static inline M mlcm(M a,M b){M r=0;for(int i=0;i<8;i++){M x=(a>>(8*i))&0xff,y=(b>>(8*i))&0xff;r|=max(x,y)<<(8*i);}return r;}
struct T{M m; uint64_t k; mpz_class c;};
typedef vector<T> P;                         // terms sorted by key descending
static void sortp(P&p){sort(p.begin(),p.end(),[](const T&x,const T&y){return x.k>y.k;});}
static void prim(P&p){
  if(p.empty())return; mpz_class g=0; for(auto&t:p){mpz_gcd(g.get_mpz_t(),g.get_mpz_t(),t.c.get_mpz_t()); if(g==1)break;}
  if(p[0].c<0)g=-g; if(g!=1)for(auto&t:p)mpz_divexact(t.c.get_mpz_t(),t.c.get_mpz_t(),g.get_mpz_t());
}
// r = a*p - b*(mono*q)
static P axpy(const mpz_class&a,const P&p,const mpz_class&b,M mono,const P&q){
  P r; r.reserve(p.size()+q.size()); size_t i=0,j=0;
  while(i<p.size()||j<q.size()){
    if(j<q.size()){M m=q[j].m+mono; uint64_t k=key(m);
      if(i<p.size()&&p[i].k==k){mpz_class c=a*p[i].c-b*q[j].c; if(c!=0)r.push_back({m,k,c}); i++;j++;continue;}
      if(i>=p.size()||p[i].k<k){r.push_back({m,k,-b*q[j].c}); j++; continue;}
    }
    r.push_back({p[i].m,p[i].k,a*p[i].c}); i++;
  }
  return r;
}
// full reduction of h by the list G (in the given order), fraction-free; result primitive
static P rem(P h,const vector<const P*>&G){
  P r; mpz_class scale=1;
  while(!h.empty()){
    const P*g=nullptr; for(auto q:G) if(mdiv((*q)[0].m,h[0].m)){g=q;break;}
    if(!g){ r.push_back(h[0]); h.erase(h.begin()); continue; }
    mpz_class a=(*g)[0].c, b=h[0].c, gg; mpz_gcd(gg.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t()); a/=gg; b/=gg;
    M mono=h[0].m-(*g)[0].m;
    P hn=axpy(a,h,b,mono,*g);                 // leading term cancels
    if(a!=1) for(auto&t:r)t.c*=a;
    h.swap(hn);
    if(h.size()>0 && (h.size()&7)==0){       // keep coefficients small: divide h and r by common content
      mpz_class c=0; for(auto&t:h)mpz_gcd(c.get_mpz_t(),c.get_mpz_t(),t.c.get_mpz_t());
      for(auto&t:r)mpz_gcd(c.get_mpz_t(),c.get_mpz_t(),t.c.get_mpz_t());
      if(c>1){for(auto&t:h)mpz_divexact(t.c.get_mpz_t(),t.c.get_mpz_t(),c.get_mpz_t());for(auto&t:r)mpz_divexact(t.c.get_mpz_t(),t.c.get_mpz_t(),c.get_mpz_t());}
    }
  }
  sortp(r); prim(r);
  if(r.size()>MAXT)throw Fail(); for(auto&t:r)if(mpz_sizeinbase(t.c.get_mpz_t(),2)>MAXBITS)throw Fail();
  return r;
}
static P spoly(const P&f,const P&g){
  M L=mlcm(f[0].m,g[0].m); mpz_class a=g[0].c,b=f[0].c,gg; mpz_gcd(gg.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t()); a/=gg;b/=gg;
  // a*(L/lf)*f - b*(L/lg)*g
  P zero; P x=axpy(1,zero,-a,L-f[0].m,f); return axpy(1,x,b,L-g[0].m,g);
}
static bool same(const P&a,const P&b){if(a.size()!=b.size())return false;for(size_t i=0;i<a.size();i++)if(a[i].m!=b[i].m||a[i].c!=b[i].c)return false;return true;}
static vector<P> buchberger(vector<P> f){
  if(f.empty())return {};
  vector<P> f1=f;
  while(true){ f=f1; f1.clear();
    for(size_t i=0;i<f.size();i++){ vector<const P*> G; for(size_t j=0;j<i;j++)G.push_back(&f[j]); P r=rem(f[i],G); if(!r.empty())f1.push_back(r);}
    bool eq=f.size()==f1.size(); for(size_t i=0;eq&&i<f.size();i++)eq=same(f[i],f1[i]); if(eq)break; }
  vector<P> F=f; set<int> G; set<pair<int,int>> CP; vector<int> todo(F.size()); iota(todo.begin(),todo.end(),0);
  auto LM=[&](int i){return F[i][0].m;};
  auto update=[&](int ih){
    M mh=LM(ih); vector<int> C(G.begin(),G.end()); set<pair<int,int>> D;
    while(!C.empty()){ int ig=C.back(); C.pop_back(); M mg=LM(ig), L=mlcm(mh,mg);
      auto ld=[&](int ip){return mdiv(mlcm(mh,LM(ip)),L);};
      bool ok=(mh+mg==L); if(!ok){ok=true; for(int x:C)if(ld(x)){ok=false;break;} if(ok)for(auto&pr:D)if(ld(pr.second)){ok=false;break;}}
      if(ok)D.insert({ih,ig}); }
    set<pair<int,int>> E; for(auto&pr:D){M mg=LM(pr.second); if(mh+mg!=mlcm(mh,mg))E.insert(pr);}
    set<pair<int,int>> Bn; for(auto&pr:CP){M m1=LM(pr.first),m2=LM(pr.second),L=mlcm(m1,m2);
      if(!mdiv(mh,L)||mlcm(m1,mh)==L||mlcm(m2,mh)==L)Bn.insert(pr);}
    for(auto&e:E)Bn.insert(e); CP.swap(Bn);
    set<int> Gn; for(int ig:G)if(!mdiv(mh,LM(ig)))Gn.insert(ig); Gn.insert(ih); G.swap(Gn);
  };
  while(!todo.empty()){ auto it=min_element(todo.begin(),todo.end(),[&](int x,int y){return key(LM(x))<key(LM(y));}); int ih=*it; todo.erase(it); update(ih);}
  while(!CP.empty()){
    auto it=min_element(CP.begin(),CP.end(),[&](auto&p,auto&q){return key(mlcm(LM(p.first),LM(p.second)))<key(mlcm(LM(q.first),LM(q.second)));});
    auto pr=*it; CP.erase(it);
    P h=spoly(F[pr.first],F[pr.second]); sortp(h);
    vector<int> G1(G.begin(),G.end()); sort(G1.begin(),G1.end(),[&](int x,int y){return key(LM(x))<key(LM(y));});
    vector<const P*> GG; for(int g:G1)GG.push_back(&F[g]);
    P r=rem(h,GG); if(r.empty())continue; if(F.size()>5000)throw Fail();
    int idx=-1; for(size_t i=0;i<F.size();i++)if(same(F[i],r)){idx=i;break;}
    if(idx<0){F.push_back(r); idx=F.size()-1;}
    update(idx);
  }
  vector<P> out;
  for(int ig:G){ vector<const P*> GG; for(int j:G)if(j!=ig)GG.push_back(&F[j]); P r=rem(F[ig],GG); if(!r.empty())out.push_back(r);}
  sort(out.begin(),out.end(),[](const P&a,const P&b){return a[0].k>b[0].k;});
  // dedupe
  vector<P> o2; for(auto&p:out){bool d=false;for(auto&q:o2)if(same(p,q)){d=true;break;} if(!d)o2.push_back(p);} return o2;
}
int main(){
  if(getenv("GB_MAXT"))MAXT=atol(getenv("GB_MAXT")); if(getenv("GB_MAXBITS"))MAXBITS=atol(getenv("GB_MAXBITS"));
  ios::sync_with_stdio(false); string ord,tok; int n,m;
  while(cin>>n>>ord>>m>>tok){ NV=n; LEX=(ord=="lex"); vector<P> F;
    for(int i=0;i<m;i++){int t;cin>>t;P p;for(int j=0;j<t;j++){string c;cin>>c;M mm=0;for(int v=0;v<n;v++){int e;cin>>e;mm|=(M)e<<(8*(7-v));}p.push_back({mm,0,mpz_class(c)});}
      for(auto&x:p)x.k=key(x.m); sortp(p); prim(p); if(!p.empty())F.push_back(p);}
    vector<P> G; try{ G=buchberger(F); }catch(Fail&){ cout<<"fail\n"<<"end "<<tok<<endl; continue; }catch(std::bad_alloc&){ cout<<"fail\n"<<"end "<<tok<<endl; continue; }
    cout<<G.size()<<"\n"; for(auto&p:G){cout<<p.size()<<"\n";for(auto&t:p){cout<<t.c.get_str();for(int v=0;v<n;v++)cout<<" "<<ex(t.m,v);cout<<"\n";}}
    cout<<"end "<<tok<<endl; }
}
