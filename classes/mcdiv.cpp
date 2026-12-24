// Monte Carlo witnesses for formula sets with division (evidence, not proof; every witness is exact).
// usage: ./mcdiv IN OUT_SETS OUT_SIGS G KX THREADS [CAP]
// IN: one set per line, formula indices (first two generate the points, all are checked); text after '#' ignored.
// For each set and each choice of two fixed coordinates (6 choices), the fixed pair runs over V x V with
// V = {1..G} u {576k-1, 576k, 576k+1 : k=1..KX} u {geometric values G..10^6}. Each formula is linear in every
// variable (f.txt: numerator/denominator multilinear), so h = num - 24 den is bilinear in the two free variables:
// eliminating one leaves a quadratic, whose integer roots are exact (int128, GMP fallback). Every positive point is
// checked with the formula trees in exact rationals (division by zero anywhere = not a solution). Then all 1170
// formulas are evaluated (h mod a 61-bit prime as filter, exact tree check on zeros) -> the full solution set.
// OUT_SETS: "i j .. | wit N | sigs id id .."   OUT_SIGS: "id | a b c d | k | indices"
#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std; typedef long long ll; typedef __int128 LL; typedef unsigned long long ull; typedef unsigned __int128 ULL;
static int n; static vector<string> nm; static vector<array<ll,32>> F;
static const ull PR = 2305843009213693951ull; // 2^61-1
static ull mulm(ull a, ull b){ ULL z=(ULL)a*b; ull lo=(ull)(z&PR), hi=(ull)(z>>61); ull r=lo+hi; if(r>=PR) r-=PR; return r; }
static ull modp(LL x){ LL r=x%(LL)PR; if(r<0) r+=PR; return (ull)r; }
// ---- formula trees in postfix: 0..3 = variable, -1..-4 = + - * /
static vector<vector<int>> code;
static void parse(const string&s, size_t&i, vector<int>&out){
  if(s[i]=='('){ i++; parse(s,i,out); char op=s[i++]; parse(s,i,out); i++; out.push_back(op=='+'?-1:op=='-'?-2:op=='*'?-3:-4); }
  else { out.push_back(s[i]-'a'); i++; }
}
static mpz_class toz(LL x){ bool neg=x<0; ULL u=neg?(ULL)(-x):(ULL)x; mpz_class r((unsigned long)(u>>64)); r<<=64; r+=mpz_class((unsigned long)(ull)u); return neg?-r:r; }
static LL fromz(const mpz_class&y){ // |y| < 2^100
  unsigned char buf[16]={0}; size_t cnt=0; mpz_export(buf,&cnt,-1,1,0,0,y.get_mpz_t()); ULL u; memcpy(&u,buf,16); return sgn(y)<0?-(LL)u:(LL)u; }
static string tos(LL x){ return toz(x).get_str(); }
// exact value == 24 (false on any division by zero)
static bool is24(int k, const mpq_class v[4]){
  mpq_class st[8]; int sp=0;
  for(int t: code[k]){
    if(t>=0){ st[sp++]=v[t]; continue; }
    mpq_class y=st[--sp], &x=st[sp-1];
    if(t==-1) x+=y; else if(t==-2) x-=y; else if(t==-3) x*=y; else { if(sgn(y)==0) return false; x/=y; }
  }
  return st[0]==24;
}
// ---- integer roots of A y^2 + B y + C (not all zero), y >= 1
static void roots_z(mpz_class A, mpz_class B, mpz_class C, vector<LL>&out){
  auto push=[&](const mpz_class&y){ if(y>=1 && mpz_sizeinbase(y.get_mpz_t(),2)<=100){ // fits LL
      out.push_back(fromz(y));} };
  if(A==0){ if(B==0) return; if(C%B==0) push(-C/B); return; }
  mpz_class D=B*B-4*A*C; if(D<0) return; mpz_class s=sqrt(D); if(s*s!=D) return;
  for(int e=-1;e<=1;e+=2){ mpz_class num=-B+e*s, den=2*A; if(num%den==0) push(num/den); if(s==0) break; }
}
static LL isqrt128(LL D){ LL r=(LL)sqrtl((long double)D); while(r>0&&r*r>D) r--; while((r+1)*(r+1)<=D) r++; return r; }
static void roots(LL A, LL B, LL C, vector<LL>&out){
  const LL LIM=(LL)1<<60;
  auto big=[&](LL x){ return x>LIM||x<-LIM; };
  if(big(A)||big(B)||big(C)){ roots_z(toz(A),toz(B),toz(C),out); return; }
  if(A==0){ if(B==0) return; if(C%B==0){ LL y=-C/B; if(y>=1) out.push_back(y);} return; }
  LL D=B*B-4*A*C; if(D<0) return; LL s=isqrt128(D); if(s*s!=D) return;
  for(int e=-1;e<=1;e+=2){ LL num=-B+e*s, den=2*A; if(num%den==0){ LL y=num/den; if(y>=1) out.push_back(y);} if(s==0) break; }
}
// ---- signatures
struct Hs{ size_t operator()(const vector<short>&v)const{ size_t h=v.size(); for(short x:v) h=(h^x)*0x9E3779B97F4A7C15ull, h^=h>>29; return h; } };
static unordered_map<vector<short>,int,Hs> sigid; static vector<pair<array<LL,4>,vector<short>>> sigs; static mutex mu;
int main(int ac, char**av){
  if(ac<7){ fprintf(stderr,"usage: ./mcdiv IN OUT_SETS OUT_SIGS G KX THREADS [CAP]\n"); return 1; }
  int G=atoi(av[4]), KX=atoi(av[5]), NT=atoi(av[6]); ll CAP=ac>7?atoll(av[7]):5000; const int SY=30;
  { ifstream in("f.txt"); in>>n; nm.resize(n); F.resize(n); code.resize(n);
    for(int k=0;k<n;k++){ in>>nm[k]; for(auto&x:F[k]) in>>x; size_t i=0; parse(nm[k],i,code[k]); } }
  // h coefficients (num - 24 den) per monomial mask (bit0 a, bit1 b, bit2 c, bit3 d), and mod PR
  vector<array<ll,16>> H(n); vector<array<ull,16>> Hm(n);
  for(int k=0;k<n;k++) for(int m=0;m<16;m++){ H[k][m]=F[k][m]-24*F[k][m+16]; Hm[k][m]=modp(H[k][m]); }
  // sanity: tree vs coefficients at a random point
  { mt19937_64 rg(1); for(int k=0;k<n;k++){ ll v[4]; for(auto&x:v) x=rg()%97+1; mpq_class q[4]; for(int i=0;i<4;i++) q[i]=(long)v[i];
      // value of num/den
      mpz_class N=0,D=0; for(int m=0;m<16;m++){ mpz_class t=1; for(int i=0;i<4;i++) if(m>>i&1) t*=(long)v[i]; N+=(long)F[k][m]*t; D+=(long)F[k][m+16]*t; }
      mpq_class st[8]; int sp=0; bool ok=true;
      for(int t: code[k]){ if(t>=0){ st[sp++]=q[t]; continue; } mpq_class y=st[--sp],&x=st[sp-1];
        if(t==-1)x+=y; else if(t==-2)x-=y; else if(t==-3)x*=y; else { if(sgn(y)==0){ok=false;break;} x/=y; } }
      if(ok && D!=0 && [&]{mpq_class r(N,D); r.canonicalize(); return st[0]!=r;}()){ fprintf(stderr,"tree/coef mismatch %d %s\n",k,nm[k].c_str()); return 1; } } }
  vector<ll> V; for(int v=1;v<=G;v++) V.push_back(v);
  for(int k=1;k<=KX;k++) for(int e=-1;e<=1;e++) V.push_back(576LL*k+e);
  for(double x=G*1.4; x<=1e6; x*=1.4) V.push_back((ll)x);
  sort(V.begin(),V.end()); V.erase(unique(V.begin(),V.end()),V.end());
  vector<vector<int>> S; vector<string> raw;
  { ifstream in(av[1]); string l; while(getline(in,l)){ auto h=l.find('#'); string s=l.substr(0,h); istringstream is(s); vector<int> v; int x; while(is>>x) v.push_back(x); if(v.size()>=2){ S.push_back(v); raw.push_back(s);} } }
  fprintf(stderr,"%zu sets, |V| = %zu\n",S.size(),V.size());
  vector<string> outl(S.size()); atomic<size_t> job{0}, done{0}; atomic<ll> nsolve{0};
  auto work=[&]{
    vector<LL> ys; ll lsolve=0;
    for(size_t q; (q=job++)<S.size(); ){
      auto&Sx=S[q]; int f1=Sx[0], f2=Sx[1];
      set<array<LL,4>> wit; set<int> ids;
      auto take=[&](const array<LL,4>&w){
        if((ll)wit.size()>=CAP) return; for(LL x:w) if(x<1) return;
        if(wit.count(w)) return;
        mpq_class qv[4]; for(int i=0;i<4;i++) qv[i]=mpq_class(toz(w[i]));
        for(int k: Sx) if(!is24(k,qv)) return;
        wit.insert(w);
        ull wm[4]; for(int i=0;i<4;i++) wm[i]=modp(w[i]);
        ull mono[16]; for(int m=0;m<16;m++){ ull t=1; for(int i=0;i<4;i++) if(m>>i&1) t=mulm(t,wm[i]); mono[m]=t; }
        vector<short> sg;
        for(int k=0;k<n;k++){ ull s=0; for(int m=0;m<16;m++){ s+=mulm(Hm[k][m],mono[m]); if(s>=PR) s-=PR; } if(s==0 && is24(k,qv)) sg.push_back(k); }
        lock_guard<mutex> g(mu); auto it=sigid.find(sg); int id;
        if(it==sigid.end()){ id=sigs.size(); sigid[sg]=id; sigs.push_back({w,sg}); } else id=it->second;
        ids.insert(id);
      };
      for(int i=0;i<4 && (ll)wit.size()<CAP;i++) for(int j=i+1;j<4 && (ll)wit.size()<CAP;j++){
        int fr[2], nf=0; for(int z=0;z<4;z++) if(z!=i&&z!=j) fr[nf++]=z; int X=fr[0], Y=fr[1];
        for(ll u: V){ if((ll)wit.size()>=CAP) break; for(ll w: V){
          // coefficients p xy + q x + r y + s for both formulas
          ll c1[4]={0,0,0,0}, c2[4]={0,0,0,0};
          for(int m=0;m<16;m++){ ll t=1; if(m>>i&1) t*=u; if(m>>j&1) t*=w; int slot=(m>>X&1)*2+(m>>Y&1); // 3:xy 2:x 1:y 0:1
            c1[slot]+=H[f1][m]*t; c2[slot]+=H[f2][m]*t; }
          LL p1=c1[3],q1=c1[2],r1=c1[1],s1=c1[0],p2=c2[3],q2=c2[2],r2=c2[1],s2=c2[0];
          lsolve++;
          LL A=r1*p2-r2*p1, B=r1*q2+s1*p2-r2*q1-s2*p1, C=s1*q2-s2*q1;
          auto finish=[&](LL y){ array<LL,4> pt; pt[i]=u; pt[j]=w; pt[Y]=y;
            const LL YL=(LL)1<<40;
            if(y>YL){ // big root: exact in GMP
              mpz_class Z=toz(y), A1=toz(p1)*Z+toz(q1), B1=-(toz(r1)*Z+toz(s1)), A2=toz(p2)*Z+toz(q2), B2=-(toz(r2)*Z+toz(s2));
              auto put=[&](const mpz_class&x){ if(x>=1 && mpz_sizeinbase(x.get_mpz_t(),2)<=100){ pt[X]=fromz(x); take(pt);} };
              if(A1!=0){ if(B1%A1==0) put(B1/A1); } else if(A2!=0){ if(B2%A2==0) put(B2/A2); }
              else if(B1==0&&B2==0){ for(LL x=1;x<=SY;x++){ pt[X]=x; take(pt);} }
              return; }
            LL a1=p1*y+q1, b1=-(r1*y+s1), a2=p2*y+q2, b2=-(r2*y+s2);
            if(a1!=0){ if(b1%a1==0){ pt[X]=b1/a1; take(pt);} }
            else if(a2!=0){ if(b2%a2==0){ pt[X]=b2/a2; take(pt);} }
            else if(b1==0&&b2==0){ for(LL x=1;x<=SY;x++){ pt[X]=x; take(pt);} } };
          if(A==0&&B==0&&C==0){ for(LL y=1;y<=SY;y++) finish(y); continue; }
          ys.clear(); roots(A,B,C,ys); for(LL y: ys) finish(y);
        } }
      }
      string o=raw[q]+"| wit "+to_string(wit.size())+" | sigs"; for(int id: ids) o+=" "+to_string(id);
      outl[q]=o; size_t d=++done; if(d%200==0) fprintf(stderr,"done %zu\n",d);
    }
    nsolve+=lsolve;
  };
  vector<thread> th; for(int t=0;t<NT;t++) th.emplace_back(work); for(auto&t:th) t.join();
  { ofstream o(av[2]); for(auto&l: outl) o<<l<<"\n"; }
  { ofstream o(av[3]); for(size_t id=0; id<sigs.size(); id++){ auto&[w,sg]=sigs[id];
      o<<id<<" | "<<tos(w[0])<<" "<<tos(w[1])<<" "<<tos(w[2])<<" "<<tos(w[3])<<" | "<<sg.size()<<" |"; for(short k: sg) o<<" "<<k; o<<"\n"; } }
  fprintf(stderr,"solves %lld, signatures %zu\n",(ll)nsolve,sigs.size());
}
