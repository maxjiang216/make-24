// Exact branch-and-certify prover for systems {f=24 : f in S} over positive integers.
// usage: ./prove THREADS NODELIMIT < file   (each line: indices of formulas in f.txt)
// Output per line: 1 impossible (proved), 2 solvable (point printed), 0 undecided.
// Node: each number is an affine form in parameters t>=0 (integers). Root: x_i=1+t_i; then
// the 75 weak orderings as chains with integer gaps (0 or 1+t). Branches close by
//  - an equation with all coefficients of one sign and nonzero constant,
//  - gcd of nonconstant coefficients not dividing the constant,
//  - a Farkas certificate (exact simplex, re-verified),
//  - exact root finding when one parameter is left.
#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std; typedef mpz_class Z; typedef mpq_class Q; const int NP=7; typedef array<Z,NP+1> Af; // const + NP params
typedef map<int,Z> Po; // key = sum e_i*8^i
int n; vector<string> nm; typedef array<long,16> ML0; vector<ML0> H; atomic<long> ncert{0};
typedef array<long,16> ML; vector<ML> NUM; // f = NUM/(+-1) when f is division-free, else NUM[k] all 0
// All ways to write "p = v" (integers) as simpler equations: if p=u(A)*w(B) on disjoint
// variables, then u=k, w=v/k for a divisor k of v. Recursive.
static vector<vector<ML>> fac(const ML&p,long v){
 for(int A=1;A<8;A++){int Bm=15^A;bool ua=false,ub=false;for(int m=0;m<16;m++)if(p[m]){if(m&A)ua=true;if(m&Bm)ub=true;}if(!ua||!ub||v==0)continue;
  int m0=-1;for(int m=0;m<16;m++)if(p[m]&&(m0<0||labs(p[m])<labs(p[m0])))m0=m;if(labs(p[m0])!=1)continue;int a0=m0&A,b0=m0&Bm;ML u{},w{};
  for(int m=0;m<16;m++){if(!(m&Bm))u[m]=p[m|b0]*p[m0];if(!(m&A))w[m]=p[m|a0];} // p = u*w iff rank one
  bool ok=true;for(int m=0;m<16&&ok;m++)ok=p[m]==u[m&A]*w[m&Bm];if(!ok)continue;(void)a0;
  bool uc=true,wc=true;for(int m=1;m<16;m++){if(u[m])uc=false;if(w[m])wc=false;}if(uc||wc)continue;
  vector<vector<ML>> r;for(long k=1;k<=labs(v);k++)if(v%k==0)for(long g:{k,-k})for(auto&x:fac(u,g))for(auto&y:fac(w,v/g)){auto z=x;z.insert(z.end(),y.begin(),y.end());r.push_back(z);}return r;}
 ML h=p;h[0]-=v;return {{h}};}
static vector<vector<ML>> alts(int k){for(long c:NUM[k])if(c)return fac(NUM[k],24);return {{H[k]}};}
// Consequence p=0 (p = sum/difference of two equations): if pi*p = u(A)*w(B) - S for integer
// polynomials u,w on disjoint variables, return the cases u=k,w=S/k (or u=0 | w=0 when S=0).
static bool derived(ML p,vector<vector<ML>>&out){long g=0;for(long c:p)g=__gcd(g,labs(c));if(!g)return false;for(long&c:p)c/=g;bool found=false;
 for(int A=1;A<8;A++){int Bm=15^A;int m0=-1;for(int m=0;m<16;m++)if(p[m]&&(m&A)&&(m&Bm)&&(m0<0||labs(p[m])<labs(p[m0])))m0=m;if(m0<0)continue;long pi=p[m0];ML u{},w{};
  for(int m=0;m<16;m++){if(!(m&Bm))u[m]=p[m|(m0&Bm)];if(!(m&A))w[m]=p[m|(m0&A)];}
  bool ok=true;for(int m=1;m<16&&ok;m++)ok=p[m]*pi==u[m&A]*w[m&Bm];if(!ok)continue;
  long S=u[0]*w[0]-pi*p[0];vector<vector<ML>> r;
  if(!S)r={{u},{w}};else{if(labs(S)>200000)continue;for(long k=1;k<=labs(S);k++)if(S%k==0)for(long q:{k,-k}){ML x=u,y=w;x[0]-=q;y[0]-=S/q;r.push_back({x,y});}}
  if(!found||r.size()<out.size()){out=r;found=true;}}
 return found;}
static void setnum(int k,const long*v){NUM[k]=ML{};if(labs(v[16])!=1)return;for(int m=17;m<32;m++)if(v[m])return;for(int m=0;m<16;m++)NUM[k][m]=v[m]*v[16];}
static void clean(Po&p){for(auto i=p.begin();i!=p.end();)if(i->second==0)i=p.erase(i);else ++i;}
static Po mulA(const Po&p,const Af&a){Po r;for(auto&[k,v]:p){if(a[0]!=0)r[k]+=v*a[0];for(int i=0;i<NP;i++)if(a[i+1]!=0)r[k+(1<<(3*i))]+=v*a[i+1];}clean(r);return r;}
// 64-bit fraction, exact; throws Ovf when a result does not fit (caller then uses GMP)
struct Ovf{};
struct Fr{long n,d;Fr(long a=0):n(a),d(1){}
 static Fr mk(__int128 a,__int128 b){if(b==1){if(a!=(long)a)throw Ovf();return Fr((long)a);}if(b<0){a=-a;b=-b;}if(a==0)return Fr();
  unsigned __int128 x=a<0?-a:a,y=b;while((x>>64)|(y>>64)){auto t=x%y;x=y;y=t;if(!y)break;}__int128 g=y?(__int128)std::__gcd((unsigned long)x,(unsigned long)y):(__int128)x;a/=g;b/=g;if(a!=(long)a||b!=(long)b||a==LONG_MIN)throw Ovf();Fr r;r.n=(long)a;r.d=(long)b;return r;}
 Fr operator/(const Fr&o)const{__int128 a=(__int128)n*o.d,b=(__int128)d*o.n;return mk(a,b);}
 void operator/=(const Fr&o){*this=*this/o;}
 // *this -= w*m
 void submul(const Fr&w,const Fr&m){if(d==1&&w.d==1&&m.d==1){__int128 r=(__int128)n-(__int128)w.n*m.n;if(r!=(long)r)throw Ovf();n=(long)r;return;}
  Fr p=mk((__int128)w.n*m.n,(__int128)w.d*m.d);if(p.d==d){*this=mk((__int128)n-p.n,d);return;}__int128 a,b=(__int128)n*p.d,c=(__int128)p.n*d;if(__builtin_sub_overflow(b,c,&a))throw Ovf();*this=mk(a,(__int128)d*p.d);}
 bool zero()const{return n==0;}int sg()const{return n<0?-1:n>0;}
 bool operator<(const Fr&o)const{return (__int128)n*o.d<(__int128)o.n*d;}bool operator==(const Fr&o)const{return n==o.n&&d==o.d;}
 static Fr from(const Z&z){if(!z.fits_slong_p()||z==LONG_MIN)throw Ovf();return Fr(z.get_si());}Q q()const{Q r(n,d);return r;}};
struct Bg{Q v;Bg(long a=0):v(a){}Bg(const Q&q):v(q){}Bg operator/(const Bg&o)const{return Bg(Q(v/o.v));}void operator/=(const Bg&o){v/=o.v;}void submul(const Bg&w,const Bg&m){v-=w.v*m.v;}
 bool zero()const{return v==0;}int sg()const{return sgn(v);}bool operator<(const Bg&o)const{return v<o.v;}bool operator==(const Bg&o)const{return v==o.v;}static Bg from(const Z&z){return Bg(Q(z));}Q q()const{return v;}};
// certificate: multipliers (all monomials of degree<=1 per parameter) with sum>=0 coefficientwise, const>0
// phase-1 simplex; multipliers in x; false = no certificate of this shape
template<class T> static bool simplex(const vector<vector<pair<int,Z>>>&cols,int N,vector<Q>&x){
 int R=cols.size(),C=N+R+1;static thread_local vector<T> A;A.assign((size_t)(R+1)*C,T(0));vector<int> sg(R),bas(R),nz;auto M=[&](int r){return &A[(size_t)r*C];};
 for(int r=0;r<R;r++){Z a0=0;for(auto&[i,v]:cols[r])if(i==0)a0=v;sg[r]=a0>0?-1:1;T*m=M(r);for(auto&[i,v]:cols[r])if(i)m[i-1]=T::from(sg[r]*v);m[N+r]=T(1);m[C-1]=T::from(-sg[r]*a0);bas[r]=N+r;T*o=M(R);for(int j=0;j<C;j++)if((j<N||j==C-1)&&!m[j].zero())o[j].submul(T(1),m[j]);}
 int deg=0;T*o=M(R);for(;;){if(o[C-1].zero())return false;int e=-1;for(int j=0;j<N;j++)if(o[j].sg()<0){if(e<0||(deg<40&&o[j]<o[e]))e=j;if(deg>=40)break;}if(e<0)break;
  int l=-1;T b(0),q(0);for(int r=0;r<R;r++){T*m=M(r);if(m[e].sg()>0){q=m[C-1]/m[e];if(l<0||q<b||(q==b&&bas[r]<bas[l])){l=r;b=q;}}}if(l<0)abort();
  deg=b.zero()?deg+1:0;T*p=M(l);T w=p[e];nz.clear();for(int j=0;j<C;j++)if(!p[j].zero()){p[j]/=w;nz.push_back(j);}
  for(int r=0;r<=R;r++)if(r!=l){T*m=M(r);if(m[e].zero())continue;w=m[e];for(int j:nz)m[j].submul(w,p[j]);}bas[l]=e;}
 x.resize(R);for(int r=0;r<R;r++)x[r]=-sg[r]*(1-o[N+r].q());return true;}
static bool farkas(const vector<Po>&E,int used,bool full){
 vector<int> mu{0};for(int i=0;i<4;i++)if(used>>i&1){int s=mu.size();for(int j=0;j<s;j++)if(full||mu[j]==0)mu.push_back(mu[j]+(1<<(3*i)));}
 vector<vector<pair<int,Z>>> cols;map<int,int> id;id[0]=0;
 for(auto&p:E)for(int m:mu){vector<pair<int,Z>> c;for(auto&[k,v]:p){auto it=id.emplace(k+m,(int)id.size()).first;c.push_back({it->second,v});}cols.push_back(c);}
 int R=cols.size(),N=id.size()-1;vector<Q> x;bool ok;
 try{ok=simplex<Fr>(cols,N,x);}catch(Ovf&){ok=simplex<Bg>(cols,N,x);}if(!ok)return false;
 vector<Q> s(N+1);for(int r=0;r<R;r++)if(x[r]!=0)for(auto&[i,v]:cols[r])s[i]+=x[r]*v;
 if(s[0]<=0){fprintf(stderr,"BAD CERT\n");abort();}for(auto&v:s)if(v<0){fprintf(stderr,"BAD CERT\n");abort();}
 ncert++;return true;}
struct Prover{int negk=-1,negs=1; const vector<ML>*S;double per=3;chrono::steady_clock::time_point end{chrono::steady_clock::time_point::max()};bool late(){return chrono::steady_clock::now()>end;}long left;array<Z,4> wit;
 vector<Po> eqs(const array<Af,6>&x){vector<Po> E;for(auto&f:*S){Po p;for(int m=0;m<16;m++)if(f[m]){Po q{{0,Z(f[m])}};for(int i=0;i<4;i++)if(m>>i&1)q=mulA(q,x[i]);for(auto&[k,v]:q)p[k]+=v;}clean(p);if(!p.empty())E.push_back(p);}if(negk>=0){Po p;for(int m=0;m<16;m++)if(H[negk][m]){Po q{{0,Z(negs*H[negk][m])}};for(int i=0;i<4;i++)if(m>>i&1)q=mulA(q,x[i]);for(auto&[k,v]:q)p[k]+=v;}p[0]-=1;p[0]-=x[5][0];for(int i=0;i<NP;i++)if(x[5][i+1]!=0)p[1<<(3*i)]-=x[5][i+1];clean(p);if(!p.empty())E.push_back(p);}
  {Po p;if(x[4][0]!=0)p[0]=x[4][0];for(int i=0;i<NP;i++)if(x[4][i+1]!=0)p[1<<(3*i)]=x[4][i+1];if(!p.empty())E.push_back(p);}sort(E.begin(),E.end());E.erase(unique(E.begin(),E.end()),E.end());return E;}
 static void sub(array<Af,6>&x,int p,const Af&by){for(auto&a:x){Z c=a[p+1];a[p+1]=0;if(c!=0)for(int j=0;j<=NP;j++)a[j]+=c*by[j];}}
 bool quick(const vector<Po>&E){for(auto&p:E){auto it=p.find(0);if(it==p.end())continue;int s=sgn(it->second);bool same=true;Z g=0;for(auto&[k,v]:p)if(k){if(sgn(v)!=s)same=false;g=gcd(g,v);}if(same)return true;if(g!=0&&it->second%g!=0)return true;}return false;}
 int used(const vector<Po>&E){int u=0;for(auto&p:E)for(auto&[k,v]:p)for(int i=0;i<NP;i++)if(k>>(3*i)&7)u|=1<<i;return u;}
 int go(array<Af,6> x,int depth){if(--left<0||late())return 0;vector<Po> E;
  for(;;){E=eqs(x);if(E.empty()){for(int i=0;i<4;i++)wit[i]=x[i][0];return 2;}if(quick(E))return 1;
   bool did=false;for(auto&p:E){bool lin=true;for(auto&[k,v]:p)if(k&&(k&(k-1)))lin=false;for(auto&[k,v]:p)if(k){bool one=false;for(int i=0;i<NP;i++)if(k==1<<(3*i))one=true;if(!one)lin=false;}if(!lin)continue;
    for(int i=0;i<NP&&!did;i++){auto it=p.find(1<<(3*i));if(it==p.end()||abs(it->second)!=1)continue;Af b;b[i+1]=0;bool ok=true;for(auto&[k,v]:p)if(k!=(1<<(3*i))){Z c=-v*it->second;if(c<0)ok=false;int ix=0;for(int z=0;z<NP;z++)if(k==1<<(3*z))ix=z+1;b[ix]=c;}if(ok){sub(x,i,b);did=true;}}
    if(did)break;}
   if(!did)break;}
  int u=used(E);
  if(__builtin_popcount(u)==1){int i=__builtin_ctz(u);Po&p=E[0];vector<Z> co;for(auto&[k,v]:p){int e=k>>(3*i);if((int)co.size()<=e)co.resize(e+1);co[e]=v;}
   Z mx=0;for(size_t j=0;j+1<co.size();j++)if(abs(co[j])>mx)mx=abs(co[j]);Z bd=mx/abs(co.back())+2;vector<Z> cand;
   if(bd<=200000)for(long t=0;t<=bd.get_si();t++)cand.push_back(t);
   else{size_t z=0;while(co[z]==0)z++;if(z)cand.push_back(0);Z c=abs(co[z]);if(c>Z("1000000000000"))return 0;long C=c.get_si();for(long d=1;d*d<=C;d++)if(C%d==0){cand.push_back(d);cand.push_back(C/d);}}
   for(auto&t:cand){bool ok=true;for(auto&q:E){Z s=0;for(auto&[k,v]:q){Z pw=v;for(int e=k>>(3*i);e--;)pw*=t;s+=pw;}if(s!=0){ok=false;break;}}if(ok){Af b;b[0]=t;auto y=x;sub(y,i,b);for(int j=0;j<4;j++)wit[j]=y[j][0];return 2;}}
   return 1;}
  if(farkas(E,u,false))return 1;if(depth==-2)return 0;if(farkas(E,u,true))return 1;if(depth<0)return 0; // depth -2/-1: simplify + simple/full certificate only
  // a parameter that is provably <N: enumerate it
  for(long N:{1L,2L,3L,25L}){for(int i=0;i<NP;i++)if(u>>i&1){Af b;b[0]=N;b[i+1]=1;auto y=x;sub(y,i,b);auto E2=eqs(y);if(E2.empty())continue;if(quick(E2)||farkas(E2,used(E2),false)||farkas(E2,used(E2),true)){int res=1;for(long t=0;t<N;t++){Af c;c[0]=t;auto z=x;sub(z,i,c);int r=go(z,depth);if(r==2)return 2;if(r==0)res=0;if(!r&&(left<0||late()))return 0;}return res;}}}
  if(depth<=0)return 0;
  int res=1;int best=-1;for(int i:{1,2,3,0,4,5,6})if(u>>i&1){best=i;Af z;auto y=x;sub(y,i,z);auto E2=eqs(y);if(E2.empty()||!quick(E2))break;}
  {Af z;auto y=x;sub(y,best,z);int r=go(y,depth-1);if(r==2)return 2;if(!r)res=0;}
  {Af z;z[0]=1;z[best+1]=1;auto y=x;sub(y,best,z);int r=go(y,depth-1);if(r==2)return 2;if(!r)res=0;}
  return res;}
 // walk through all combinations of factor cases, dropping impossible prefixes early;
 // x = root box. solve(system) must return 0/1/2.
 template<class Fn> int cases(const vector<int>&s,const array<Af,6>&x,Fn solve){for(bool d:{false,true}){end=chrono::steady_clock::now()+chrono::microseconds((long)(per*5e5));int r=cases1(s,x,solve,d);if(r)return r;}return 0;}
 template<class Fn> int cases1(const vector<int>&s,const array<Af,6>&x,Fn solve,bool useD){vector<vector<vector<ML>>> al;for(int k:s)al.push_back(alts(k));
  vector<vector<vector<ML>>> dv;if(useD)for(size_t i=0;i<s.size();i++)for(size_t j=0;j<=i;j++)for(int sg:{1,-1}){if(i==j&&sg<0)continue;ML p;for(int m=0;m<16;m++)p[m]=H[s[i]][m]+(i==j?0:sg*H[s[j]][m]);vector<vector<ML>> o;if(derived(p,o)&&o.size()<=48)dv.push_back(o);}
  if(useD)for(size_t i=0;i<s.size();i++)for(size_t j=0;j<i;j++)for(size_t k=0;k<j;k++)for(int g=0;g<4;g++){ML p;for(int m=0;m<16;m++)p[m]=H[s[i]][m]+(g&1?-1:1)*H[s[j]][m]+(g&2?-1:1)*H[s[k]][m];vector<vector<ML>> o;if(derived(p,o)&&o.size()<=48)dv.push_back(o);}
  sort(dv.begin(),dv.end(),[](auto&a,auto&b){return a.size()<b.size();});if(useD&&dv.empty())return 0;if(dv.size()>3)dv.resize(3);for(auto&o:dv)al.push_back(o);
  sort(al.begin(),al.end(),[](auto&a,auto&b){return a.size()<b.size();});int res=1;vector<ML> cur;
  function<int(size_t)> rec=[&](size_t i)->int{if(late())return 0;S=&cur;if(i&&quick(eqs(x)))return 1;if(i==al.size())return solve(cur);int r0=1;size_t sz=cur.size();
   for(auto&o:al[i]){cur.resize(sz);cur.insert(cur.end(),o.begin(),o.end());int r=rec(i+1);if(r==2)return 2;if(!r){r0=0;if(late())break;}}cur.resize(sz);return r0;};
  res=rec(0);return res;}
 int run(const vector<int>&s,long lim){array<Af,6> x;for(int i=0;i<4;i++){x[i][0]=1;x[i][i+1]=1;}return cases(s,x,[&](const vector<ML>&c){return run1(c,lim);});}
 int run1(const vector<ML>&s,long lim){S=&s;left=lim;array<Af,6> x;for(int i=0;i<4;i++){x[i][0]=1;x[i][i+1]=1;}
  auto E=eqs(x);if(quick(E)||farkas(E,used(E),true))return 1;
  array<int,4> p{0,1,2,3};int res=1;set<vector<int>> done;
  do for(int g=0;g<8;g++){vector<int> key;int blk=0;vector<int> rk(4);for(int i=0;i<4;i++){if(i&&(g>>(i-1)&1))blk++;rk[p[i]]=blk;}if(!done.insert(rk).second)continue;
   array<Af,6> y;y[p[0]][0]=1;y[p[0]][1]=1;for(int i=1;i<4;i++){y[p[i]]=y[p[i-1]];if(g>>(i-1)&1){y[p[i]][0]+=1;y[p[i]][i+1]+=1;}}
   int r=go(y,4);if(r==2)return 2;if(!r)res=0;if(left<0)return 0;}
  while(next_permutation(p.begin(),p.end()));return res;}
};
int main(int ac,char**av){auto T0=chrono::steady_clock::now();int NT=atoi(av[1]);long lim=atol(av[2]);ifstream in("f.txt");in>>n;nm.resize(n);H.resize(n);NUM.resize(n);for(int k=0;k<n;k++){in>>nm[k];long v[32];for(auto&q:v)in>>q;for(int m=0;m<16;m++)H[k][m]=v[m]-24*v[m+16];setnum(k,v);}
 vector<vector<int>> J;string l;while(getline(cin,l)){stringstream s(l);vector<int> v;int a;while(s>>a)v.push_back(a);if(!v.empty())J.push_back(v);}
 vector<string> out(J.size());vector<int> R(J.size());atomic<size_t> nx{0};auto w=[&]{Prover P;for(size_t i;(i=nx++)<J.size();){if(ac>3&&chrono::duration<double>(chrono::steady_clock::now()-T0).count()>atof(av[3])){R[i]=3;out[i]="3";continue;}int r=P.run(J[i],lim);R[i]=r;string s=to_string(r);for(int k:J[i])s+=" "+to_string(k);if(r==2){s+=" @";for(auto&z:P.wit)s+=" "+z.get_str();
   for(int k:J[i]){Z h=0;for(int m=0;m<16;m++){Z q=H[k][m];for(int t=0;t<4;t++)if(m>>t&1)q*=P.wit[t];h+=q;}if(h!=0){fprintf(stderr,"BAD WITNESS\n");abort();}}}out[i]=s;}};
 vector<thread> th;for(int t=0;t<NT;t++)th.emplace_back(w);for(auto&t:th)t.join();for(auto&s:out)puts(s.c_str());
 long c[4]={};for(int r:R)c[r]++;fprintf(stderr,"not reached %ld | systems %zu: impossible %ld, solvable %ld, undecided %ld, certificates %ld\n",c[3],J.size(),c[1],c[2],c[0],ncert.load());return 0;}
