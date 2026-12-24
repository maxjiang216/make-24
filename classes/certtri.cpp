// Region certificates for sets of k formulas (k = 2, 3, ...), generalizing cert.cpp: multilinear multipliers u_z
// with sum_z u_z h_z having all coefficients >= 0 and constant > 0 after x_i = lo_i (1 + t_i).
// usage: ./certtri T THREADS SETS OUT   -- per set and slot k: no solution with x_k >= 1 and the other three >= T.
// SETS: one set per line (formula indices). OUT: "i j k | slots s0 s1 s2 s3 [all]".
#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std; typedef mpz_class Z; typedef mpq_class Q;
int n; vector<string> nm; vector<array<long,16>> H; vector<vector<int>> pr; int E[16];
bool certx(const vector<int>&p,const long lo[4],vector<Q>&x){ const int K=p.size();
 static thread_local vector<vector<Q>> M; vector<vector<Z>> A(81,vector<Z>(16*K));
 for(int z=0;z<K;z++){array<Z,16> s;for(int m=0;m<16;m++)if(H[p[z]][m]){Z c=H[p[z]][m];for(int i=0;i<4;i++)if(m>>i&1)c*=lo[i];for(int t=m;;t=(t-1)&m){s[t]+=c;if(!t)break;}}
  for(int u=0;u<16;u++)for(int m=0;m<16;m++)if(s[m]!=0)A[E[u]+E[m]][16*z+u]+=s[m];}
 // rows r<32: sum_i A[i][r] y_i (i=1..80) + art_r = -A[0][r]; columns 0..79 y, 80..111 art, 112 rhs
 const int R=16*K,C=80+R+1,RH=C-1;M.assign(R+1,vector<Q>(C));vector<int> sg(R),bas(R);
 for(int r=0;r<R;r++){sg[r]=A[0][r]>0?-1:1;for(int i=1;i<81;i++)M[r][i-1]=sg[r]*A[i][r];M[r][80+r]=1;M[r][RH]=-sg[r]*A[0][r];bas[r]=80+r;
  for(int j=0;j<C;j++)if(j<80||j==RH)M[R][j]-=M[r][j];}
 int degen=0;
 for(;;){if(M[R][RH]==0)return false; // dual feasible: no certificate of this shape
  int e=-1;for(int j=0;j<80;j++)if(M[R][j]<0){if(e<0||(degen<40&&M[R][j]<M[R][e]))e=j;if(degen>=40)break;} // Bland when stalling
  if(e<0)break;
  int l=-1;Q best,q;for(int r=0;r<R;r++)if(M[r][e]>0){q=M[r][RH]/M[r][e];if(l<0||q<best||(q==best&&bas[r]<bas[l])){l=r;best=q;}}
  if(l<0)abort();
  degen=best==0?degen+1:0;Q w=M[l][e];vector<int> nz;for(int j=0;j<C;j++)if(M[l][j]!=0){M[l][j]/=w;nz.push_back(j);}
  for(int r=0;r<=R;r++)if(r!=l&&M[r][e]!=0){w=M[r][e];for(int j:nz)M[r][j]-=w*M[l][j];}
  bas[l]=e;}
 x.assign(R,0);for(int r=0;r<R;r++)x[r]=-sg[r]*(1-M[R][80+r]); // multipliers of the equality rows
 // independent verification
 for(int i=0;i<81;i++){Q s=0;for(int j=0;j<R;j++)if(A[i][j]!=0)s+=A[i][j]*x[j];if(s<0||(i==0&&s==0)){fprintf(stderr,"BAD CERT\n");abort();}}
 Z d=1;for(auto&q:x)d=lcm(d,q.get_den());for(auto&q:x)q*=d;return true;}

static void buildA(const vector<int>&p,const long lo[4],vector<vector<Z>>&A);
// Exact simplex, fraction-free (Edmonds/Bareiss integer pivoting): tableau entries are T/D with one common integer
// D > 0, pivot = two products and one exact division, no gcds. Same pivot rules as certx, so the same answers.
bool certz(const vector<int>&p,const long lo[4],vector<Q>&x){ const int K=p.size(),R=16*K,C=80+R+1,RH=C-1;
 vector<vector<Z>> A; buildA(p,lo,A);
 static thread_local vector<vector<Z>> T; T.assign(R+1,vector<Z>(C)); vector<int> sg(R),bas(R); Z D=1;
 for(int r=0;r<R;r++){sg[r]=A[0][r]>0?-1:1;for(int i=1;i<81;i++)T[r][i-1]=sg[r]*A[i][r];T[r][80+r]=1;T[r][RH]=-sg[r]*A[0][r];bas[r]=80+r;
  for(int j=0;j<C;j++)if(j<80||j==RH)T[R][j]-=T[r][j];}
 int degen=0; Z t1,t2;
 for(;;){ if(T[R][RH]==0) return false;
  int e=-1; for(int j=0;j<80;j++) if(sgn(T[R][j])<0){ if(e<0||(degen<40&&T[R][j]<T[R][e])) e=j; if(degen>=40) break; }
  if(e<0) break;
  int l=-1; for(int r=0;r<R;r++) if(sgn(T[r][e])>0){ if(l<0){l=r;continue;}
    // compare T[r][RH]/T[r][e] with T[l][RH]/T[l][e]
    t1=T[r][RH]*T[l][e]; t2=T[l][RH]*T[r][e]; int c=cmp(t1,t2); if(c<0||(c==0&&bas[r]<bas[l])) l=r; }
  if(l<0) abort();
  degen=(T[l][RH]==0)?degen+1:0;
  Z pv=T[l][e];
  for(int r=0;r<=R;r++) if(r!=l){ if(sgn(T[r][e])==0){ for(int j=0;j<C;j++) if(sgn(T[r][j])){ T[r][j]*=pv; mpz_divexact(T[r][j].get_mpz_t(),T[r][j].get_mpz_t(),D.get_mpz_t()); } continue; }
    Z f=T[r][e]; for(int j=0;j<C;j++){ if(sgn(T[l][j])==0){ if(sgn(T[r][j])){ T[r][j]*=pv; } }
      else { T[r][j]*=pv; t1=f*T[l][j]; T[r][j]-=t1; }
      if(sgn(T[r][j])) mpz_divexact(T[r][j].get_mpz_t(),T[r][j].get_mpz_t(),D.get_mpz_t()); } }
  D=pv; bas[l]=e; }
 x.assign(R,0); for(int r=0;r<R;r++){ Q c(T[R][80+r],D); c.canonicalize(); x[r]=-sg[r]*(1-c); }
 for(int i=0;i<81;i++){Q s=0;for(int j=0;j<R;j++)if(A[i][j]!=0)s+=A[i][j]*x[j];if(s<0||(i==0&&s==0)){fprintf(stderr,"BAD CERT (certz)\n");abort();}}
 Z d=1;for(auto&q:x)d=lcm(d,q.get_den());for(auto&q:x)q*=d;return true;}

// Float-first: same tableau algorithm in double (rows scaled) to find a basis; multipliers are then recomputed
// exactly from that basis and the certificate verified exactly. A float "no certificate" is no claim (the set just
// stays undecided); a failed exact verification falls back to the exact simplex certx.
static atomic<long> nfall{0};
static void buildA(const vector<int>&p,const long lo[4],vector<vector<Z>>&A){ const int K=p.size(); A.assign(81,vector<Z>(16*K));
 for(int z=0;z<K;z++){array<Z,16> s;for(int m=0;m<16;m++)if(H[p[z]][m]){Z c=H[p[z]][m];for(int i=0;i<4;i++)if(m>>i&1)c*=lo[i];for(int t=m;;t=(t-1)&m){s[t]+=c;if(!t)break;}}
  for(int u=0;u<16;u++)for(int m=0;m<16;m++)if(s[m]!=0)A[E[u]+E[m]][16*z+u]+=s[m];}}

// Exact check that basis bas gives a feasible point of {y >= 0 : rows} with every artificial at 0, i.e. a proof that
// no certificate exists. Solves the m x m system of the y-basic columns on the rows without a basic artificial.
static bool nocert_exact(const vector<vector<Z>>&A,const vector<int>&sg,const vector<int>&bas,int R){
 vector<int> yb; vector<char> artb(R,0); for(int l=0;l<R;l++){ if(bas[l]>=80) artb[bas[l]-80]=1; else yb.push_back(bas[l]); }
 vector<int> rows; for(int r=0;r<R;r++) if(!artb[r]) rows.push_back(r);
 int m=yb.size(); if((int)rows.size()!=m) return false;
 vector<Q> y(m);
 if(m){ vector<vector<Q>> G(m,vector<Q>(m+1));
  for(int a=0;a<m;a++){ int r=rows[a]; for(int b=0;b<m;b++) G[a][b]=sg[r]*A[yb[b]+1][r]; G[a][m]=-sg[r]*A[0][r]; }
  for(int c=0;c<m;c++){ int pv=-1; for(int a=c;a<m;a++) if(G[a][c]!=0){pv=a;break;} if(pv<0) return false; swap(G[c],G[pv]);
   for(int a=0;a<m;a++) if(a!=c&&G[a][c]!=0){ Q f=G[a][c]/G[c][c]; for(int b=c;b<=m;b++) if(G[c][b]!=0) G[a][b]-=f*G[c][b]; } }
  for(int b=0;b<m;b++){ y[b]=G[b][m]/G[b][b]; if(y[b]<0) return false; } }
 for(int r=0;r<R;r++) if(artb[r]){ Q s=-sg[r]*A[0][r]; for(int b=0;b<m;b++) s-=sg[r]*A[yb[b]+1][r]*y[b]; if(s!=0) return false; }
 return true; }
template<class FT> int certf(const vector<int>&p,const long lo[4],vector<Q>&x,const vector<vector<Z>>&A,double EPS){ const int K=p.size(),R=16*K,C=80+R+1,RH=C-1;
 static thread_local vector<vector<FT>> M; M.assign(R+1,vector<FT>(C,0.0)); vector<int> sg(R),bas(R),ex(R);
 // geometric equilibration with powers of two: row r scaled by 2^-ex[r], column i (y_i) by 2^-cx[i]
 vector<vector<double>> D(R,vector<double>(81)); for(int r=0;r<R;r++){ sg[r]=A[0][r]>0?-1:1; for(int i=0;i<81;i++) D[r][i]=A[i][r].get_d(); }
 vector<int> cx(81,0); for(int r=0;r<R;r++) ex[r]=0;
 for(int rnd=0;rnd<4;rnd++){
  for(int r=0;r<R;r++){ double lo_=1e300,hi_=0; for(int i=0;i<81;i++) if(D[r][i]!=0){ double v=fabs(ldexp(D[r][i],-ex[r]-cx[i])); lo_=min(lo_,v); hi_=max(hi_,v);} if(hi_>0){ int e; frexp(sqrt(lo_*hi_),&e); ex[r]+=e; } }
  for(int i=1;i<81;i++){ double lo_=1e300,hi_=0; for(int r=0;r<R;r++) if(D[r][i]!=0){ double v=fabs(ldexp(D[r][i],-ex[r]-cx[i])); lo_=min(lo_,v); hi_=max(hi_,v);} if(hi_>0){ int e; frexp(sqrt(lo_*hi_),&e); cx[i]+=e; } } }
 for(int r=0;r<R;r++){ for(int i=1;i<81;i++) M[r][i-1]=sg[r]*ldexp(D[r][i],-ex[r]-cx[i]); M[r][80+r]=1; M[r][RH]=-sg[r]*ldexp(D[r][0],-ex[r]); bas[r]=80+r;
  for(int j=0;j<C;j++)if(j<80||j==RH)M[R][j]-=M[r][j];}
 const FT eps=EPS; int degen=0, it=0;
 for(;;){ if(++it>5000) return 2;
  if(M[R][RH]>-eps) return nocert_exact(A,sg,bas,R)?0:2; // float says no certificate: check the dual point exactly
  int e=-1;for(int j=0;j<80;j++)if(M[R][j]<-eps){if(e<0||(degen<40&&M[R][j]<M[R][e]))e=j;if(degen>=40)break;}
  if(e<0)break;
  int l=-1;FT best=0;for(int r=0;r<R;r++)if(M[r][e]>eps){FT q=M[r][RH]/M[r][e];if(l<0||q<best-1e-12||(fabs(q-best)<=1e-12&&bas[r]<bas[l])){l=r;best=q;}}
  if(l<0) return 2;
  degen=best<=1e-12?degen+1:0; FT w=M[l][e]; for(int j=0;j<C;j++) M[l][j]/=w;
  for(int r=0;r<=R;r++)if(r!=l&&M[r][e]!=0){w=M[r][e];for(int j=0;j<C;j++)if(M[l][j]!=0)M[r][j]-=w*M[l][j];}
  bas[l]=e;}
 // exact duals pi from the basis: artificial basic in row r -> pi_r = 1; y_j basic -> sum_r pi_r sg[r] A[j+1][r] = 0
 vector<Q> pi(R,0); vector<char> known(R,0); vector<int> yb; for(int l=0;l<R;l++){ if(bas[l]>=80){int r=bas[l]-80; Z t=1; if(ex[r]>=0){t<<=ex[r]; pi[r]=Q(1)/Q(t);} else {t<<=-ex[r]; pi[r]=Q(t);} known[r]=1;} else yb.push_back(bas[l]); }
 vector<int> unk; for(int r=0;r<R;r++) if(!known[r]) unk.push_back(r);
 int m=yb.size(); if((int)unk.size()!=m) return 2;
 if(m){ vector<vector<Q>> G(m,vector<Q>(m+1));
  for(int a=0;a<m;a++){ int j=yb[a]; Q rhs=0; for(int r=0;r<R;r++) if(known[r]&&A[j+1][r]!=0) rhs-=sg[r]*A[j+1][r]*pi[r];
   for(int b=0;b<m;b++) G[a][b]=sg[unk[b]]*A[j+1][unk[b]]; G[a][m]=rhs; }
  for(int c=0;c<m;c++){ int pv=-1; for(int a=c;a<m;a++) if(G[a][c]!=0){pv=a;break;} if(pv<0) return 2; swap(G[c],G[pv]);
   for(int a=0;a<m;a++) if(a!=c&&G[a][c]!=0){ Q f=G[a][c]/G[c][c]; for(int b=c;b<=m;b++) if(G[c][b]!=0) G[a][b]-=f*G[c][b]; } }
  for(int b=0;b<m;b++) pi[unk[b]]=G[b][m]/G[b][b]; }
 x.assign(R,0); for(int r=0;r<R;r++) x[r]=-sg[r]*pi[r];
 for(int i=0;i<81;i++){Q s=0;for(int j=0;j<R;j++)if(A[i][j]!=0)s+=A[i][j]*x[j];if(s<0||(i==0&&s==0)){ if(getenv("DBG")) fprintf(stderr,"rej i=%d s=%.3g float_d=%.3g obj=%.3g m=%d it=%d\n",i,s.get_d(),(double)(i?M[R][i-1]:0),(double)M[R][RH],m,it); return 2;}}
 Z d=1;for(auto&q:x)d=lcm(d,q.get_den());for(auto&q:x)q*=d;return 1;}
bool cert(const vector<int>&p,const long lo[4],vector<Q>&x){ vector<vector<Z>> A; buildA(p,lo,A);
 if(getenv("CERTZ")) return certz(p,lo,x); if(getenv("CERTX")) return certx(p,lo,x);
 int r=certf<double>(p,lo,x,A,1e-9); if(r<2) return r;
 if(!getenv("NOLD")){ r=certf<long double>(p,lo,x,A,1e-13); if(r<2) return r; }
 nfall++; return certx(p,lo,x);}
int main(int ac,char**av){long T=atol(av[1]);int NT=atoi(av[2]);
 for(int m=0;m<16;m++)for(int i=0,w=1;i<4;i++,w*=3)if(m>>i&1)E[m]+=w;
 ifstream in("f.txt");in>>n;nm.resize(n);H.resize(n);for(int k=0;k<n;k++){in>>nm[k];long v[32];for(auto&q:v)in>>q;for(int m=0;m<16;m++)H[k][m]=v[m]-24*v[m+16];}
 vector<vector<int>> P;{ifstream p(av[3]);string l;while(getline(p,l)){istringstream is(l);vector<int> v;int a;while(is>>a)v.push_back(a);if(v.size()>=2)P.push_back(v);}}
 vector<array<int,4>> res(P.size());atomic<size_t> nx{0};
 auto run=[&]{vector<Q> x;for(size_t i;(i=nx++)<P.size();){for(int k=0;k<4;k++){long lo[4]={T,T,T,T};lo[k]=1;res[i][k]=cert(P[i],lo,x);if(!res[i][k]&&getenv("EARLY")){for(int q=k+1;q<4;q++)res[i][q]=0;break;}}}};
 vector<thread> th;for(int t=0;t<NT;t++)th.emplace_back(run);for(auto&t:th)t.join();
 ofstream o(av[4]);long all=0;for(size_t i=0;i<P.size();i++){auto&r=res[i];bool a=r[0]&&r[1]&&r[2]&&r[3];all+=a;
  for(int f:P[i])o<<f<<' ';o<<"| slots "<<r[0]<<' '<<r[1]<<' '<<r[2]<<' '<<r[3]<<(a?" all":"")<<'\n';}
 printf("sets %zu, all four slots certified %ld (float bases rejected by exact check: %ld)\n",P.size(),all,(long)nfall);}
