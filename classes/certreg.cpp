// Region certificates (same exact LP certificates as cert.cpp) for a list of pairs.
// usage: ./certreg T THREADS PAIRS OUT   -- per pair and slot k: no solution with x_k >= 1 and the other three >= T.
// OUT lines: "f g | slots s0 s1 s2 s3" (1 = certified for that slot); "all" when all four slots are certified.
// For a pair (f,g) let hf=num-24den, hg likewise, and x_i=lo_i(1+t_i), t_i>=0. We look for
// multilinear u,v with u*hf+v*hg having all coefficients >=0 and constant >0: then the pair
// has no solution with x_i>=lo_i. By LP duality either such u,v exist, or some y>=0 with
// A^T y=0, y_0=1 does; exact phase-1 simplex on the latter yields u,v as its multipliers.
#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std; typedef mpz_class Z; typedef mpq_class Q;
int n; vector<string> nm; vector<array<long,16>> H; vector<vector<int>> pr; int E[16];
bool cert(const int p[2],const long lo[4],vector<Q>&x){
 static thread_local vector<vector<Q>> M; vector<array<Z,32>> A(81);
 for(int z=0;z<2;z++){array<Z,16> s;for(int m=0;m<16;m++)if(H[p[z]][m]){Z c=H[p[z]][m];for(int i=0;i<4;i++)if(m>>i&1)c*=lo[i];for(int t=m;;t=(t-1)&m){s[t]+=c;if(!t)break;}}
  for(int u=0;u<16;u++)for(int m=0;m<16;m++)if(s[m]!=0)A[E[u]+E[m]][16*z+u]+=s[m];}
 // rows r<32: sum_i A[i][r] y_i (i=1..80) + art_r = -A[0][r]; columns 0..79 y, 80..111 art, 112 rhs
 const int R=32,C=113;M.assign(R+1,vector<Q>(C));int sg[32],bas[32];
 for(int r=0;r<R;r++){sg[r]=A[0][r]>0?-1:1;for(int i=1;i<81;i++)M[r][i-1]=sg[r]*A[i][r];M[r][80+r]=1;M[r][112]=-sg[r]*A[0][r];bas[r]=80+r;
  for(int j=0;j<C;j++)if(j<80||j==112)M[R][j]-=M[r][j];}
 int degen=0;
 for(;;){if(M[R][112]==0)return false; // dual feasible: no certificate of this shape
  int e=-1;for(int j=0;j<80;j++)if(M[R][j]<0){if(e<0||(degen<40&&M[R][j]<M[R][e]))e=j;if(degen>=40)break;} // Bland when stalling
  if(e<0)break;
  int l=-1;Q best,q;for(int r=0;r<R;r++)if(M[r][e]>0){q=M[r][112]/M[r][e];if(l<0||q<best||(q==best&&bas[r]<bas[l])){l=r;best=q;}}
  if(l<0)abort();
  degen=best==0?degen+1:0;Q w=M[l][e];vector<int> nz;for(int j=0;j<C;j++)if(M[l][j]!=0){M[l][j]/=w;nz.push_back(j);}
  for(int r=0;r<=R;r++)if(r!=l&&M[r][e]!=0){w=M[r][e];for(int j:nz)M[r][j]-=w*M[l][j];}
  bas[l]=e;}
 x.assign(32,0);for(int r=0;r<R;r++)x[r]=-sg[r]*(1-M[R][80+r]); // multipliers of the equality rows
 // independent verification
 for(int i=0;i<81;i++){Q s=0;for(int j=0;j<32;j++)if(A[i][j]!=0)s+=A[i][j]*x[j];if(s<0||(i==0&&s==0)){fprintf(stderr,"BAD CERT\n");abort();}}
 Z d=1;for(auto&q:x)d=lcm(d,q.get_den());for(auto&q:x)q*=d;return true;}
int main(int ac,char**av){long T=atol(av[1]);int NT=atoi(av[2]);
 for(int m=0;m<16;m++)for(int i=0,w=1;i<4;i++,w*=3)if(m>>i&1)E[m]+=w;
 ifstream in("f.txt");in>>n;nm.resize(n);H.resize(n);for(int k=0;k<n;k++){in>>nm[k];long v[32];for(auto&q:v)in>>q;for(int m=0;m<16;m++)H[k][m]=v[m]-24*v[m+16];}
 vector<array<int,2>> P;{ifstream p(av[3]);int a,b;while(p>>a>>b)P.push_back({a,b});}
 vector<array<int,4>> res(P.size());atomic<size_t> nx{0};
 auto run=[&]{vector<Q> x;for(size_t i;(i=nx++)<P.size();){int p[2]={P[i][0],P[i][1]};
   for(int k=0;k<4;k++){long lo[4]={T,T,T,T};lo[k]=1;res[i][k]=cert(p,lo,x);}}};
 vector<thread> th;for(int t=0;t<NT;t++)th.emplace_back(run);for(auto&t:th)t.join();
 ofstream o(av[4]);long all=0;for(size_t i=0;i<P.size();i++){auto&r=res[i];bool a=r[0]&&r[1]&&r[2]&&r[3];all+=a;
  o<<P[i][0]<<' '<<P[i][1]<<" | slots "<<r[0]<<' '<<r[1]<<' '<<r[2]<<' '<<r[3]<<(a?" all":"")<<'\n';}
 printf("pairs %zu, all four slots certified %ld\n",P.size(),all);}
