// Exact certificates for pairs of formulas (no floating point anywhere).
// usage: ./cert B THREADS STRIDE class-files...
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
int main(int ac,char**av){long B=atol(av[1]);int NT=atoi(av[2]),st=atoi(av[3]);
 for(int m=0;m<16;m++)for(int i=0,w=1;i<4;i++,w*=3)if(m>>i&1)E[m]+=w;
 ifstream in("f.txt");in>>n;nm.resize(n);H.resize(n);for(int k=0;k<n;k++){in>>nm[k];long v[32];for(auto&q:v)in>>q;for(int m=0;m<16;m++)H[k][m]=v[m]-24*v[m+16];}
 pr.assign(24,vector<int>(n));for(auto&p:pr)for(auto&q:p)in>>q;
 unordered_map<string,int> id;for(int k=0;k<n;k++)id[nm[k]]=k;
 vector<int> best((size_t)n*n,INT_MAX);for(auto&p:pr)for(int i=0;i<n;i++)for(int j=0;j<n;j++){int a=min(p[i],p[j]),b=max(p[i],p[j]);best[i*n+j]=min(best[i*n+j],a*n+b);}
 vector<char> seen((size_t)n*n),orb((size_t)n*n);for(int i=0;i<n;i++)for(int j=0;j<i;j++)orb[best[i*n+j]]=1;
 for(int f=4;f<ac;f++){ifstream c(av[f]);string l;while(getline(c,l)){stringstream ss(l.substr(l.rfind('|')+1));vector<int> s;string t;while(ss>>t)s.push_back(id.at(t));for(size_t i=0;i<s.size();i++)for(size_t j=0;j<i;j++)seen[best[s[i]*n+s[j]]]=1;}}
 vector<int> un,ctl;for(int k=0;k<n*n;k++)if(orb[k])(seen[k]?ctl:un).push_back(k);
 size_t total=un.size();vector<int> w;for(size_t i=0;i<un.size();i+=st)w.push_back(un[i]);un=w;w.clear();for(size_t i=0;i<ctl.size();i+=ctl.size()/200)w.push_back(ctl[i]);ctl=w;
 vector<int> res(un.size()),cres(ctl.size());vector<string> out(un.size());atomic<size_t> nx{0},cx{0};
 auto run=[&]{const long one[4]={1,1,1,1};vector<Q> x;
  for(size_t i;(i=cx++)<ctl.size();){int p[2]={ctl[i]/n,ctl[i]%n};cres[i]=cert(p,one,x);}
  for(size_t i;(i=nx++)<un.size();){int p[2]={un[i]/n,un[i]%n};string h=to_string(p[0])+" "+to_string(p[1])+" ";
   auto pt=[&](const long*lo){string s=h;for(int j=0;j<4;j++)s+=to_string(lo[j])+" ";for(auto&q:x)s+=q.get_str()+" ";return s+"\n";};
   if(cert(p,one,x)){res[i]=1;out[i]=pt(one);continue;}
   res[i]=2;for(int k=3;k>=0;k--){long lo[4]={B,B,B,B};lo[k]=1;if(!cert(p,lo,x)){res[i]=0;out[i].clear();break;}out[i]+=pt(lo);}}};
 vector<thread> th;for(int t=0;t<NT;t++)th.emplace_back(run);for(auto&t:th)t.join();
 printf("control: %ld of %zu solvable pairs wrongly certified\n",(long)count(cres.begin(),cres.end(),1),ctl.size());
 printf("no witness %zu, tested %zu: impossible %ld, bounded %ld, open %ld\n",total,un.size(),(long)count(res.begin(),res.end(),1),(long)count(res.begin(),res.end(),2),(long)count(res.begin(),res.end(),0));
 if(st==1){ofstream c("certs.txt"),b("c_bounded.txt"),o("c_open.txt");for(size_t i=0;i<un.size();i++){int f=un[i]/n,g=un[i]%n;c<<out[i];if(res[i]!=1)(res[i]?b:o)<<f<<' '<<g<<" 2 "<<nm[f]<<' '<<nm[g]<<'\n';}}}
