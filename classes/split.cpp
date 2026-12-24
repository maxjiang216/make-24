// Closes open pairs using integrality. usage: ./split B THREADS SECONDS pairs-file
// 1. Find numbers forced <B: x|24 when f = x*(integer polynomial); x,y<24 when (x+y) is a
//    factor of a polynomial f; or an exact certificate that x>=B is impossible.
// 2. Two such numbers: closed. One: for each allowed value, certify that the other three
//    are not all >=B. Closed pairs have two numbers <B, so `bounded B-1` decides them.
#include <bits/stdc++.h>
#include <gmpxx.h>
using namespace std; typedef mpz_class Z; typedef mpq_class Q;
int n; vector<string> nm; vector<array<long,16>> H; vector<vector<int>> pr; int E[16];
bool cert(const int p[2],const long lo[4],vector<Q>&x,int fix=-1){
 static thread_local vector<vector<Q>> M; vector<array<Z,32>> A(81);
 for(int z=0;z<2;z++){array<Z,16> s;for(int m=0;m<16;m++)if(H[p[z]][m]){Z c=H[p[z]][m];for(int i=0;i<4;i++)if(m>>i&1)c*=lo[i];int mm=fix<0?m:m&~(1<<fix);for(int t=mm;;t=(t-1)&mm){s[t]+=c;if(!t)break;}}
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

string p_line(array<int,2> p,int r){return to_string(p[0])+" "+to_string(p[1])+" "+to_string(r)+" "+nm[p[0]]+" "+nm[p[1]]+"\n";}
int main(int ac,char**av){long B=atol(av[1]);int NT=atoi(av[2]);double lim=atof(av[3]);
 for(int m=0;m<16;m++)for(int i=0,w=1;i<4;i++,w*=3)if(m>>i&1)E[m]+=w;
 ifstream in("f.txt");in>>n;nm.resize(n);H.resize(n);vector<int> dv(n),sm(n);
 for(int k=0;k<n;k++){in>>nm[k];long v[32];for(auto&q:v)in>>q;for(int m=0;m<16;m++)H[k][m]=v[m]-24*v[m+16];
  bool poly=abs(v[16])==1;for(int m=17;m<32;m++)if(v[m])poly=false;if(!poly)continue;
  for(int i=0;i<4;i++){bool all=true;for(int m=0;m<16;m++)if(v[m]&&!(m>>i&1))all=false;if(all)dv[k]|=1<<i;
   for(int j=0;j<i;j++){bool f=true;for(int m=0;m<16;m++){int bi=m>>i&1,bj=m>>j&1;if(bi==bj){if(v[m])f=false;}else if(v[m]!=v[m^(1<<i)^(1<<j)])f=false;}if(f)sm[k]|=1<<i|1<<j;}}}
 vector<array<int,2>> P;ifstream q(av[4]);{int a,b,r;string u,v;while(q>>a>>b>>r>>u>>v)P.push_back({a,b});}
 vector<int> res(P.size(),-1);atomic<size_t> nx{0};auto t0=chrono::steady_clock::now();
 auto run=[&]{vector<Q> x;for(size_t i;(i=nx++)<P.size();){if(chrono::duration<double>(chrono::steady_clock::now()-t0).count()>lim)return;
  const int*p=P[i].data();int d=dv[p[0]]|dv[p[1]],s=sm[p[0]]|sm[p[1]],bd=d|s;
  for(int v=0;v<4;v++)if(!(bd>>v&1)){long lo[4]={1,1,1,1};lo[v]=B;if(cert(p,lo,x))bd|=1<<v;}
  if(__builtin_popcount(bd)>=2){res[i]=2;continue;}
  res[i]=0;if(!bd)continue;int v=__builtin_ctz(bd);bool ok=true;
  for(long a=1;a<B&&ok;a++){if((d>>v&1)&&24%a)continue;long lo[4]={B,B,B,B};lo[v]=a;ok=cert(p,lo,x,v);}
  res[i]=ok?1:3;}};
 vector<thread> th;for(int t=0;t<NT;t++)th.emplace_back(run);for(auto&t:th)t.join();
 long c[5]={};for(int r:res)c[r+1]++;
 printf("pairs %zu: closed (two bounded) %ld, closed (one bounded, split) %ld, one bounded but open %ld, nothing bounded %ld, not reached %ld\n",P.size(),c[3],c[2],c[4],c[1],c[0]);
 ofstream o("c_open2.txt");for(size_t i=0;i<P.size();i++)if(res[i]<=0||res[i]==3)o<<p_line(P[i],res[i]);}
