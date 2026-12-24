// usage: ./bounded3 M pairs-file THREADS [M0]
// bounded2 for large M: finds a solution with two of the four numbers in [1, M] (at least one > M0 when M0 is
// given, so a run can extend an earlier one), or shows there is none.
// Differences from bounded2: no overflow (int128 fast path, checked 256-bit fallback that aborts on overflow),
// no cap on the size of the other two numbers, work split into (pair, slot pair, a) chunks for load balance.
// Shared components (both curves in c,d degenerate at some (a,b)) are not searched here: they are printed as
// SHARED lines to settle separately, and counted in the summary.
#include <bits/stdc++.h>
#include <boost/multiprecision/cpp_int.hpp>
using namespace std; typedef long long ll; typedef __int128 LL;
namespace mp = boost::multiprecision;
typedef mp::number<mp::cpp_int_backend<256,256,mp::signed_magnitude,mp::checked,void>> Z;   // throws on overflow
int n; vector<array<ll,32>> F;
static Z z(LL v){bool neg=v<0;unsigned __int128 u=neg?-(unsigned __int128)v:(unsigned __int128)v;Z r=(unsigned long long)(u>>64);r<<=64;r+=(unsigned long long)u;return neg?-r:r;}
bool ok(int k,const array<Z,4>&x){Z N=0,D=0;for(int m=0;m<16;m++){Z p=1;for(int i=0;i<4;i++)if(m>>i&1)p*=x[i];N+=p*F[k][m];D+=p*F[k][m+16];}return D!=0&&N==24*D;}
int main(int ac,char**av){ll M=atoll(av[1]),M0=ac>4?atoll(av[4]):0;int NT=ac>3?atoi(av[3]):5;
ifstream i("f.txt");i>>n;F.resize(n);string s;for(auto&f:F){i>>s;for(auto&x:f)i>>x;}
vector<array<int,2>> P;vector<string> nm;ifstream q(av[2]);{int a,b,r;string u,v;while(q>>a>>b>>r>>u>>v){P.push_back({a,b});nm.push_back(u+" "+v);}}
// chunk = (pair z, slot pair index sp in 0..5, a); b runs over [1,M], skipping b<=M0 when a<=M0
struct C{int z,sp;ll a;};vector<C> J;for(int z=0;z<(int)P.size();z++)for(int sp=0;sp<6;sp++)for(ll a=1;a<=M;a++)J.push_back({z,sp,a});
vector<char> got(P.size(),0);atomic<size_t> nx{0};mutex mu;atomic<ll> nshared{0},nbig{0};
auto work=[&]{for(size_t jj;(jj=nx++)<J.size();){auto [zz,sp,a]=J[jj];if(got[zz])continue;
  static const int UV[6][2]={{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}};int u=UV[sp][0],v=UV[sp][1],w[2],t=0;for(int k=0;k<4;k++)if(k!=u&&k!=v)w[t++]=k;
  ll co[2][4][4];for(int g=0;g<2;g++)for(int h=0;h<4;h++)for(int l=0;l<4;l++){int m=(h&1?1<<w[0]:0)|(h&2?1<<w[1]:0)|(l&1?1<<u:0)|(l&2?1<<v:0);co[g][h][l]=F[P[zz][g]][m]-24*F[P[zz][g]][m+16];}
  for(ll b=(a<=M0?M0+1:1);b<=M&&!got[zz];b++){LL k[2][4];for(int g=0;g<2;g++)for(int h=0;h<4;h++)k[g][h]=(LL)co[g][h][0]+(LL)co[g][h][1]*a+(LL)co[g][h][2]*b+(LL)co[g][h][3]*a*b;
   bool z0=!k[0][0]&&!k[0][1]&&!k[0][2]&&!k[0][3],z1=!k[1][0]&&!k[1][1]&&!k[1][2]&&!k[1][3];
   auto tr=[&](const Z&c,const Z&d){if(c<1||d<1)return;array<Z,4> x;x[u]=a;x[v]=b;x[w[0]]=c;x[w[1]]=d;
     if(ok(P[zz][0],x)&&ok(P[zz][1],x)){lock_guard<mutex> l(mu);if(!got[zz]){got[zz]=1;cout<<"WITNESS "<<x[0]<<' '<<x[1]<<' '<<x[2]<<' '<<x[3]<<" "<<nm[zz]<<endl;}}};
   // k0 + k1 c + k2 d + k3 cd = 0 for each curve; d eliminated: Pq c^2 + Qq c + S = 0
   auto at=[&](const Z&c){if(c<1)return;for(int g=0;g<2;g++){Z u0=z(k[g][0])+z(k[g][1])*c,u1=z(k[g][2])+z(k[g][3])*c;
     if(u1!=0){if(u0%u1==0)tr(c,-u0/u1);return;}if(u0!=0)return;}for(int d=1;d<60;d++)tr(c,d);};
   if(!z0&&!z1){auto&f=k[0];auto&g=k[1];LL Pq=f[1]*g[3]-g[1]*f[3],S=f[0]*g[2]-g[0]*f[2],Qq=f[1]*g[2]+f[0]*g[3]-g[1]*f[2]-g[0]*f[3];
    if(Pq||Qq||S){
     if(!Pq){if(Qq&&S%Qq==0)at(z(-S/Qq));}
     else{const LL L62=(LL)1<<62;bool small=Qq<L62&&Qq>-L62&&Pq<L62&&Pq>-L62&&S<L62&&S>-L62;
      if(small){LL D=Qq*Qq-4*Pq*S;if(D>=0){LL r=(LL)sqrtl((long double)D);while(r*r>D)r--;while((r+1)*(r+1)<=D)r++;
        if(r*r==D)for(LL qq:{-Qq+r,-Qq-r})if(qq%(2*Pq)==0)at(z(qq/(2*Pq)));}}
      else{nbig++;Z D=z(Qq)*z(Qq)-4*z(Pq)*z(S);if(D>=0){Z r=mp::sqrt(D);if(r*r==D)for(Z qq:{-z(Qq)+r,-z(Qq)-r})if(qq%(2*z(Pq))==0)at(qq/(2*z(Pq)));}}}
     continue;}}
   nshared++;{lock_guard<mutex> l(mu);cout<<"SHARED "<<nm[zz]<<" slots "<<"abcd"[u]<<"abcd"[v]<<" = "<<a<<' '<<b<<endl;}
  }}};
vector<thread> th;for(int t=0;t<NT;t++)th.emplace_back(work);for(auto&t:th)t.join();
ll w=0;for(auto g:got)w+=g;
printf("M %lld (from %lld), pairs %zu, witnesses %lld, shared-component points %lld (not searched), 256-bit cases %lld, pairs without witness %lld\n",M,M0,P.size(),w,(ll)nshared,(ll)nbig,(ll)P.size()-w);}
