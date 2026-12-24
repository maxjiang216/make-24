// usage: ./bounded2 M pairs-file THREADS   (bounded.cpp with a complete treatment of shared lines)
// Finds a solution with any two of the four numbers <=M, or shows there is none.
// Exact integer arithmetic; does not rely on en3. Solves every crossing point too.
// For pairs whose second smallest number is <=M: find (small,small) choices where the two
// curves in the other two numbers share a component, and list its integer points exactly.
#include <bits/stdc++.h>
using namespace std; typedef long long ll; typedef __int128 LL;
int n; vector<array<ll,32>> F;
bool ok(int k,array<ll,4> x){LL N=0,D=0;for(int m=0;m<16;m++){LL p=1;for(int i=0;i<4;i++)if(m>>i&1)p*=x[i];N+=p*F[k][m];D+=p*F[k][m+16];}return D!=0&&N==24*D;}
int main(int ac,char**av){int M=atoi(av[1]),NT=ac>3?atoi(av[3]):5;ifstream i("f.txt");i>>n;F.resize(n);string s;for(auto&f:F){i>>s;for(auto&x:f)i>>x;}
vector<array<int,2>> P;vector<string> nm;ifstream q(av[2]);{int a,b,r;string u,v;while(q>>a>>b>>r>>u>>v){P.push_back({a,b});nm.push_back(u+" "+v);}}
atomic<size_t> nx{0};mutex mu;ll shared=0,wit=0;
auto work=[&]{for(size_t z;(z=nx++)<P.size();){bool got=false;ll sh=0;array<ll,4> W{};
 for(int u=0;u<4&&!got;u++)for(int v=u+1;v<4&&!got;v++){int w[2],t=0;for(int k=0;k<4;k++)if(k!=u&&k!=v)w[t++]=k;
  ll co[2][4][4];for(int g=0;g<2;g++)for(int h=0;h<4;h++)for(int l=0;l<4;l++){int m=(h&1?1<<w[0]:0)|(h&2?1<<w[1]:0)|(l&1?1<<u:0)|(l&2?1<<v:0);co[g][h][l]=F[P[z][g]][m]-24*F[P[z][g]][m+16];}
  for(ll a=1;a<=M&&!got;a++)for(ll b=1;b<=M&&!got;b++){ll k[2][4];for(int g=0;g<2;g++)for(int h=0;h<4;h++)k[g][h]=co[g][h][0]+co[g][h][1]*a+co[g][h][2]*b+co[g][h][3]*a*b;
   bool z0=!k[0][0]&&!k[0][1]&&!k[0][2]&&!k[0][3],z1=!k[1][0]&&!k[1][1]&&!k[1][2]&&!k[1][3];
   // k0 + k1 c + k2 d + k3 cd = 0 ; resultant in d of the two
   auto tr=[&](LL c,LL d){if(got||c<1||d<1||c>(LL)4e17||d>(LL)4e17)return;array<ll,4> x;x[u]=a;x[v]=b;x[w[0]]=(ll)c;x[w[1]]=(ll)d;if(ok(P[z][0],x)&&ok(P[z][1],x)){got=true;W=x;}};
   if(!z0&&!z1){auto&f=k[0];auto&g=k[1];LL Pq=(LL)f[1]*g[3]-(LL)g[1]*f[3],S=(LL)f[0]*g[2]-(LL)g[0]*f[2],Qq=(LL)f[1]*g[2]+(LL)f[0]*g[3]-(LL)g[1]*f[2]-(LL)g[0]*f[3];
    if(Pq||Qq||S){auto at=[&](LL c){if(c<1||c>(LL)4e17)return;for(auto h:{k[0],k[1]}){LL u0=h[0]+h[1]*c,u1=h[2]+h[3]*c;if(u1){if(u0%u1==0)tr(c,-u0/u1);return;}if(u0)return;}for(int d=1;d<60;d++)tr(c,d);};
     if(!Pq){if(Qq&&S%Qq==0)at(-S/Qq);}
     else{LL D=Qq*Qq-4*Pq*S;if(D>=0){LL r=(LL)sqrtl((long double)D);while(r*r>D)r--;while((r+1)*(r+1)<=D)r++;if(r*r==D)for(LL q:{-Qq+r,-Qq-r})if(q%(2*Pq)==0)at(q/(2*Pq));}}
     continue;}}
   sh++;
   if(z0&&z1){for(int c=1;c<30;c++)for(int d=1;d<30;d++)tr(c,d);continue;}
   auto&f=z0?k[1]:k[0];ll G=0;for(int h=0;h<4;h++)G=__gcd(G,llabs(f[h]));ll A=f[3]/G,Bc=f[1]/G,Bd=f[2]/G,C=f[0]/G;
   if(A){LL K=(LL)Bc*Bd-(LL)A*C; // (A c+Bd)(A d+Bc)=K
    if(K==0){for(int t=1;t<60;t++){if((-Bd)%A==0)tr(-Bd/A,t);if((-Bc)%A==0)tr(t,-Bc/A);}}
    else{LL aK=K<0?-K:K;for(LL e=1;e*e<=aK;e++)if(aK%e==0)for(LL x:{e,-e,aK/e,-aK/e}){LL y=K/x;if((x-Bd)%A==0&&(y-Bc)%A==0)tr((x-Bd)/A,(y-Bc)/A);}}}
   else if(!Bd){if(Bc&&(-C)%Bc==0)for(int t=1;t<60;t++)tr(-C/Bc,t);}
   else{ // Bc c + Bd d + C = 0, Bd != 0. Each denominator is zero at <=2 points of the line (or on all of it),
         // so 6 distinct positive points decide whether a valid one exists.
    ll per=llabs(Bd);auto hit=[&](LL c){return ((LL)Bc*c+C)%Bd==0;};ll c0=0,step=per/__gcd(per,llabs(Bc));
    for(ll c=1;c<=step&&!c0;c++)if(hit(c))c0=c;
    if(c0){LL c=c0;if(Bc&&(Bc>0)!=(Bd>0)){ // d increases with c: jump to the first c with d>=1
      LL num=(Bd>0?(LL)Bd+C:-((LL)Bd+C)),q=llabs(Bc);if(num>q*c){LL need=(num+q-1)/q;c+=(need-c+step-1)/step*step;}}
     for(int t=0;t<6&&!got;t++,c+=step)tr(c,-((LL)Bc*c+C)/Bd);}}
  }}
 lock_guard<mutex> l(mu);shared+=sh>0;if(got){wit++;cout<<"WITNESS "<<W[0]<<' '<<W[1]<<' '<<W[2]<<' '<<W[3]<<" "<<nm[z]<<"\n";}}};
vector<thread> th;for(int t=0;t<NT;t++)th.emplace_back(work);for(auto&t:th)t.join();
printf("pairs %zu, with overlapping curves somewhere %lld, new witnesses %lld, no integer solution %lld\n",P.size(),shared,wit,(ll)P.size()-wit);}
