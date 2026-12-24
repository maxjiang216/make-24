// Closes the sampling gap of en3/en4/en5 for division-free formulas. For all a<=b<=M, collect the
// irreducible curve components in (c,d) lying on >=2 formulas. Infinite lines: the generic
// solution set occurs, so it must be a known class. Finite curves: check every integer point.
// usage: ./shared M THREADS class-files...
#include <bits/stdc++.h>
using namespace std; typedef long long ll; typedef __int128 LL; typedef vector<short> V;
int main(int ac,char**av){int M=atoi(av[1]),NT=atoi(av[2]);ifstream in("f.txt");int n;in>>n;vector<string> nm(n);vector<array<ll,32>> F(n);vector<int> P;unordered_map<string,int> id;
 for(int k=0;k<n;k++){in>>nm[k];id[nm[k]]=k;for(auto&x:F[k])in>>x;bool p=llabs(F[k][16])==1;for(int m=17;m<32;m++)if(F[k][m])p=false;if(p)P.push_back(k);}
 vector<V> pr(24,V(n));for(auto&p:pr)for(auto&x:p)in>>x;vector<char> po(n);for(int k:P)po[k]=1;
 auto can=[&](const V&s){V b;for(auto&p:pr){V t;for(int x:s)t.push_back(p[x]);sort(t.begin(),t.end());if(b.empty()||t<b)b=t;}return b;};
 set<V> K;{map<V,int> seen;for(int f=3;f<ac;f++){ifstream c(av[f]);string l;while(getline(c,l)){stringstream q(l.substr(l.rfind('|')+1));V s;string t;while(q>>t){int k=id.at(t);if(po[k])s.push_back(k);}sort(s.begin(),s.end());if(!s.empty()&&seen.emplace(s,1).second)K.insert(can(s));}}}
 printf("known division-free classes %zu\n",K.size());
 atomic<int> nb{M};mutex mu;map<V,array<ll,4>> miss;ll nl=0,nf=0,np=0;
 auto work=[&]{map<V,bool> memo;ll l1=0,l2=0,l3=0;auto known=[&](const V&s){auto it=memo.find(s);if(it!=memo.end())return it->second;return memo[s]=K.count(can(s))>0;};
  auto rep=[&](const V&s,ll a,ll b,ll c,ll d){lock_guard<mutex> l(mu);miss.emplace(can(s),array<ll,4>{a,b,c,d});};
  for(int b;(b=nb--)>=1;)for(ll a=1;a<=b;a++){map<array<ll,4>,V> G;vector<array<ll,4>> H(n);
   for(int k:P){auto&f=F[k];ll v[4];for(int h=0;h<4;h++){int o=(h&1?4:0)+(h&2?8:0);v[h]=(f[o]-24*f[o+16])+f[o+1]*a+f[o+2]*b+f[o+3]*a*b;}H[k]={v[0],v[1],v[2],v[3]};
    auto add=[&](array<ll,4> w){ll g=0;for(ll x:w)g=__gcd(g,llabs(x));if(!g){fprintf(stderr,"identity\n");abort();}for(ll x:w)if(x){if(x<0)g=-g;break;}for(ll&x:w)x/=g;if(!w[1]&&!w[2]&&!w[3])return;G[w].push_back(k);};
    if(v[3]&&(LL)v[0]*v[3]==(LL)v[1]*v[2]){add({v[2],v[3],0,0});add({v[1],0,v[3],0});}else add(H[k]);}
   for(auto&[w,s]:G){if(s.size()<2)continue;auto[k0,k1,k2,k3]=w;
    auto pt=[&](ll c,ll d){if(c<1||d<1)return;l3++;V t;for(int k:P){auto&h=H[k];if((LL)h[0]+(LL)h[1]*c+((LL)h[2]+(LL)h[3]*c)*d==0)t.push_back(k);}if(!known(t))rep(t,a,b,c,d);};
    if(k3){l2++;LL K0=(LL)k1*k2-(LL)k0*k3;LL A=K0<0?-K0:K0;for(LL e=1;e*e<=A;e++)if(A%e==0)for(LL x:{e,-e,A/e,-(A/e)}){LL y=K0/x;if((x-k2)%k3==0&&(y-k1)%k3==0)pt((ll)((x-k2)/k3),(ll)((y-k1)/k3));}}
    else if(!k1||!k2){ll q=k1?k1:k2;if((-k0)%q||-k0/q<1)continue;l1++;if(!known(s))rep(s,a,b,k1?-k0/q:0,k1?0:-k0/q);}
    else{if(k0%__gcd(llabs(k1),llabs(k2)))continue;if((k1>0)!=(k2>0)){l1++;if(!known(s))rep(s,a,b,0,0);}
     else{l2++;for(ll c=1;(LL)k1*c*(k1>0?1:-1)<=llabs(k0);c++){ll r=-(k0+k1*c);if(r%k2==0)pt(c,r/k2);}}}}}
  lock_guard<mutex> l(mu);nl+=l1;nf+=l2;np+=l3;};
 vector<thread> th;for(int t=0;t<NT;t++)th.emplace_back(work);for(auto&t:th)t.join();
 printf("a<=b<=%d: infinite shared lines %lld, finite shared curves %lld (%lld points)\nclasses NOT in the known list: %zu\n",M,nl,nf,np,miss.size());
 int z=0;for(auto&[s,x]:miss){if(z++>=15)break;printf("  a=%lld b=%lld c=%lld d=%lld :",x[0],x[1],x[2],x[3]);for(int k:s)printf(" %s",nm[k].c_str());puts("");}}
