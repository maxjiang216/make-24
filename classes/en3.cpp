// Fix two smallest a<=b<=M. Candidate c: all c<=C0, plus every integer c>=b where two
// distinct curves f(a,b,c,d)=24, g(a,b,c,d)=24 meet (or a curve has a vertical component).
// For each (a,b,c), d is solved exactly. So c,d are unbounded for isolated points.
#include <bits/stdc++.h>
using namespace std; typedef long long ll; typedef __int128 LL; typedef long double ld; typedef vector<short> V;
struct R{ll a,b,c,d;}; struct G{R r;ll n;};
int main(int ac,char**av){int M=atoi(av[1]);ll C0=atoll(av[2]);int NT=atoi(av[3]);
ifstream i("f.txt");int n;i>>n;vector<string> nm(n);vector<array<ll,32>> F(n);
for(int k=0;k<n;k++){i>>nm[k];for(auto&x:F[k])i>>x;}
vector<V> pr(24,V(n));for(auto&p:pr)for(auto&x:p)i>>x;
vector<pair<int,int>> job;for(int b=M;b>=1;b--)for(int a=1;a<=b;a++)job.push_back({a,b});
atomic<size_t> nx{0};mutex mu;map<V,G> tot;ll ntri=0;
auto better=[](const R&x,const R&y){return make_tuple(x.b,max(x.c,x.d))<make_tuple(y.b,max(y.c,y.d));};
auto work=[&]{map<V,V> cache;map<V,G> cls;ll nt=0;vector<pair<ll,short>> h;V all;vector<array<ll,8>> K(n);
auto rec=[&](V s,R r){sort(s.begin(),s.end());auto it=cache.find(s);if(it==cache.end()){V b;for(auto&p:pr){V t;for(int x:s)t.push_back(p[x]);sort(t.begin(),t.end());if(b.empty()||t<b)b=t;}it=cache.emplace(s,b).first;}
 auto [j,nw]=cls.emplace(it->second,G{r,0});j->second.n++;if(better(r,j->second.r))j->second.r=r;};
for(size_t q;(q=nx++)<job.size();){ll a=job[q].first,b=job[q].second;ll mo[4]={1,a,b,a*b};
 for(int k=0;k<n;k++)for(int t=0;t<8;t++){K[k][t]=0;int base=(t&4?16:0)+(t&2?8:0)+(t&1?4:0);for(int m=0;m<4;m++)K[k][t]+=F[k][base+m]*mo[m];}
 // A = (A1 c + A0), B = (B1 c + B0), A d = B
 vector<array<ll,4>> L;vector<ll> C;for(ll c=b;c<=C0;c++)C.push_back(c);
 auto lin=[&](ll p,ll q){if(p&&q%p==0&&-q/p>=b)C.push_back(-q/p);};
 for(auto&k:K){ll A0=k[2]-24*k[6],A1=k[3]-24*k[7],B0=24*k[4]-k[0],B1=24*k[5]-k[1];lin(A1,A0);lin(B1,B0);
  ll g=__gcd(__gcd(llabs(A0),llabs(A1)),__gcd(llabs(B0),llabs(B1)));if(!g)continue;
  for(ll x:{A1,A0,B1,B0})if(x){if(x<0)g=-g;break;}
  if(A0||A1)L.push_back({A1/g,A0/g,B1/g,B0/g});}
 sort(L.begin(),L.end());L.erase(unique(L.begin(),L.end()),L.end());
 for(size_t x=0;x<L.size();x++)for(size_t y=0;y<x;y++){auto&f=L[x];auto&g=L[y];
  LL P=(LL)f[2]*g[0]-(LL)g[2]*f[0],Q=(LL)f[2]*g[1]+(LL)f[3]*g[0]-(LL)g[2]*f[1]-(LL)g[3]*f[0],S=(LL)f[3]*g[1]-(LL)g[3]*f[1];
  auto tr=[&](ld r){if(!(r>=b-1&&r<1e15L))return;LL c=(LL)llroundl(r);if(c>=b&&(P*c+Q)*c+S==0)C.push_back((ll)c);};
  if(P==0){if(Q)tr(-(ld)S/(ld)Q);}
  else{ld D=(ld)Q*Q-4*(ld)P*S;if(D<0){if(D>-1e-9L*(ld)Q*Q)D=0;else continue;}ld w=-((ld)Q+(Q>=0?1:-1)*sqrtl(D))/2;tr(w/(ld)P);if(w!=0)tr((ld)S/w);}}
 sort(C.begin(),C.end());C.erase(unique(C.begin(),C.end()),C.end());nt+=C.size();
 for(ll c:C){h.clear();all.clear();
  for(int k=0;k<n;k++){auto&t=K[k];LL q0=t[0]+(LL)t[1]*c,p=t[2]+(LL)t[3]*c,s=t[4]+(LL)t[5]*c,r=t[6]+(LL)t[7]*c;LL A=p-24*r,B=24*s-q0;
   if(A==0){if(B==0&&(r||s))all.push_back(k);}
   else if((A>0)==(B>0)&&B!=0){LL d;if(A>-(1LL<<62)&&A<(1LL<<62)&&B>-(1LL<<62)&&B<(1LL<<62)){if((ll)B%(ll)A)continue;d=(ll)B/(ll)A;}else{if(B%A)continue;d=B/A;}
    if(d>=b&&d<(1LL<<62)&&r*d+s!=0)h.push_back({(ll)d,(short)k});}}
  sort(h.begin(),h.end());
  for(size_t x=0;x<h.size();){size_t y=x;V s=all;while(y<h.size()&&h[y].first==h[x].first)s.push_back(h[y++].second);rec(s,{a,b,c,h[x].first});x=y;}
  if(!all.empty()){ll d=b;auto bad=[&]{for(auto&z:h)if(z.first==d)return true;for(int k:all){auto&t=K[k];if(((LL)t[6]+(LL)t[7]*c)*d+t[4]+(LL)t[5]*c==0)return true;}return false;};while(bad())d++;rec(all,{a,b,c,d});}}
}
lock_guard<mutex> l(mu);ntri+=nt;for(auto&[k,g]:cls){auto [j,nw]=tot.emplace(k,g);if(!nw){j->second.n+=g.n;if(better(g.r,j->second.r))j->second.r=g.r;}}};
vector<thread> th;for(int t=0;t<NT;t++)th.emplace_back(work);for(auto&t:th)t.join();
map<ll,ll> nb;ll mx=0;R mr{};for(auto&[k,g]:tot){nb[g.r.b]++;ll m=max(g.r.c,g.r.d);if(m>mx){mx=m;mr=g.r;}}
ll cum=0;for(int b=1;b<=M;b++){cum+=nb[b];printf("b<=%d:%lld(+%lld) ",b,cum,nb[b]);}
printf("\nTOTAL M=%d C0=%lld triples=%lld classes=%zu largest needed entry %lld at %lld %lld %lld %lld\n",M,C0,ntri,tot.size(),mx,mr.a,mr.b,mr.c,mr.d);
ofstream o("classes3_"+to_string(M)+".txt");for(auto&[s,g]:tot){o<<g.r.a<<' '<<g.r.b<<' '<<g.r.c<<' '<<g.r.d<<" |"<<g.n<<"|";for(int x:s)o<<' '<<nm[x];o<<'\n';}}
