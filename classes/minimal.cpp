// Smallest possible max(a,b,c,d) for every division-free class, exact integer arithmetic.
// For all a<=b<=c<=M solves every formula for d>=c. A class whose best d is <= M is proven minimal:
// any smaller solution would have c<=d<=M and so be found here.
// usage: ./minimal M THREADS   -> lines "max a b c d | formula ids (canonical labels)"; a b c d ascending
#include <bits/stdc++.h>
using namespace std; typedef long long ll; typedef vector<short> V;
int main(int ac,char**av){ int M=atoi(av[1]),NT=atoi(av[2]); ifstream in("f.txt"); int n; in>>n;
 vector<string> nm(n); vector<array<ll,32>> F(n); vector<int> P;
 for(int k=0;k<n;k++){ in>>nm[k]; for(auto&x:F[k]) in>>x; bool p=llabs(F[k][16])==1; for(int m=17;m<32;m++) if(F[k][m]) p=false; if(p) P.push_back(k); }
 vector<V> pr(24,V(n)); for(auto&p:pr) for(auto&x:p) in>>x;
 auto can=[&](const V&s){ V b; for(auto&p:pr){ V t; for(int x:s) t.push_back(p[x]); sort(t.begin(),t.end()); if(b.empty()||t<b) b=t; } return b; };
 typedef array<ll,4> Q; auto better=[](const Q&x,const Q&y){ return make_tuple(x[3],x[2],x[1],x[0])<make_tuple(y[3],y[2],y[1],y[0]); };
 map<V,Q> best; mutex mu; atomic<int> nc{1}; int np=P.size();
 auto work=[&]{ map<V,Q> loc; vector<Q> one(n,Q{0,0,0,LLONG_MAX}); vector<array<ll,4>> H(np); vector<pair<ll,short>> hit; V always,t;
  auto put=[&](const V&s,const Q&q){ if(s.size()==1){ if(better(q,one[s[0]])) one[s[0]]=q; return; }
    auto it=loc.find(s); if(it==loc.end()) loc.emplace(s,q); else if(better(q,it->second)) it->second=q; };
  for(int c;(c=nc++)<=M;) for(ll b=1;b<=c;b++) for(ll a=1;a<=b;a++){ hit.clear(); always.clear();
    ll m[8]={1,a,b,a*b,c,a*c,b*c,a*b*c};
    for(int i=0;i<np;i++){ auto&f=F[P[i]]; ll A=-24*f[16],B=0; for(int j=0;j<8;j++){ A+=f[j]*m[j]; B+=f[j+8]*m[j]; }
      if(!B){ if(!A) always.push_back(P[i]); continue; }
      if((A>0)==(B>0)||llabs(A)<c*llabs(B)) continue; if(A%B==0) hit.push_back({-A/B,(short)P[i]}); }
    sort(hit.begin(),hit.end()); ll gen=c;
    for(size_t i=0;i<hit.size();){ size_t j=i; t=always; while(j<hit.size()&&hit[j].first==hit[i].first) t.push_back(hit[j++].second);
      if(hit[i].first==gen) gen++; if(!always.empty()) sort(t.begin(),t.end()); put(t,{a,b,c,hit[i].first}); i=j; }
    if(!always.empty()) put(always,{a,b,c,gen}); }
  lock_guard<mutex> l(mu); for(int k=0;k<n;k++) if(one[k][3]!=LLONG_MAX) loc[V{(short)k}]=one[k];
  for(auto&[s,q]:loc){ V z=can(s); auto it=best.find(z); if(it==best.end()) best.emplace(z,q); else if(better(q,it->second)) it->second=q; } };
 vector<thread> th; for(int i=0;i<NT;i++) th.emplace_back(work); for(auto&x:th) x.join();
 for(auto&[s,q]:best){ printf("%lld %lld %lld %lld %lld |",q[3],q[0],q[1],q[2],q[3]); for(int k:s) printf(" %d",k); puts(""); } }
