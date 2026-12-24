// Fast search for classes with >=2 solutions. usage: ./en4 BLO BHI THREADS [SCAN]
// For all a<=b, BLO<=b<=BHI, finds every b<=c<=d where two distinct curves f=24, g=24 cross.
// Curves with several formulas on them (or a shared line d=const) are sampled at SCAN values
// of c. Floating point only filters candidates (with error margins); hits are exact.
#include <bits/stdc++.h>
using namespace std; typedef long long ll; typedef unsigned long long ull; typedef __int128 LL; typedef vector<short> V;
struct R{ll a,b,c,d;}; struct G{R r;ll n;};
static LL isq(LL D){LL r=(LL)sqrtl((long double)D);while(r*r>D)r--;while((r+1)*(r+1)<=D)r++;return r;}
int main(int ac,char**av){int B0=atoi(av[1]),B1=atoi(av[2]),NT=atoi(av[3]),SC=ac>4?atoi(av[4]):200;
ifstream in("f.txt");int n;in>>n;vector<string> nm(n);vector<array<ll,32>> F(n);
for(int k=0;k<n;k++){in>>nm[k];for(auto&x:F[k])in>>x;}
vector<V> pr(24,V(n));for(auto&p:pr)for(auto&x:p)in>>x;
atomic<int> nb{B1},na{0};mutex mu;struct Hs{size_t operator()(const V&v)const{size_t h=v.size();for(short x:v)h=(h^x)*0x9E3779B97F4A7C15ull,h^=h>>29;return h;}};
unordered_map<V,G,Hs> tot;ll nj=0,nc=0,np=0,nfl=0;
auto better=[](const R&x,const R&y){return make_tuple(x.b,x.d,x.c,x.a)<make_tuple(y.b,y.d,y.c,y.a);};
atomic<ll> job{0};vector<ll> pre(B1+2,0);for(int b=B1;b>=B0;b--)pre[B1-b+1]=pre[B1-b]+min<ll>(b,60000000LL/b);ll NJ=pre[B1-B0+1];
auto work=[&]{unordered_map<V,G,Hs> raw;vector<array<ll,4>> K(n);vector<ull> k0(n),k1(n),k2(n),k3(n);vector<ull> hz(n);
 vector<array<ll,4>> L;vector<array<ll,5>> tmp;vector<double> f0,f1,f2,f3;vector<ll> i0,i1,i2,i3;vector<unsigned char> fl;vector<pair<ll,ll>> pt;V s;ll lj=0,lc=0,lp=0,lf=0;
 for(ll q;(q=job++)<NJ;){int z=upper_bound(pre.begin(),pre.begin()+(B1-B0+2),q)-pre.begin()-1;ll b=B1-z,a=q-pre[z]+1;lj++;
  // h = num-24 den = k0+k1 c+k2 d+k3 cd
  tmp.clear();ll mx=0;
  for(int k=0;k<n;k++){auto&f=F[k];ll v[4];for(int h=0;h<4;h++){int o=(h&1?4:0)+(h&2?8:0);v[h]=(f[o]-24*f[o+16])+(f[o+1]-24*f[o+17])*a+(f[o+2]-24*f[o+18])*b+(f[o+3]-24*f[o+19])*a*b;}
   k0[k]=v[0];k1[k]=v[1];k2[k]=v[2];k3[k]=v[3];
   // region c=b+s, d=b+s+t (s,t>=0): h = C + X s + Y t + v3 (s^2 + s t)
   LL C=v[0]+(LL)(v[1]+v[2])*b+(LL)v[3]*b*b,Y=v[2]+(LL)v[3]*b,X=v[1]+v[2]+(LL)2*v[3]*b;
   if((C>0&&X>=0&&Y>=0&&v[3]>=0)||(C<0&&X<=0&&Y<=0&&v[3]<=0))continue;
   ll g=0;for(ll x:v)g=__gcd(g,llabs(x));if(!g){fprintf(stderr,"identically 24\n");abort();}
   for(ll x:v)if(x){if(x<0)g=-g;break;}
   tmp.push_back({v[0]/g,v[1]/g,v[2]/g,v[3]/g,k});}
  sort(tmp.begin(),tmp.end());pt.clear();L.clear();
  auto scan=[&](const array<ll,4>&v){for(ll c=b;c<b+SC;c++){LL A=v[2]+(LL)v[3]*c,B=-(v[0]+(LL)v[1]*c);if(A!=0&&B%A==0&&B/A>=c&&B/A<(LL)1e18)pt.push_back({c,(ll)(B/A)});}};
  for(size_t i=0;i<tmp.size();){size_t j=i;while(j<tmp.size()&&equal(tmp[i].begin(),tmp[i].begin()+4,tmp[j].begin()))j++;
   array<ll,4> v{tmp[i][0],tmp[i][1],tmp[i][2],tmp[i][3]};L.push_back(v);for(ll x:v)mx=max(mx,llabs(x));if(j-i>1)scan(v);i=j;}
  int m=L.size();lc+=m;lp+=(ll)m*(m-1)/2;fl.assign(m,0);
  auto vertical=[&](ll c){for(ll d=c;d<c+40;d++)pt.push_back({c,d});};
  auto exact=[&](int x,int y){auto&f=L[x];auto&g=L[y];lf++;
   LL P=(LL)f[1]*g[3]-(LL)g[1]*f[3],S=(LL)f[0]*g[2]-(LL)g[0]*f[2],Q=(LL)f[1]*g[2]+(LL)f[0]*g[3]-(LL)g[1]*f[2]-(LL)g[0]*f[3];
   if(!P&&!Q&&!S){ // shared line d=d0
    ll A=f[3]?f[3]:f[2],B=f[3]?f[1]:f[0];if(A&&(-B)%A==0){ll d=-B/A;for(ll c=b;c<=d&&c<b+SC;c++)pt.push_back({c,d});}return;}
   auto at=[&](LL c){if(c<b||c>(LL)1e18)return;for(auto h:{&f,&g}){LL u0=(*h)[0]+(*h)[1]*c,u1=(*h)[2]+(*h)[3]*c;if(u1){if(u0%u1==0){LL d=-u0/u1;if(d>=c&&d<(LL)1e18)pt.push_back({(ll)c,(ll)d});}return;}if(u0)return;}vertical((ll)c);};
   if(!P){if(Q&&S%Q==0)at(-S/Q);return;}
   LL D=Q*Q-4*P*S;if(D<0)return;LL r=isq(D);if(r*r!=D)return;for(LL t:{-Q+r,-Q-r})if(t%(2*P)==0)at(t/(2*P));};
  bool small=mx<47000000; // then P,Q,S are exact doubles
  auto pass=[&](auto&g0,auto&g1,auto&g2,auto&g3){for(int x=1;x<m;x++){auto a0=g0[x],a1=g1[x],a2=g2[x],a3=g3[x];const auto*__restrict p0=g0.data();const auto*__restrict p1=g1.data();const auto*__restrict p2=g2.data();const auto*__restrict p3=g3.data();unsigned char*__restrict o=fl.data();double bb=b-0.5,rel=small?0:1e-13;int any=0;
   for(int y=0;y<x;y++){double P=(double)(a1*p3[y]-p1[y]*a3),S=(double)(a0*p2[y]-p0[y]*a2),Q=(double)(a1*p2[y]+a0*p3[y]-p1[y]*a2-p0[y]*a3);
    double q2=Q*Q,ps=4*P*S,D=(q2-ps)+(__builtin_fma(Q,Q,-q2)-__builtin_fma(4*P,S,-ps));
    double er=4e-16*(q2+fabs(ps));double D1=D>0?D:0,r=sqrt(D1),rr=rint(r);
    double tol=1e-3+4e-16*r+(small?0:er/(r+1e-300));
    double c1=(rr-Q)/(2*P),c2=(-rr-Q)/(2*P),cl=-S/Q; // P=0 -> cl
    double e1=fabs(c1-rint(c1)),e2=fabs(c2-rint(c2)),el=fabs(cl-rint(cl));
    double w=rel*(fabs(Q)+r)/fabs(P);
    int quad=(P!=0)&(D>=-er)&(fabs(r-rr)<=tol)&(((c1>bb)&(e1<=1e-15*fabs(c1)+w))|((c2>bb)&(e2<=1e-15*fabs(c2)+w)));
    int lin=(P==0)&(((Q!=0)&(cl>bb)&(el<=1e-15*fabs(cl)+rel*fabs(cl)))|((Q==0)&(S==0)));
    o[y]=(unsigned char)(quad|lin);any|=quad|lin;}
   if(any)for(int y=0;y<x;y++)if(o[y])exact(x,y);}};
  auto fill=[&](auto&g0,auto&g1,auto&g2,auto&g3){g0.resize(m);g1.resize(m);g2.resize(m);g3.resize(m);for(int x=0;x<m;x++){g0[x]=L[x][0];g1[x]=L[x][1];g2[x]=L[x][2];g3[x]=L[x][3];}};
  if(small){fill(f0,f1,f2,f3);pass(f0,f1,f2,f3);}else{fill(i0,i1,i2,i3);pass(i0,i1,i2,i3);}
  sort(pt.begin(),pt.end());pt.erase(unique(pt.begin(),pt.end()),pt.end());
  for(auto[c,d]:pt){ull uc=c,ud=d,cd=uc*ud;for(int k=0;k<n;k++)hz[k]=k0[k]+k1[k]*uc+k2[k]*ud+k3[k]*cd;
   s.clear();for(int k=0;k<n;k++)if(!hz[k]){LL h=(ll)k0[k]+(LL)(ll)k1[k]*c+((ll)k2[k]+(LL)(ll)k3[k]*c)*d;if(h)continue;
    auto&f=F[k];LL e[4];for(int t=0;t<4;t++){int o=16+(t&1?4:0)+(t&2?8:0);e[t]=f[o]+f[o+1]*a+f[o+2]*b+f[o+3]*a*b;}if(e[0]+e[1]*c+(e[2]+e[3]*c)*d!=0)s.push_back(k);}
   if(s.size()<2)continue;R r{a,b,c,d};auto[it,nw]=raw.try_emplace(s,G{r,0});it->second.n++;if(better(r,it->second.r))it->second.r=r;}
 }
 unordered_map<V,G,Hs> cls;for(auto&[t,g]:raw){V bst;for(auto&p:pr){V u;for(int x:t)u.push_back(p[x]);sort(u.begin(),u.end());if(bst.empty()||u<bst)bst=u;}auto[it,nw]=cls.try_emplace(bst,g);if(!nw){it->second.n+=g.n;if(better(g.r,it->second.r))it->second.r=g.r;}}
 lock_guard<mutex> l(mu);nj+=lj;nc+=lc;np+=lp;nfl+=lf;for(auto&[t,g]:cls){auto[it,nw]=tot.try_emplace(t,g);if(!nw){it->second.n+=g.n;if(better(g.r,it->second.r))it->second.r=g.r;}}};
vector<thread> th;for(int t=0;t<NT;t++)th.emplace_back(work);for(auto&t:th)t.join();
printf("b in [%d,%d]: classes with >=2 solutions %zu | (a,b) pairs %lld, avg curves kept %.0f of %d, crossings tested %.3g, passed filter %.3g\n",B0,B1,tot.size(),nj,(double)nc/nj,n,(double)np,(double)nfl);
ofstream o("e4_"+to_string(B0)+"_"+to_string(B1)+".txt");for(auto&[t,g]:tot){o<<g.r.a<<' '<<g.r.b<<' '<<g.r.c<<' '<<g.r.d<<" |"<<g.n<<"|";for(int x:t)o<<' '<<nm[x];o<<'\n';}}
