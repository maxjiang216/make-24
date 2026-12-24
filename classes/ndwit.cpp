// (division-free, labelled variant of en5; optional args AMIN AMAX restrict a)
// Fast search for classes with >=2 solutions. usage: ./en5 BLO BHI THREADS [SCAN]
// For all a<=b, BLO<=b<=BHI, finds every b<=c<=d where two distinct curves f=24, g=24 cross.
// Curves with several formulas on them (or a shared line d=const) are sampled at SCAN values
// of c. Floating point only filters candidates (with error margins); hits are exact.
#include <bits/stdc++.h>
#include <immintrin.h>
using namespace std; typedef long long ll; typedef unsigned long long ull; typedef __int128 LL; typedef vector<short> V;
struct R{ll a,b,c,d;}; struct G{R r;ll n;};
static LL isq(LL D){LL r=(LL)sqrtl((long double)D);while(r*r>D)r--;while((r+1)*(r+1)<=D)r++;return r;}
int main(int ac,char**av){int B0=atoi(av[1]),B1=atoi(av[2]),NT=atoi(av[3]),SC=ac>4?atoi(av[4]):200;
ifstream in("f.txt");int n;in>>n;vector<string> nm(n);vector<array<ll,32>> F(n);
vector<char> po(n);for(int k=0;k<n;k++){in>>nm[k];for(auto&x:F[k])in>>x;po[k]=llabs(F[k][16])==1;for(int m=17;m<32;m++)if(F[k][m])po[k]=0;}
vector<V> pr(24,V(n));for(auto&p:pr)for(auto&x:p)in>>x;
atomic<int> nb{B1},na{0};mutex mu;struct Hs{size_t operator()(const V&v)const{size_t h=v.size();for(short x:v)h=(h^x)*0x9E3779B97F4A7C15ull,h^=h>>29;return h;}};
unordered_map<V,G,Hs> tot;ll nj=0,nc=0,np=0,nfl=0;
auto better=[](const R&x,const R&y){return make_tuple(x.b,x.d,x.c,x.a)<make_tuple(y.b,y.d,y.c,y.a);};
atomic<ll> job{0};vector<ll> pre(B1+2,0);for(int b=B1;b>=B0;b--)pre[B1-b+1]=pre[B1-b]+(ac>6?min(b,atoi(av[6]))-atoi(av[5])+1:b);ll NJ=pre[B1-B0+1];
auto work=[&]{unordered_map<V,G,Hs> raw;vector<array<ll,4>> K(n);vector<ull> k0(n),k1(n),k2(n),k3(n);vector<ull> hz(n);
 vector<array<ll,4>> L;vector<array<ll,5>> tmp;vector<pair<int,int>> mem;vector<uint32_t> w0,w1,w2,w3;vector<double> f0,f1,f2,f3;vector<ll> i0,i1,i2,i3;vector<unsigned char> fl;vector<pair<ll,ll>> pt;V s;ll lj=0,lc=0,lp=0,lf=0;
 for(ll q;(q=job++)<NJ;){int z=upper_bound(pre.begin(),pre.begin()+(B1-B0+2),q)-pre.begin()-1;ll b=B1-z,a=q-pre[z]+(ac>6?atoi(av[5]):1);if(ac>5&&a<atoi(av[5]))continue;lj++;
  // h = num-24 den = k0+k1 c+k2 d+k3 cd
  tmp.clear();ll mx=0;
  for(int k=0;k<n;k++){if(!po[k])continue;auto&f=F[k];ll v[4];for(int h=0;h<4;h++){int o=(h&1?4:0)+(h&2?8:0);v[h]=(f[o]-24*f[o+16])+(f[o+1]-24*f[o+17])*a+(f[o+2]-24*f[o+18])*b+(f[o+3]-24*f[o+19])*a*b;}
   k0[k]=v[0];k1[k]=v[1];k2[k]=v[2];k3[k]=v[3];
   // region c=b+s, d=b+s+t (s,t>=0): h = C + X s + Y t + v3 (s^2 + s t)
   LL C=v[0]+(LL)(v[1]+v[2])*b+(LL)v[3]*b*b,Y=v[2]+(LL)v[3]*b,X=v[1]+v[2]+(LL)2*v[3]*b;
   if((C>0&&X>=0&&Y>=0&&v[3]>=0)||(C<0&&X<=0&&Y<=0&&v[3]<=0))continue;
   ll g=0;for(ll x:v)g=__gcd(g,llabs(x));if(!g){fprintf(stderr,"identically 24\n");abort();}
   for(ll x:v)if(x){if(x<0)g=-g;break;}
   tmp.push_back({v[0]/g,v[1]/g,v[2]/g,v[3]/g,k});}
  // equal curves adjacent; curves with equal k1:k3 (P=0 pairs) contiguous, so that branch is predictable
  sort(tmp.begin(),tmp.end(),[](const array<ll,5>&x,const array<ll,5>&y){double p=x[3]?(double)x[1]/x[3]:1e300,q=y[3]?(double)y[1]/y[3]:1e300;return p!=q?p<q:x<y;});pt.clear();L.clear();mem.clear();
  auto scan=[&](const array<ll,4>&v){for(ll c=b;c<b+SC;c++){LL A=v[2]+(LL)v[3]*c,B=-(v[0]+(LL)v[1]*c);if(A!=0&&B%A==0&&B/A>=c&&B/A<(LL)1e18)pt.push_back({c,(ll)(B/A)});}};
  for(size_t i=0;i<tmp.size();){size_t j=i;while(j<tmp.size()&&equal(tmp[i].begin(),tmp[i].begin()+4,tmp[j].begin()))j++;
   array<ll,4> v{tmp[i][0],tmp[i][1],tmp[i][2],tmp[i][3]};L.push_back(v);mem.push_back({(int)i,(int)j});for(ll x:v)mx=max(mx,llabs(x));if(j-i>1)scan(v);i=j;}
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
  if(small){fill(f0,f1,f2,f3);
   auto exact64=[&](int x,int y){auto&f=L[x];auto&g=L[y];lf++;ll P=f[1]*g[3]-g[1]*f[3],S=f[0]*g[2]-g[0]*f[2],Q=f[1]*g[2]+f[0]*g[3]-g[1]*f[2]-g[0]*f[3];
    if(!P&&!Q&&!S){exact(x,y);return;}
    auto at=[&](ll c){if(c<b)return;if(c>50000000000LL){exact(x,y);return;}for(auto h:{&f,&g}){ll u0=(*h)[0]+(*h)[1]*c,u1=(*h)[2]+(*h)[3]*c;if(u1){ll d=-u0/u1;if(d>=c&&d*u1==-u0)pt.push_back({c,d});return;}if(u0)return;}vertical(c);};
    if(!P){if(Q&&S%Q==0)at(-S/Q);return;}
    double D=__builtin_fma((double)Q,(double)Q,-4.0*P*S);if(D<-1e16)return;
    double q2=(double)Q*Q,ps=4.0*P*S;D=(q2-ps)+(__builtin_fma((double)Q,(double)Q,-q2)-__builtin_fma(4.0*P,(double)S,-ps));if(D<-0.5)return;
    ll r=llrint(sqrt(max(D,0.0)));if((ull)r*(ull)r!=(ull)Q*(ull)Q-4*(ull)P*(ull)S)return; // exact mod 2^64, magnitude already matched
    for(ll t:{-Q+r,-Q-r})if(t%(2*P)==0)at(t/(2*P));};
   const __m256d sg=_mm256_set1_pd(-0.0),four=_mm256_set1_pd(4),zero=_mm256_setzero_pd(),mh=_mm256_set1_pd(-0.5),t0=_mm256_set1_pd(1e-3),t1=_mm256_set1_pd(4e-16),t2=_mm256_set1_pd(1e-15),bb=_mm256_set1_pd(b-0.5);
   const int RN=_MM_FROUND_TO_NEAREST_INT|_MM_FROUND_NO_EXC;
   for(auto*v:{&f0,&f1,&f2,&f3})v->resize(m+4,0.0);
   for(int x=1;x<m;x++){__m256d a0=_mm256_set1_pd(f0[x]),a1=_mm256_set1_pd(f1[x]),a2=_mm256_set1_pd(f2[x]),a3=_mm256_set1_pd(f3[x]);
    for(int y=0;y<x;y+=4){__m256d p0=_mm256_loadu_pd(&f0[y]),p1=_mm256_loadu_pd(&f1[y]),p2=_mm256_loadu_pd(&f2[y]),p3=_mm256_loadu_pd(&f3[y]);
     __m256d P=_mm256_fmsub_pd(a1,p3,_mm256_mul_pd(p1,a3)),Sv=_mm256_fmsub_pd(a0,p2,_mm256_mul_pd(p0,a2));
     __m256d Q=_mm256_sub_pd(_mm256_fmadd_pd(a1,p2,_mm256_mul_pd(a0,p3)),_mm256_fmadd_pd(p1,a2,_mm256_mul_pd(p0,a3)));
     __m256d P4=_mm256_mul_pd(four,P),q2=_mm256_mul_pd(Q,Q),ps=_mm256_mul_pd(P4,Sv);
     __m256d D=_mm256_add_pd(_mm256_sub_pd(q2,ps),_mm256_sub_pd(_mm256_fmsub_pd(Q,Q,q2),_mm256_fmsub_pd(P4,Sv,ps)));
     __m256d r=_mm256_sqrt_pd(_mm256_max_pd(D,zero)),er=_mm256_andnot_pd(sg,_mm256_sub_pd(r,_mm256_round_pd(r,RN)));
     __m256d pz=_mm256_cmp_pd(P,zero,_CMP_EQ_OQ);
     int mk=_mm256_movemask_pd(_mm256_andnot_pd(pz,_mm256_and_pd(_mm256_cmp_pd(D,mh,_CMP_GE_OQ),_mm256_cmp_pd(er,_mm256_fmadd_pd(t1,r,t0),_CMP_LE_OQ))));
     int lz=_mm256_movemask_pd(pz);
     if(lz){__m256d cl=_mm256_div_pd(_mm256_xor_pd(Sv,sg),Q),ac=_mm256_andnot_pd(sg,cl),e=_mm256_andnot_pd(sg,_mm256_sub_pd(cl,_mm256_round_pd(cl,RN)));
      __m256d ok=_mm256_and_pd(_mm256_cmp_pd(cl,bb,_CMP_GT_OQ),_mm256_cmp_pd(e,_mm256_mul_pd(t2,ac),_CMP_LE_OQ)),al=_mm256_and_pd(_mm256_cmp_pd(Q,zero,_CMP_EQ_OQ),_mm256_cmp_pd(Sv,zero,_CMP_EQ_OQ));
      mk|=lz&_mm256_movemask_pd(_mm256_or_pd(ok,al));}
     if(y+4>x)mk&=(1<<(x-y))-1;
     while(mk){int i=__builtin_ctz(mk);mk&=mk-1;exact64(x,y+i);}}}}else{fill(i0,i1,i2,i3);pass(i0,i1,i2,i3);}
  sort(pt.begin(),pt.end());pt.erase(unique(pt.begin(),pt.end()),pt.end());
  // 32-bit wraparound test on the surviving curves only, then exact confirmation
  int mp=(m+7)&~7;w0.assign(mp,1);w1.assign(mp,0);w2.assign(mp,0);w3.assign(mp,0);for(int x=0;x<m;x++){w0[x]=L[x][0];w1[x]=L[x][1];w2[x]=L[x][2];w3[x]=L[x][3];}
  for(auto[c,d]:pt){__m256i C=_mm256_set1_epi32((int)c),D=_mm256_set1_epi32((int)d);s.clear();
   for(int x=0;x<mp;x+=8){auto ld=[&](vector<uint32_t>&w){return _mm256_loadu_si256((const __m256i*)&w[x]);};
    __m256i u=_mm256_add_epi32(ld(w0),_mm256_mullo_epi32(ld(w1),C)),v=_mm256_add_epi32(ld(w2),_mm256_mullo_epi32(ld(w3),C));
    int mk=_mm256_movemask_ps(_mm256_castsi256_ps(_mm256_cmpeq_epi32(_mm256_add_epi32(u,_mm256_mullo_epi32(v,D)),_mm256_setzero_si256())));
    while(mk){int i=x+__builtin_ctz(mk);mk&=mk-1;if(i>=m)continue;auto&g=L[i];if(g[0]+(LL)g[1]*c+(g[2]+(LL)g[3]*c)*d!=0)continue;
     for(int j=mem[i].first;j<mem[i].second;j++){int k=tmp[j][4];auto&f=F[k];LL e[4];for(int t=0;t<4;t++){int o=16+(t&1?4:0)+(t&2?8:0);e[t]=f[o]+f[o+1]*a+f[o+2]*b+f[o+3]*a*b;}if(e[0]+e[1]*c+(e[2]+e[3]*c)*d!=0)s.push_back(k);}}}
   sort(s.begin(),s.end());
   if(s.size()<2)continue;R r{a,b,c,d};auto[it,nw]=raw.try_emplace(s,G{r,0});it->second.n++;if(better(r,it->second.r))it->second.r=r;}
 }
 unordered_map<V,G,Hs> cls;for(auto&[t,g]:raw){V bst=t; /* keep labels: a<=b<=c<=d */auto[it,nw]=cls.try_emplace(bst,g);if(!nw){it->second.n+=g.n;if(better(g.r,it->second.r))it->second.r=g.r;}}
 lock_guard<mutex> l(mu);nj+=lj;nc+=lc;np+=lp;nfl+=lf;for(auto&[t,g]:cls){auto[it,nw]=tot.try_emplace(t,g);if(!nw){it->second.n+=g.n;if(better(g.r,it->second.r))it->second.r=g.r;}}};
vector<thread> th;for(int t=0;t<NT;t++)th.emplace_back(work);for(auto&t:th)t.join();
printf("b in [%d,%d]: classes with >=2 solutions %zu | (a,b) pairs %lld, avg curves kept %.0f of %d, crossings tested %.3g, passed filter %.3g\n",B0,B1,tot.size(),nj,(double)nc/nj,n,(double)np,(double)nfl);
ofstream o(string(ac>6?"ndwitB_":ac>5?"ndwitA_":"ndwit_")+to_string(B0)+"_"+to_string(B1)+".txt");for(auto&[t,g]:tot){o<<g.r.a<<' '<<g.r.b<<' '<<g.r.c<<' '<<g.r.d<<" |"<<g.n<<"|";for(int x:t)o<<' '<<x;o<<'\n';}}
