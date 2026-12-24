// Which sets of division-free formulas can all equal 24 when three numbers are >=B?
// usage: ./big B THREADS NODELIMIT SECONDS witness-file. Sets inside a witnessed solution set are
// solvable; the prover only sees the rest (undecided if time or nodes run out).
// By symmetry the unrestricted number is a.
// Level k: k-sets all of whose (k-1)-subsets survived. Survivors = solvable or undecided.
#define main prove_main
#include "prove.cpp"
#undef main
// 1/2/0 for a set in the region a>=1, b,c,d>=B (with p.negk: and that formula != 24, on side p.negs)
static int DEEP=3; // depth of the deep pass (env DEEP)
static int region(Prover&p,const vector<int>&s,long B,long lim){
 array<Af,6> x;x[0][0]=1;x[0][1]=1;for(int j=1;j<4;j++){x[j][0]=B;x[j][j+1]=1;} if(p.negk>=0)x[5][6]=1;
 return p.cases(s,x,[&](const vector<ML>&sys)->int{p.S=&sys;p.left=lim;{int r=p.go(x,-2);if(r)return r;}
   int res=1;for(int deep=0;deep<2;deep++){for(int dep:deep?vector<int>{DEEP}:vector<int>{-2,-1}){res=1;p.left=lim;array<int,3> q{1,2,3};set<vector<int>> done;
   do for(int g=0;g<4&&res!=2;g++){vector<int> rk(4);int bl=0;for(int j=0;j<3;j++){if(j&&(g>>(j-1)&1))bl++;rk[q[j]]=bl;}if(!done.insert(rk).second)continue;
    array<Af,6> y;y[5]=x[5];y[0]=x[0];y[q[0]][0]=B;y[q[0]][2]=1;for(int j=1;j<3;j++){y[q[j]]=y[q[j-1]];if(g>>(j-1)&1){y[q[j]][0]+=1;y[q[j]][j+2]+=1;}}
    int r=p.go(y,dep);if(r==2)res=2;else if(!r)res=0;}
   while(res!=2&&next_permutation(q.begin(),q.end()));
   if(res)return res;}
    
    // Not settled with a unordered. Region 1: a>=B, all four ordered from B. Region 2: a<others, with
    // others>=B kept through a slack parameter v: (smallest other) - B - v = 0.
    bool all=true;for(int reg=0;reg<2&&all;reg++){array<int,4> o{0,1,2,3};set<vector<int>> dn;p.left=8*lim;
     do for(int g=0;g<8;g++){if(reg&&(o[0]!=0||!(g&1)))continue;vector<int> rk(4);int bl=0;for(int j=0;j<4;j++){if(j&&(g>>(j-1)&1))bl++;rk[o[j]]=bl;}if(!dn.insert(rk).second)continue;
      array<Af,6> y;y[5]=x[5];y[o[0]][0]=reg?1:B;y[o[0]][1]=1;for(int j=1;j<4;j++){y[o[j]]=y[o[j-1]];if(g>>(j-1)&1){y[o[j]][0]+=1;y[o[j]][j+1]+=1;}}
      if(reg){y[4]=y[o[1]];y[4][0]-=B;y[4][5]-=1;}int r=0;for(int dep:deep?vector<int>{-2,-1,DEEP-1}:vector<int>{-2,-1})if((r=p.go(y,dep)))break;if(r==2)return 2;if(r!=1){all=false;break;}}
     while(all&&next_permutation(o.begin(),o.end()));}
    if(all)return 1;}
    return 0;});}
#ifndef NOBIG
int main(int ac,char**av){if(getenv("DEEP"))DEEP=atoi(getenv("DEEP"));long B=atol(av[1]);int NT=atoi(av[2]);long lim=atol(av[3]);
 ifstream in("f.txt");in>>n;nm.resize(n);H.resize(n);NUM.resize(n);vector<int> P;for(int k=0;k<n;k++){in>>nm[k];long v[32];for(auto&q:v)in>>q;for(int m=0;m<16;m++)H[k][m]=v[m]-24*v[m+16];setnum(k,v);bool p=abs(v[16])==1;for(int m=17;m<32;m++)if(v[m])p=false;if(p)P.push_back(k);}
 vector<vector<int>> sy;for(int t=0;t<24;t++){vector<int> p(n);for(auto&x:p)in>>x;sy.push_back(p);}
 // keep the 6 relabelings that fix a: detect from how they move the formula coefficients
 {vector<vector<int>> keep;array<int,4> q{0,1,2,3};do{if(q[0])continue;for(auto&p:sy){bool ok=true;for(int k=0;k<n&&ok;k++)for(int m=0;m<16&&ok;m++){int w=0;for(int i=0;i<4;i++)if(m>>i&1)w|=1<<q[i];if(H[k][m]!=H[p[k]][w]){bool neg=true;for(int z=0;z<16;z++){int u=0;for(int i=0;i<4;i++)if(z>>i&1)u|=1<<q[i];if(H[k][z]!=-H[p[k]][u])neg=false;}if(!neg)ok=false;else break;}}if(ok){keep.push_back(p);break;}}}while(next_permutation(q.begin(),q.end()));sy=keep;fprintf(stderr,"relabelings fixing a: %zu\n",sy.size());if(sy.size()!=6)abort();}
 auto canon=[&](const vector<int>&s){vector<int> b;for(auto&p:sy){vector<int> t;for(int x:s)t.push_back(p[x]);sort(t.begin(),t.end());if(b.empty()||t<b)b=t;}return b;};
 // optional prior result file: sets of a size it covers but does not list were proven impossible
 map<vector<int>,int> prior;size_t PL=0;if(ac>7){ifstream f(av[7]);string l;while(getline(f,l)){stringstream q(l.substr(0,l.find('@')));int r,k;q>>r;vector<int> v;while(q>>k)v.push_back(k);prior[v]=r;PL=max(PL,v.size());}}
 auto T0=chrono::steady_clock::now(); double TL=atof(av[4]);typedef bitset<1170> BS;vector<BS> wb;{set<vector<int>> ws;ifstream f(av[5]);string l;while(getline(f,l)){stringstream q(l.substr(l.rfind('|')+1));vector<int> v;int k;while(q>>k)v.push_back(k);ws.insert(canon(v));}
  for(auto&v:ws)for(auto&p:sy){BS z;for(int k:v)z[p[k]]=1;wb.push_back(z);}sort(wb.begin(),wb.end(),[](const BS&x,const BS&y){return x.count()>y.count();});vector<BS> mxl;for(auto&z:wb){bool in=false;for(auto&y:mxl)if((z&y)==z){in=true;break;}if(!in)mxl.push_back(z);}wb=mxl;printf("witnessed sets %zu, maximal labelled %zu\n",ws.size(),wb.size());}
 set<vector<int>> alive;ofstream o("big_"+to_string(B)+".txt");
 for(int k:P)alive.insert({k}); // labelled
 for(int lv=1;;lv++){
  set<vector<int>> cand;
  if(lv==1){for(int k:P)cand.insert(canon({k}));}
  else for(auto&s:alive)for(int k:P)if(k>s.back()){auto t=s;t.push_back(k);bool ok=true;for(size_t i=0;i+1<t.size()&&ok;i++){auto u=t;u.erase(u.begin()+i);ok=alive.count(u);}if(ok)cand.insert(canon(t));}
  vector<vector<int>> J(cand.begin(),cand.end());vector<int> R(J.size());vector<string> W(J.size());atomic<size_t> nx{0};
  auto w=[&]{Prover p;for(size_t i;(i=nx++)<J.size();){{BS z;for(int k:J[i])z[k]=1;bool in=false;for(auto&y:wb)if((z&y)==z){in=true;break;}if(in){R[i]=2;W[i]=" w";continue;}}
   if(lv<=(int)PL){auto it=prior.find(J[i]);if(it==prior.end()){R[i]=1;continue;}if(it->second==2){R[i]=2;W[i]=" w";continue;}}
   if(chrono::duration<double>(chrono::steady_clock::now()-T0).count()>TL){R[i]=0;continue;}R[i]=region(p,J[i],B,lim);if(R[i]==2)for(auto&z:p.wit)W[i]+=" "+z.get_str();}};
  vector<thread> th;for(int t=0;t<NT;t++)th.emplace_back(w);for(auto&t:th)t.join();
  long c[3]={};alive.clear();for(size_t i=0;i<J.size();i++){c[R[i]]++;if(R[i]!=1){o<<R[i];for(int k:J[i])o<<' '<<k;o<<" @"<<W[i]<<'\n';for(auto&p:sy){vector<int> t;for(int x:J[i])t.push_back(p[x]);sort(t.begin(),t.end());alive.insert(t);}}}
  o.flush();if(lv<=2){map<string,array<int,3>> h;for(size_t i=0;i<J.size();i++)for(int k:J[i])h[nm[*min_element(sy.begin(),sy.end(),[&](auto&x,auto&y){return x[k]<y[k];})==sy[0]?k:canon({k})[0]]][R[i]]++;ofstream t("big_stats.txt",lv==1?ios::trunc:ios::app);for(auto&[k,v]:h)t<<lv<<' '<<k<<" und "<<v[0]<<" imp "<<v[1]<<" sol "<<v[2]<<'\n';}printf("size %d: tested %zu, impossible %ld, solvable %ld, undecided %ld\n",lv,J.size(),c[1],c[2],c[0]);fflush(stdout);
  printf("   %.0fs, survivors with labels %zu\n",chrono::duration<double>(chrono::steady_clock::now()-T0).count(),alive.size());fflush(stdout);if(alive.empty()||(ac>6&&lv>=atoi(av[6])))break;}
}
#endif
