// Prove "S forces h" for a>=1, b,c,d>=B: S with h>=25 and S with h<=23 are both impossible.
// usage: ./imply B THREADS NODELIMIT SECONDS PERCASE < lines "s1 s2 .. | h1 h2 .." ; tries the h's in turn.
// output: "1 h" proved, "2 h a b c d" counterexample, "0" undecided, "3" not reached in time; then the input line
#define NOBIG
#include "big.cpp"
int main(int ac,char**av){if(getenv("DEEP"))DEEP=atoi(getenv("DEEP"));auto T0=chrono::steady_clock::now();long B=atol(av[1]);int NT=atoi(av[2]);long lim=atol(av[3]);double TL=atof(av[4]),per=atof(av[5]);
 ifstream in("f.txt");in>>n;nm.resize(n);H.resize(n);NUM.resize(n);for(int k=0;k<n;k++){in>>nm[k];long v[32];for(auto&q:v)in>>q;for(int m=0;m<16;m++)H[k][m]=v[m]-24*v[m+16];setnum(k,v);}
 vector<string> L;string l;while(getline(cin,l))L.push_back(l);vector<string> out(L.size(),"0");atomic<size_t> nx{0};atomic<long> c[3]={};atomic<long> late{0};
 auto w=[&]{for(size_t i;(i=nx++)<L.size();){stringstream q(L[i]);vector<int> s,h;string t;bool r=false;while(q>>t){if(t=="|")r=true;else(r?h:s).push_back(stoi(t));}
  int res=0;for(int k:h){if(chrono::duration<double>(chrono::steady_clock::now()-T0).count()>TL){if(!res)out[i]="3";break;}int g=1;for(int sg:{1,-1}){Prover p;p.per=per;p.negk=k;p.negs=sg;int z=region(p,s,B,lim);if(z==2){out[i]="2 "+to_string(k);for(auto&a:p.wit)out[i]+=" "+a.get_str();res=2;g=0;break;}if(!z){g=0;break;}}
   if(g){res=1;out[i]="1 "+to_string(k);break;}if(res==2)break;}c[res]++;if(out[i][0]=='3')late++;static mutex mu;lock_guard<mutex> g(mu);printf("%s || %s\n",out[i].c_str(),L[i].c_str());fflush(stdout);}};
 vector<thread> th;for(int t=0;t<NT;t++)th.emplace_back(w);for(auto&t:th)t.join();
 fprintf(stderr,"rules %zu: proved %ld, counterexample %ld, undecided %ld (of which not reached %ld), %.0fs\n",L.size(),c[1].load(),c[2].load(),c[0].load(),late.load(),chrono::duration<double>(chrono::steady_clock::now()-T0).count());}
