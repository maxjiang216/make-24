// Decide sets directly (region a>=1, b,c,d>=B). usage: ./decide B THREADS NODES SECONDS PERCASE < sets
// prints "status time | set": 1 impossible, 2 solvable, 0 undecided, 3 not reached
#define NOBIG
#include "big.cpp"
int main(int ac,char**av){if(getenv("DEEP"))DEEP=atoi(getenv("DEEP"));auto T0=chrono::steady_clock::now();auto el=[&]{return chrono::duration<double>(chrono::steady_clock::now()-T0).count();};long B=atol(av[1]);int NT=atoi(av[2]);long lim=atol(av[3]);double TL=atof(av[4]),per=atof(av[5]);
 ifstream in("f.txt");in>>n;nm.resize(n);H.resize(n);NUM.resize(n);for(int k=0;k<n;k++){in>>nm[k];long v[32];for(auto&q:v)in>>q;for(int m=0;m<16;m++)H[k][m]=v[m]-24*v[m+16];setnum(k,v);}
 vector<vector<int>> L;string l;while(getline(cin,l)){stringstream q(l);vector<int> s;int k;while(q>>k)s.push_back(k);L.push_back(s);}
 atomic<size_t> nx{0};mutex mu;auto w=[&]{for(size_t i;(i=nx++)<L.size();){int r=3;double t=el();if(t<TL){Prover p;p.per=per;r=region(p,L[i],B,lim);}lock_guard<mutex> g(mu);printf("%d %.1f |",r,el()-t);for(int k:L[i])printf(" %d",k);puts("");fflush(stdout);}};
 vector<thread> th;for(int t=0;t<NT;t++)th.emplace_back(w);for(auto&t:th)t.join();}
