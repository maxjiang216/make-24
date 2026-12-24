// Finite-field test. For a prime p, take every point of F_p^4, record which division-free
// formulas equal 24, and for each input set S report #points and what holds at all of them.
// Evidence only (integer size/gap arguments are invisible mod p).
// usage: ./modp p < sets (indices per line)  ->  "count | forced extras"
#include <bits/stdc++.h>
using namespace std; typedef unsigned long long u64; typedef array<u64,5> B;
int main(int ac,char**av){int p=atoi(av[1]);ifstream in("f.txt");int n;in>>n;string s;vector<int> id;vector<array<int,16>> F;vector<int> pos(n,-1);
 for(int k=0;k<n;k++){in>>s;long v[32];for(auto&x:v)in>>x;bool q=labs(v[16])==1;for(int m=17;m<32;m++)if(v[m])q=false;if(!q)continue;array<int,16> f;for(int m=0;m<16;m++)f[m]=((v[m]*v[16])%p+p)%p;f[0]=((f[0]-24)%p+p)%p;pos[k]=id.size();id.push_back(k);F.push_back(f);}
 vector<vector<int>> S;string l;while(getline(cin,l)){stringstream q(l);vector<int> v;int k;while(q>>k)v.push_back(k);if(v.size())S.push_back(v);}
 int NT=14;vector<vector<long>> cnt(NT,vector<long>(S.size()));vector<vector<B>> an(NT,vector<B>(S.size(),B{~0ull,~0ull,~0ull,~0ull,~0ull}));vector<B> SM(S.size());for(size_t i=0;i<S.size();i++){SM[i]=B{};for(int k:S[i])SM[i][pos[k]>>6]|=1ull<<(pos[k]&63);}
 atomic<int> na{0};vector<thread> th;for(int t=0;t<NT;t++)th.emplace_back([&,t]{for(int a;(a=na++)<p;)for(int b=0;b<p;b++)for(int c=0;c<p;c++){int mo[8];for(int m=0;m<8;m++)mo[m]=(m&1?a:1)*(m&2?b:1)%p*(m&4?c:1)%p;static thread_local vector<int> A,D;A.resize(F.size());D.resize(F.size());
   for(size_t k=0;k<F.size();k++){int x=0,y=0;for(int m=0;m<8;m++){x+=F[k][m]*mo[m];y+=F[k][m+8]*mo[m];}A[k]=x%p;D[k]=y%p;}
   for(int d=0;d<p;d++){B z{};int pc=0;for(size_t k=0;k<F.size();k++)if((A[k]+D[k]*d)%p==0){z[k>>6]|=1ull<<(k&63);pc++;}if(pc<2)continue;
    for(size_t i=0;i<S.size();i++){auto&q=SM[i];if((q[0]&~z[0])|(q[1]&~z[1])|(q[2]&~z[2])|(q[3]&~z[3])|(q[4]&~z[4]))continue;cnt[t][i]++;for(int w=0;w<5;w++)an[t][i][w]&=z[w];}}}});
 for(auto&t:th)t.join();for(size_t i=0;i<S.size();i++){long c=0;B z{~0ull,~0ull,~0ull,~0ull,~0ull};for(int t=0;t<NT;t++){c+=cnt[t][i];for(int w=0;w<5;w++)z[w]&=an[t][i][w];}printf("%ld |",c);if(c)for(size_t k=0;k<F.size();k++)if((z[k>>6]>>(k&63)&1)&&!(SM[i][k>>6]>>(k&63)&1))printf(" %d",id[k]);puts("");}}
