import collections,sys
S={};
for f in sys.argv[1:]:
    for l in open(f):
        r,_,s=l.split('|'); k=tuple(s.split()); r=sorted(map(int,r.split()))
        if len(k)>1 and (k not in S or (r[1],r[3])<(S[k][1],S[k][3])): S[k]=r
b=collections.Counter(r[1] for r in S.values()); print('multi-solution classes',len(S),'+88 single =',len(S)+88)
for lo in range(500,1200,50): print(f'{lo+1}-{lo+50}: +{sum(v for k,v in b.items() if lo<k<=lo+50)}',end='  ')
print('\nbiggest bursts >600:',sorted(((v,k) for k,v in b.items() if k>600),reverse=True)[:8]); print('largest needed',max(S.values(),key=lambda r:r[3]))
