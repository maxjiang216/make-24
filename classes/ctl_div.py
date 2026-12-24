# Controls for the any-division mode of gaps.py. usage: python ctl_div.py make OUT1 OUT601 N | check IN RESULT
# make : pairs hit by a known example (exact evaluation). OUT1: any example. OUT601: example with three numbers >=601;
#        lines "f g slot x1 x2 x3 x4" (slot = position of the smallest number).
# check: no pair may be "proved" (OUT601 lines: only the slot of the known solution counts).
import sys,random
if sys.argv[1]=='check':
    W={tuple(l.split()[:2]):l.split() for l in open(sys.argv[2])}; c={}; bad=0
    for l in open(sys.argv[3]):
        p=[x.strip() for x in l.split('|')]; k=tuple(p[1].split()); w=W[k]; slot=p[2].split()[-1]; small=min(map(int,w[3:]))
        if sys.argv[4]=='601' and slot!=w[2]: continue
        c[p[0]]=c.get(p[0],0)+1
        if p[0]=='proved': bad+=1; print('FALSE PROOF',w,l[:300])
    print(sys.argv[3],c,'FALSE PROOFS',bad); sys.exit()
L=open('f.txt').read().split('\n'); n=int(L[0]); CO=[list(map(int,l.split()[1:])) for l in L[1:n+1]]; nm=[l.split()[0] for l in L[1:n+1]]
T=[([(m,c) for m,c in enumerate(v[:16]) if c],[(m,c) for m,c in enumerate(v[16:]) if c]) for v in CO]
random.seed(7)
def hits(x):
    mo=[1]*16
    for m in range(16):
        for i in range(4):
            if m>>i&1: mo[m]*=x[i]
    r=[]
    for k,(a,b) in enumerate(T):
        D=sum(c*mo[m] for m,c in b)
        if D and sum(c*mo[m] for m,c in a)==24*D: r.append(k)
    return r
ex=[tuple(map(int,l.split('|')[0].split())) for f in ('classes3_600.txt','e4_601_1200.txt') for l in open(f)]
ex+=[tuple(map(int,l.split()[1:5])) for l in open('big_witnesses.txt') if l.startswith('WITNESS')]
N=int(sys.argv[4])
for out,pool in ((sys.argv[2],ex),(sys.argv[3],[x for x in ex if sorted(x)[1]>=601])):
    print(out,'examples',len(pool)); done={}; random.shuffle(pool)
    for x in pool*20:
        if len(done)>=N: break
        x=list(x); random.shuffle(x); h=hits(x)
        if len(h)<2: continue
        p=tuple(sorted(random.sample(h,2)))
        if '/' in nm[p[0]]+nm[p[1]]: done.setdefault(p,x)
    with open(out,'w') as o:
        for (f,g),x in done.items(): o.write('%d %d %s %s\n'%(f,g,'abcd'[x.index(min(x))],' '.join(map(str,x))))
    print(out,'pairs',len(done))
