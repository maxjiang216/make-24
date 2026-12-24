# Large-region status of solvable pairs. For each canonical pair: largest second-smallest number x2 over all known
# witnesses (mcdiv signatures + class-file examples). Case 1 (large witness): x2 >= T. Case 2 (proved none):
# c_bounded.txt (no solution with three numbers >= 111). Case 3: neither. Then triangles among cases 1+3.
# usage: python pairreg.py SIGFILE... 
import sys, glob, numpy as np
L=open('f.txt').read().split('\n'); n=int(L[0]); names=[l.split()[0] for l in L[1:n+1]]; idx={x:i for i,x in enumerate(names)}
pr=np.array([list(map(int,l.split())) for l in L[n+1:n+25]])
I,J=np.triu_indices(n,1); best=None
for p in pr:
    x,y=p[I],p[J]; k=np.minimum(x,y)*n+np.maximum(x,y); best=k if best is None else np.minimum(best,k)
M=np.zeros((n,n),np.int64); M[I,J]=best; M[J,I]=best
g=lambda f,c=0:{M[int(a),int(b)] for a,b in (l.split()[c:c+2] for l in open(f))}
op=g('c_open2.txt'); big={M[idx[w[5]],idx[w[6]]] for w in map(str.split,open('big_witnesses.txt'))}
base=g('c_open.txt')|g('c_bounded.txt')|g('certs.txt')
imp=(base-op-big)|{M[int(l.split('|')[1].split()[0]),int(l.split('|')[1].split()[1])] for l in open('div_status.txt') if l.startswith('impossible')}
sol=np.array(sorted(set(best.tolist())-imp)); bnd=g('c_bounded.txt')
X2=np.zeros(n*n,np.int64)   # indexed by canonical pair key
def add(vals,s):
    if len(s)<2: return
    x2=sorted(vals)[1]; s=np.array(s); a,b=np.triu_indices(len(s),1); k=M[s[a],s[b]]
    np.maximum.at(X2,k,min(x2,10**18))
for f in ['classes.txt','classes3_110.txt','classes3_600.txt','e4_601_1200.txt']+glob.glob('probe/*.txt'):
    for l in open(f):
        p=l.split('|')
        if len(p)>2:
            try: add([int(x) for x in p[0].replace(',',' ').split()][:4],[idx[x] for x in p[2].split()])
            except (KeyError,ValueError): pass
for f in sys.argv[1:]:
    for l in open(f):
        p=l.split('|'); add([int(x) for x in p[1].split()],[int(x) for x in p[3].split()])
for k in [M[int(l.split('|')[1].split()[0]),int(l.split('|')[1].split()[1])] for l in open('div_status.txt') if l.startswith('witness')]:
    X2[k]=max(X2[k],601)   # every solution of these has three numbers >= 601 (bounded2)
div=np.array(['/' in x for x in names]); isdiv=lambda k:div[k//n]|div[k%n]
x2=X2[sol]; inb=np.isin(sol,np.array(sorted(bnd)))
print('solvable pairs',len(sol),' bounded(111)',int(inb.sum()),' with bounded AND x2>=601 (contradiction?)',int((inb&(x2>=601)).sum()))
for T in [601,1201,2001,6001,20001]:
    c1=x2>=T; c2=inb&~c1; c3=~c1&~c2
    keep=sol[c1|c3]; A=np.isin(M,keep).astype(np.float64); np.fill_diagonal(A,0)
    t=np.trace(A@A@A)/6
    print('T=%5d case1 %5d case2 %5d case3 %5d | triangles raw %d ~canon %d'%(T,c1.sum(),c2.sum(),c3.sum(),t,t/24))
np.save('mc/pair_x2.npy',np.stack([sol,x2]))
