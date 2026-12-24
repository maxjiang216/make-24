# Merge class files; compare the pairs they contain with the pair table.
import numpy as np
L=open('f.txt').read().split('\n'); n=int(L[0]); idx={l.split()[0]:i for i,l in enumerate(L[1:n+1])}
pr=np.array([list(map(int,l.split())) for l in L[n+1:n+25]]); I,J=np.triu_indices(n,1); best=None
for p in pr:
    x,y=p[I],p[J]; k=np.minimum(x,y)*n+np.maximum(x,y); best=k if best is None else np.minimum(best,k)
M=np.zeros((n,n),int); M[I,J]=best; M[J,I]=best
A=set(); T={}
for f in ('classes.txt','classes3_110.txt','classes3_600.txt','e4_601_1200.txt'):
    C=set()
    for l in open(f):
        s=tuple(sorted(idx[x] for x in l.split('|')[2].split())); C.add(s)
        if len(s)>1:
            a,b=np.triu_indices(len(s),1); s=np.array(s)
            for k in M[s[a],s[b]].tolist(): T.setdefault(k,l.split('|')[0])
    A|=C; print(f,len(C),'union',len(A))
g=lambda f,c=0:{M[int(a),int(b)] for a,b in (l.split()[c:c+2] for l in open(f))}
op=g('c_open2.txt'); big={M[idx[w[5]],idx[w[6]]] for w in map(str.split,open('big_witnesses.txt'))}
base=g('c_open.txt')|g('c_bounded.txt')|g('certs.txt')   # everything without an early witness
imp=base-op-big
print('table: impossible',len(imp),'open',len(op),'big',len(big))
print('CONTRADICTIONS (impossible but found):',len(imp&T.keys()))
new=op&T.keys(); print('open pairs now witnessed',len(new),'-> open',len(op-new),' can occur',len(set(M[I,J].tolist())-imp-op)+len(new))
print('of 36 big, also found by 600 run',len(big&T.keys()))
with open('c_open4.txt','w') as o:
    for l in open('c_open2.txt'):
        a,b=map(int,l.split()[:2])
        if M[a,b] not in T: o.write(l)
sz={}
for s in A: sz[len(s)]=sz.get(len(s),0)+1
print('classes by number of solutions',[(k,sz[k]) for k in sorted(sz)][:8])
