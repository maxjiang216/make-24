# usage: python divfeat.py [div_gapsNx.txt]: what is left after simplify (slot x) for the open hard pairs
import sys,collections
sys.path.insert(0,'.'); import gaps; gaps.ANY=True
from flint import fmpz_mpoly
op=[tuple(map(int,l.split('|')[1].split())) for l in open(sys.argv[1] if len(sys.argv)>1 else 'div_gaps4x.txt') if l.startswith('open')]
f=collections.Counter(); ex={}
def top(e):
    d=e.total_degree(); return gaps.R.from_dict({m:c for m,c in e.to_dict().items() if sum(m)==d})
for p in op:
    st=([gaps.F[k] for k in p],list(gaps.G[:4]),{0:601,1:601,2:601,3:601},[],4,[gaps.DEN[k] for k in p])
    ss=gaps.simplify(st)
    if not ss: f['dead']+=1; continue
    s=ss[0]; eqs=s[0]; vs=sorted({v for e in eqs for v in gaps.vars_(e)}); k=[]
    if len(eqs)==1 and len(vs)==2: k.append('curve (2 vars)')
    if len(eqs)==1 and len(vs)==3: k.append('surface (3 vars)')
    if len(eqs)>=2: k.append('%d eqs'%len(eqs))
    for e in eqs:
        for v in gaps.vars_(e):
            if e.degrees()[v]==1:
                cf=e-gaps.put(e,{v:gaps.ZERO}); c=gaps.put(cf,{v:gaps.ONE})
                k.append('linear, constant coeff' if c.is_constant() else 'linear, coeff of one sign' if abs(gaps.sign(c,s[2]))==1 else 'linear, coeff mixed sign')
        t=top(e); fs=[g for g,_ in t.factor()[1] if not g.is_constant()]
        if len(fs)>=2 or any(m>1 for _,m in t.factor()[1]): k.append('top form splits')
    for x in set(k): f[x]+=1; ex.setdefault(x,(p,' ; '.join(map(str,eqs))))
print('undecided hard pairs',len(op))
for x,c in f.most_common(): print('%4d  %-28s e.g. %s'%(c,x,str(ex.get(x,''))[:150]))
