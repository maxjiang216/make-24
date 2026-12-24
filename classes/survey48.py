# survey of open division pairs: eliminate a variable linear in one equation, report the remaining equation's degrees
import sympy as sp
L=open('f.txt').read().split('\n'); nm=[l.split()[0] for l in L[1:] if l]
V=sp.symbols('a b c d'); loc=dict(zip('abcd',V))
def eqs(i,j): return [sp.numer(sp.together(sp.sympify(nm[k],locals=loc)-24)) for k in (i,j)]
def elim(e1,e2):
    "all ways: v linear in e1 -> (v, num of e2 with v substituted)"
    out=[]
    for E1,E2 in ((e1,e2),(e2,e1)):
        for v in V:
            if sp.degree(E1,v)==1:
                p=sp.Poly(E1,v); A,B=p.all_coeffs(); s=-B/A
                F=sp.factor(sp.numer(sp.together(E2.subs(v,s))))
                out.append((v,s,F))
    return out
if __name__=='__main__':
    for l in open('div_status.txt'):
        p=[x.strip() for x in l.split('|')]
        if p[0]!='open': continue
        i,j=map(int,p[1].split()); e1,e2=eqs(i,j)
        best=None
        for v,s,F in elim(e1,e2):
            lin=[str(w) for w in V if w!=v and sp.degree(F,w)==1]
            k=(len(lin),-sp.Poly(F).total_degree())
            if best is None or k>best[0]: best=(k,v,s,F,lin)
        k,v,s,F,lin=best
        print(f'{i}/{j} [{p[2]}] {v}={s}  F={F}  linear in {lin}')
