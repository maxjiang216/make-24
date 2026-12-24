# usage: apply.py result-file rule-files...: which surviving sets still need work, given proven rules "S forces h"?
# A set containing S but not h (up to relabeling b,c,d) is never a complete solution set.
import sys,collections
exec(open('closure.py').read().split("rows=set()")[0])
rules=set()
for f in sys.argv[2:]:
    for l in open(f):
        if l[0]!='1': continue
        r,s=l.strip().split(' || '); h=int(r.split()[1]); S=[int(k) for k in s.split('|')[0].split()]
        for p in S3: rules.add((frozenset(p[k] for k in S),p[h]))
rl=collections.defaultdict(list)
for S,h in rules: rl[min(S)].append((S,h))
killed=lambda s:any(S<=s and h not in s for k in s for S,h in rl[k])
alone={tuple(map(int,l.split())) for l in open('nd_alone.txt')}
C=collections.Counter(); left=[]
for l in open(sys.argv[1]):
    t=list(map(int,l.split('@')[0].split())); s=frozenset(t[1:]); z=len(s)
    if z<2: continue
    a=tuple(t[1:]) in alone; k=killed(s)
    assert not(a and k),('CONTRADICTION: rule kills a set that occurs alone',[nm[i] for i in s])
    st='occurs alone' if a else 'never alone (proved)' if k else 'LEFT solvable' if t[0]==2 else 'LEFT undecided'
    C[z,st]+=1
    if st[0]=='L': left.append(t)
print('labelled proven rules',len(rules))
for k,v in sorted(C.items()): print(k,v)
print('left in total',len(left)); open('nd_left.txt','w').write(''.join(' '.join(map(str,t))+'\n' for t in left))
for t in left[:12]: print('  ',t[0],[nm[k] for k in t[1:]])
