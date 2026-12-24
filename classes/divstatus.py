# combine div_gaps*.txt: a pair is impossible when its four slots a-d are proved (each by any run; every run's prover version
# passed the controls). writes div_status.txt and the inputs of the next run: div_hardN.txt (all four open), div_slotsN.txt.
import collections,glob,sys
st=collections.defaultdict(dict); wit={}
for f in sorted(glob.glob('div_gaps*.txt')):
    for l in open(f):
        p=[x.strip() for x in l.split('|')]; k=p[1]; s=p[2].split()[-1]
        if p[0]=='witness': wit[k]=p[-1]
        if s!='x' and (p[0]=='proved' or st[k].get(s)!='proved'): st[k][s]=p[0]
n=collections.Counter(); H=open('div_hard_next.txt','w'); P=open('div_slots_next.txt','w')
with open('div_status.txt','w') as o:
    for k in sorted(st,key=lambda k:tuple(map(int,k.split()))):
        op=[s for s in 'abcd' if st[k].get(s)!='proved']
        r='witness' if k in wit else 'impossible' if not op else 'open'; n[r]+=1
        o.write('%s | %s | %s\n'%(r,k,wit.get(k,' '.join(op))))
        if r=='open':
            if len(op)==4: H.write(k+' x\n')
            else: P.write(''.join('%s %s\n'%(k,s) for s in op))
print(dict(n))
