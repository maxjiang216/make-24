# List the theorems that failed in runs/lean_*/ and the exports skipped for time, as input lines for leanlp_all.py (SETS=).
# usage: python leanfix.py         writes runs/fix_div.txt (pairs, "proved | f g | slot s |") and runs/fix_nd.txt
import re,glob,os
bad=set()
for d,out in (('lean_div','Gen'),('lean_Gen2','Gen2'),('lean_GenND','GenND')):
    for f in glob.glob('lean24/Lean24/Div/%s/S*.lean'%out):
        o='runs/%s/%s.out'%(d,os.path.basename(f)[:-5])
        if not os.path.exists(o): continue
        ok=set(re.findall(r"^'(\w+)' depends on axioms: \[propext, Classical\.choice, Quot\.sound\]$",open(o).read(),re.M))
        bad|={t for t in re.findall(r'^theorem (\w+)',open(f).read(),re.M) if t not in ok}
for out in ('Gen2','GenND'):
    for l in open('lean24/Lean24/Div/%s/export.txt'%out):
        a,st=[x.strip() for x in l.split('|')]
        if st=='skip: time':
            t=a.split(); bad.add(('nodiv_' if out=='GenND' else 'pair_')+'_'.join(t[:-1])+('_'+t[-1] if out!='GenND' else ''))
div=sorted(t for t in bad if t.startswith('pair_')); nd=sorted(t for t in bad if t.startswith('nodiv_'))
open('runs/fix_div.txt','w').write(''.join('proved | %s %s | slot %s |\n'%tuple(t.split('_')[1:]) for t in div))
open('runs/fix_nd.txt','w').write(''.join('todo | %s |\n'%' '.join(t.split('_')[1:]) for t in nd))
print('failed or timed out: division',len(div),' division-free',len(nd))
