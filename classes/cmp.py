import sys
def rd(f): return {tuple(sorted(l.split('|')[2].split())):l.split('|')[0] for l in open(f) if len(l.split('|')[2].split())>1}
old=rd(sys.argv[1]); new={}
for f in sys.argv[2:]: new.update(rd(f))
print('old',len(old),'new',len(new),'missed by new',len(old.keys()-new.keys()),'extra in new',len(new.keys()-old.keys()))
for k in list(old.keys()-new.keys())[:6]: print('  missed',old[k],k[:4])
for k in list(new.keys()-old.keys())[:4]: print('  extra',new[k],k[:4])
