# all division-free pairs up to relabeling, with their status from the known classes
exec(open('nodiv.py').read().split("print('pairs'")[0])
S='/tmp/claude-1000/s/406299790015/scratchpad/'
for nme,st in (('open',allp&op),('seen',allp&seen),('imp',allp-seen-op)): open(S+'nd_'+nme+'.txt','w').write(''.join(f'{i} {j}\n' for i,j in sorted(st)))
