# gaps3.py on each surviving order of an open division pair (orders.py kills the rest by coefficient signs).
# An order adds side conditions  next - prev - 1 >= 0  (strict) or  x - y >= 0, y - x >= 0  (tie).  Lower bounds: every
# solution has three numbers >= 601 (bounded2.cpp), so in an order the smallest variable has bound 1 if it is alone in
# its block, every other variable 601 (a tied smallest block means all four >= 601).
# The pair is impossible when every one of the 75 orders is dead (by orders.py or here).
# usage: python ordrun.py SECONDS WORKERS OUT [pairs...]
import sys, os, time, multiprocessing as mp
import gaps3 as g
from orders import weak_orders, dead, fmt
from survey48 import V
gaps3_ANY = True
def job(args):
    i, j, order, T = args
    import resource
    lim = int(os.environ.get('WORKER_MB', '900'))*2**20; resource.setrlimit(resource.RLIMIT_AS, (lim, lim))
    g.ANY = True; g.IMP = False
    idx = {v: k for k, v in enumerate(V)}; G = g.G
    cons = []
    for a_, b_ in zip(order, order[1:]):
        cons.append(G[idx[b_[0]]] - G[idx[a_[-1]]] - 1)
    for blk in order:
        for x, y in zip(blk, blk[1:]):
            cons += [G[idx[x]] - G[idx[y]], G[idx[y]] - G[idx[x]]]
    LO = {idx[v]: 601 for v in V}
    if len(order[0]) == 1: LO[idx[order[0][0]]] = 1
    st = ([g.F[i], g.F[j]], list(G[:4]), LO, cons, 4, [g.DEN[i], g.DEN[j]])
    t0 = time.time(); g.solve.end = t0 + T; r = 'open'; log = []
    try:
        for B in range(1, 12):
            log = []; r = g.solve(st, {i, j}, B, {}, log)
            if r != 'open': break
    except (g.Out, OverflowError, MemoryError): r = 'open'
    return i, j, fmt(order), (r if isinstance(r, str) else r[0] + ' ' + str(r[1])), time.time() - t0, ' ; '.join(log)[:3000]
if __name__ == '__main__':
    T, W, out = float(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    pairs = [tuple(map(int, a.split('/'))) for a in sys.argv[4:]] or \
            [tuple(map(int, l.split('|')[1].split())) for l in open('div_status.txt') if l.startswith('open')]
    jobs = [(i, j, o, T) for i, j in pairs for o in weak_orders(V) if not dead(i, j, o)]
    print('jobs', len(jobs), flush=True)
    with mp.get_context('fork').Pool(W, maxtasksperchild=1) as pool, open(out, 'a') as fo:
        for i, j, o, r, t, log in pool.imap_unordered(job, jobs):
            line = '%s | %d %d | order %s | %.1fs | %s' % (r, i, j, o, t, log)
            fo.write(line + '\n'); fo.flush(); print(line[:160], flush=True)
