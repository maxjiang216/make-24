# Check generated Lean files, each lean run in its own memory-capped scope; a file with failures (or out of memory) is
# split into smaller pieces and the failed theorems are retried.   usage: python lc.py DIR...  (under lean24/Lean24/Div)
# A theorem counts only if "#print axioms" shows exactly propext, Classical.choice, Quot.sound.
# Appends "DIR name ok" lines to runs/lean_verified.txt (resumable); ends with a count per DIR.
import sys,os,re,glob,subprocess
env=dict(os.environ,PATH=os.path.expanduser('~/.elan/bin')+':'+os.environ['PATH'])
STD=re.compile(r"^'(\w+)' depends on axioms: \[propext, Classical\.choice, Quot\.sound\]$",re.M)
VER='runs/lean_verified.txt'
def verified():
    return {tuple(l.split()[:2]) for l in open(VER)} if os.path.exists(VER) else set()
def run(text,J):
    os.makedirs('lean24/Lean24/Div/Tmp',exist_ok=True); f='lean24/Lean24/Div/Tmp/T.lean'; open(f,'w').write(text)
    cmd=['systemd-run','--user','--scope','-q','-p','MemoryMax=9G','-p','MemorySwapMax=0','-p','CPUQuota=800%','nice','-n','19',
         'timeout','1800','lake','env','lean','-j',str(J),'Lean24/Div/Tmp/T.lean']
    r=subprocess.run(cmd,cwd='lean24',env=env,capture_output=True,text=True)
    return set(STD.findall(r.stdout))
def check(d,head,thms,J,depth=0):
    "thms: [(name, text)]"
    ok=run(head+''.join(t for _,t in thms)+''.join('#print axioms %s\n'%n for n,_ in thms),J)
    with open(VER,'a') as o:
        for n,_ in thms:
            if n in ok: o.write('%s %s\n'%(d,n))
    bad=[x for x in thms if x[0] not in ok]
    print(d,'piece of',len(thms),'verified',len(thms)-len(bad),flush=True)
    if not bad or len(thms)==1: return
    size=20 if len(bad)>20 else 5 if len(bad)>5 else 1
    for i in range(0,len(bad),size): check(d,head,bad[i:i+size],2 if size>1 else 1,depth+1)
if __name__=='__main__':
    subprocess.run(['lake','build','Lean24.Div.Base2'],cwd='lean24',env=env,capture_output=True,check=True)
    for d in sys.argv[1:]:
        total=0
        for f in sorted(glob.glob('lean24/Lean24/Div/%s/S*.lean'%d)):
            s=open(f).read(); s=s[:s.index('\n#print axioms')+1]
            a=s.index('\ntheorem ')+1; head=s[:a]
            thms=[(t.split()[1],t) for t in re.split(r'(?m)^(?=theorem )',s[a:]) if t]
            total+=len(thms); done=verified()
            # results of the earlier plain runs count, if the file has not changed since
            o='runs/lean_%s/%s.out'%('div' if d=='Gen' else d,os.path.basename(f)[:-5])
            if os.path.exists(o) and os.path.getmtime(o)>os.path.getmtime(f):
                prev=set(STD.findall(open(o).read()))
                with open(VER,'a') as v:
                    for n,_ in thms:
                        if n in prev and (d,n) not in done: v.write('%s %s\n'%(d,n))
                done=verified()
            todo=[x for x in thms if (d,x[0]) not in done]
            if len(todo)>40:
                for i in range(0,len(todo),25): check(d,head,todo[i:i+25],4)
            elif todo: check(d,head,todo,2)
        v=verified(); print('TOTAL',d,'theorems',total,'verified',sum(1 for x in v if x[0]==d),flush=True)
