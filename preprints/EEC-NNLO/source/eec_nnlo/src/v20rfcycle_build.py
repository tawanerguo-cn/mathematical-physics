"""Rebuild or audit the archived N=1 cycles. Never delete the saved tables.

For a fresh reconstruction run in a separate copy lacking the rf cycle
answers. Each completed component is reused after a restart.
"""
from pathlib import Path
import argparse,subprocess,sys,json
from v20rfringjob import basis,entries,fname,results
def pivots():
    for i in sorted({a for a,c in entries()}):
        if i in (164,172):continue
        for k in sorted(set(j for y in basis(i).values()for j in y)):
            yield i,k
    for c in sorted({k for a,k in entries()if a in (164,172)}):yield 164172,c
def child(i,c):
    from v20rfseven_guard import install
    install(1510 if i==194 else 1240)
    from v20rfringfast import group,engine
    from v20rfmemory import memory
    group(i,c,engine=memory if i in (195,210,213)else engine)
def call(file,*a):
    subprocess.run([sys.executable,'-u',str(Path(__file__).resolve().with_name(file+'.py')),*map(str,a)],
                   check=True,cwd=results.parent)
def run():
    for p in ('v20rfcycles','v20rfbox','v20rfeuler_run'):call(p)
    for i,c in pivots():
        dst=fname(i,c)
        if dst.exists() and 'b'in json.loads(dst.read_text(encoding='utf8')):continue
        if i in (210,213):
            assert c==0
            for n in range(2 if i==210 else 3):call('v20rfraws',f'{i}-0-{n}')
            call('v20rfjoint',i)
            call('v20rfjoint_pack',i)
        else:call('v20rfcycle_build','--one',i,c)
    call('v20rfcycle_join')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--one',nargs=2,type=int)
    p.add_argument('--resume',action='store_true')
    args=p.parse_args()
    if args.one:child(*args.one)
    elif args.resume:run()
    else:
        for i,c in pivots():
            d=fname(i,c)
            print(i,c,'done'if d.exists()and 'b'in json.loads(d.read_text(encoding='utf8'))else 'pending')
