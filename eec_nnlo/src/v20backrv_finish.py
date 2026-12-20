"""Collect completed independent CT shards, with direct high-slope checks."""
from v20backrv_extra import *
from v20backrv_join import packall,run_join
from v20backrv_five import target

def tail(a,b):
    raw=filename('int_%s_%s_5_5.json.gz'%(a,b))
    if not raw.exists():
        tab=run(5,5,a,b)
        if tab['failed']:run_extra(a,b)
    elif data(a,b)['failed']:run_extra(a,b)
    if data(a,b)['failed']:
        print('need',a,b,data(a,b)['failed'],flush=True)
    else:print('integrated',a,b,flush=True)
def recover():
    a,b=700,708
    def rows():
        with gzip.open(target(a,721),'rt',encoding='utf8')as fp:
            for s in fp:
                y=json.loads(s)
                if y['i']>=b:return
                yield y
    save_lines(target(a,b),rows())

if __name__=='__main__':
    guard(870)
    if sys.argv[1]=='recover':recover()
    else:
        for i in map(int,sys.argv[1:]):tail(i,bounds[bounds.index(i)+1])
