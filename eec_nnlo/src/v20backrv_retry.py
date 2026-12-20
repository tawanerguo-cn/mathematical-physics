"""Finish non-unit-width quotients skipped by the ordinary two-dimensional chart."""
from v20backrv_extra import *
from v20backrv_join import *
def finish(a,b):
    xp=filename('extra_%s_%s.json'%(a,b))
    tab=json.loads(xp.read_text(encoding='utf8'))
    need=data(a,b)['failed']
    if not need:return
    for x in missing(a,b):
        if [x['i'],x['r']]not in need:continue
        T=[evaluate(x,k)for k in (101,211)]
        if None in T:print('failed',x['i'],x['r'],init(x)[1]);continue
        vals=[[[c,j,str(q)] for(c,j),q in sorted(t.items())]for t in T]
        print('added',x['i'],x['r'],vals,flush=True)
        tab.append([x['i'],x['r'],x['cols'],vals])
    xp.write_text(json.dumps(tab,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':
    guard(820)
    for arg in map(int,sys.argv[1:]):finish(arg,bounds[bounds.index(arg)+1])
