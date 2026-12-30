"""Positive Schwinger ray integration for five-dimensional central graphs."""
from v20backrrone_stage import *
from v20backrrone_geo import paths
def chart(h,A,ids):
    W=[unpack(h,p)for p in (h.U,h.V,*h.B)]
    possible=paths(getset([W[j]for j in (0,1,*(i+2 for i in ids))]),tuple(range(len(h.fs)+1)))
    assert possible
    D,T,_=initial(h,A,ids)
    return D,T,min(possible)[1],None
def solve5(k,name,start=1):
    fam=reflected_families(k)
    fs=next(f for f in fam if tag(f)==name)
    key=(fs[start],*fs[:start],*fs[start+1:])
    h,f,A,g=shape(key,fam[fs])
    print('setup',name,k,start,'rays',g.stats(),usage(),flush=True)
    ans=stage_eval(h,f,A,g,verbose=True,chart=chart)
    q=results/f'v20backgap12_stage_{k}_m_{name}.json'
    if q.exists():assert json.loads(q.read_text(encoding='utf8'))==ans
    else:q.write_text(json.dumps(ans,indent=1)+'\n',encoding='utf8')
    print(name,k,ans['FAA'],flush=True)
if __name__=='__main__':
    install(855)
    solve5(int(sys.argv[1]),sys.argv[2],*map(int,sys.argv[3:]))
