"""Integer valuations and compressed polynomial contractions for mixed PS."""
from v20ab_psfan import *
@lru_cache(None)
def tables():
    out={}
    for meta in sorted(DEST.glob('*_meta.json')):
        name=meta.name.partition('_')[0]
        if name=='gpconst':continue
        v=json.loads(meta.read_text(encoding='utf-8'))
        with np.load(DEST/(name+'_table.npz')) as data:
            tab=data['data']
        out[name]=dict(**v,exps=np.ascontiguousarray(tab[:,:4].T,dtype=np.int32),coef=np.ascontiguousarray(tab[:,4]))
    assert len(out)==17
    return out
@lru_cache(None)
def orders(bits,m):
    atoms,allvars,rates,extra,pre=weights(bits)
    out={}
    ray=np.array(m,np.int32)*np.array([1-2*b for b in bits],np.int32)
    for k,info in tables().items():
        n=int(np.min(ray@info['exps']))+sum(c*x*b for c,x,b in zip(info['odds'],m,bits))
        loss=sum(atoms[k[:2]+a if a in ('E','V','md','me') else a].val(m)*p for a,p in info['den'].items())
        if k in extra:loss+=extra[k].val(m)
        out[k]=n-loss+pre.val(m)+sum(m)-1
    return out
@lru_cache(None)
def missing(bits,m):
    return min(orders(bits,m).values())
def run():
    hits=Counter();rays=Counter()
    data=[]
    for b,e in charts():
        raw=[orders(b,m) for m in e['M']]
        for mass,m,row in zip(e['mass'],e['M'],raw):
            for k,v in row.items():
                if v<0:hits[k,mass,v]+=1
            if min(row.values())<0:rays[mass,m,min(row.values())]+=1
        data.append(dict(bits=b,**e,orders=raw))
    print(len(data),rays)
    print(hits)
    (ROOT/'results/v20ab_psorders.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='utf-8')
if __name__=='__main__':run()
