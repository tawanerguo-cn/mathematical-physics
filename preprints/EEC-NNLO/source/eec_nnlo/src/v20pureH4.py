"""FFF projection of the matched virtual finite term using the sparse H4 table."""
from functools import lru_cache
from pathlib import Path
import ctypes,os,shutil,sys,json,time
import numpy as np
from v20virt_pscan import risk,grids,full_box,edgesum,root
from v20vvrest_fast import build,table

store=root/'results'
cache=root/'build'/'v20pureH4'


def load(stem):
    return json.loads((store/(stem+'.json')).read_text(encoding='utf8'))


@lru_cache(None)
def project():
    (mul,coefs,cells,terms),_=table()
    groups=[];coeff=[];seq=[]
    k=0
    for t,(label,col,end) in enumerate(cells):
        if col:continue
        start=cells[t-1,2] if t else 0
        lo=int(coefs[start-1,1])if start else 0
        hi=int(coefs[end-1,1])
        seq.append(terms[lo:hi])
        piece=coefs[start:end].copy();piece[:,1]+=k-lo
        k+=hi-lo
        coeff.extend(piece)
        groups.append((label,0,len(coeff)))
    ids=np.concatenate(seq)
    used=np.zeros(len(mul)+21,dtype=bool);used[:21]=True;used[ids]=True
    for i in range(len(mul)-1,-1,-1):
        if used[21+i]:used[mul[i]]=True
    rename=(np.cumsum(used)-1).astype(np.uint16)
    return (rename[mul[used[21:]]],np.array(coeff,np.int32),
            np.array(groups,np.int32),rename[ids])


@lru_cache(None)
def one_color(mode):
    dll,_=build(quad=mode=='q',mixed=mode=='m')
    cache.mkdir(exist_ok=True,parents=True)
    target=cache/('v20pureH4_'+dll.name)
    # Isolate the library's process-global coefficient table from full-colour callers.
    if not target.exists() or target.read_bytes()!=dll.read_bytes():
        shutil.copyfile(dll,target)
    with os.add_dll_directory(str(Path(shutil.which('g++')).parent)):
        lib=ctypes.CDLL(str(target))
    init=lib.vrestinit
    init.argtypes=[ctypes.c_int,ctypes.c_void_p]*4;init.restype=None
    init(*(x for a in project() for x in (len(a),a.ctypes.data)))
    fn=lib.vrestcall
    fn.argtypes=[ctypes.c_int,ctypes.c_void_p,ctypes.c_void_p];fn.restype=None
    def kernel(s):
        s=np.ascontiguousarray(s,dtype='d')
        out=np.empty_like(s)
        fn(s.size//6,s.ctypes.data,out.ctypes.data)
        return out[...,0]
    return kernel


def cell(z,part,n,m,ex):
    arrays,wt=grids(z,part,n,m,ex)
    S,W,ct=full_box(z,part,*arrays)
    L=risk(S)
    i,j,k,b=np.indices(L.shape)
    severe=L<2.e-10
    if part in (0,1,4):severe|=(i==0)&(j==0)
    medium=(L<2.e-5)&~severe
    other=~(severe|medium)
    r=np.empty_like(W)
    for mode,ix in [('e',other),('m',medium),('q',severe)]:
        if np.any(ix):r[ix]=one_color(mode)(S[ix])
    h=wt*(r*W+ct[...,0])
    peak=abs(h.sum(axis=-1))
    redo=(~np.isfinite(h)|(peak[...,None]>12000/n**3))&~severe
    if np.any(redo):
        r[redo]=one_color('q')(S[redo])
        h=wt*(r*W+ct[...,0])
    assert np.isfinite(h).all()
    rng=np.random.default_rng(9184+part)
    audit=[]
    for ix in [other,medium]:
        ids=np.flatnonzero(ix&~redo)
        if not len(ids):continue
        a=abs(h).ravel()[ids]
        ids=np.unique(np.r_[ids[np.argsort(L.ravel()[ids])[:12]],
                            ids[np.argsort(-a)[:10]],rng.choice(ids,10)])
        loc=np.unravel_index(ids,L.shape)
        difference=W[loc]*wt[loc]*(one_color('q')(S[loc])-r[loc])
        audit.append(dict(n=len(ids),sumabs=float(abs(difference).sum()),delta=float(difference.sum())))
        h[loc]+=difference
    return dict(part=part,total=h.size,value=float(h.sum()),mixed=int(medium.sum()),
                quad=int(severe.sum()+redo.sum()),audit=audit)


def compute(z,n,m,ex):
    path=store/f'v20pureH4_{z}_{n}_{m}.json'
    if path.exists():
        data=json.loads(path.read_text(encoding='utf8'))
        assert (z,n,m,ex)==(data['z'],data['n'],data['m'],tuple(data['ex']))
    else:
        data=dict(z=z,n=n,m=m,ex=ex,rows=[])
    def save():
        tmp=path.with_suffix('.new')
        tmp.write_text(json.dumps(data,indent=1,allow_nan=False)+'\n',encoding='utf8')
        tmp.replace(path)
    for part in range(len(data['rows']),6):
        start=time.perf_counter()
        q=cell(z,part,n,m,ex)
        print(z,n,m,part,round(time.perf_counter()-start,2),q,flush=True)
        data['rows'].append(q);save()
    ct=np.array(load(f'v20vvrest_mom_{z}_6_4')['ct'])[:,0]
    face=load('v20virt_pedge')[str(z)]['continuum'][-1]
    edge=np.array(face['edges'])[:,0]
    base=edgesum(z,n,m,ex)[:,0]
    raw=np.array([row['value']for row in data['rows']])
    points=raw-base+edge
    data.update(raw=raw.tolist(),base=base.tolist(),edge=edge.tolist(),ct=ct.tolist(),
                cells=points.tolist(),H4=float(points.sum()-ct.sum()))
    save()
    print('H4',z,n,m,data['H4'],flush=True)
    return data


def run(n,m,ex):
    for z in (.25,.75):compute(z,n,m,ex)


if __name__=='__main__':
    run(int(sys.argv[1]),int(sys.argv[2]),tuple(map(float,sys.argv[3:]))or(1.12,1.03,1.5))
