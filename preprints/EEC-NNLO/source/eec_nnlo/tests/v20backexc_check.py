"""Exact control integrals and face-level consistency for both section choices."""
from v20backexc import *
import hashlib
def check_kernel():
    ctx.cap=max(ctx.cap,8)
    a,c=Q(3,4),Q(6,5)
    B=bfact(a,c);b=Series([0,1],prec=5)
    assert not B(0,0)-(a+c)/(a*c)
    assert not B(1,1)-b/(1+(a+c)*b)
    assert not B(-1,2)-(1+c*b)/(a*(-1+a*b))
    assert not B(-1,0)-(a+c)*(-1+(a+c)*b)/(a*c*(-1+a*b))
    # At b=0, the absolutely convergent five-letter integral below is zeta(2).
    X,Y=ring().gens()[:2]
    poly=(X,Y,1+X,1+Y,1+X+Y)
    D={}
    for f,h in zip(poly,(1,2,-4,-5,-6)):add(D,f,eye(1),h)
    K=Set(D)
    for order in ((0,1),(1,0)):
        w=K.product([(p,-1)for p in poly[2:]])
        assert w[0]==1
        V={w[1]:Mat([[1],[0],[0],[0],[0]])}
        S=action(D,V,order,mzv(4),4)
        assert S[:3]==[0,0,sy.zeta(2)],S
        # Suppress infinity so the sole double pole is the origin, with residue 1/(1*2).
        z=K.product([(X,-1),(Y,-1),(1+X+Y,-1)])
        T=action(D,{z[1]:V[w[1]]},order,mzv(4),4)
        assert T[0]==sy.Rational(1,2),T

def source_check():
    ids=set(signatures())
    src=hashlib.sha256()
    for lo,hi in ((0,330),(330,470),(470,630)):
        with gzip.open(results/f'v20backjet_0_5_5_5_{lo}_{hi}.jsonl.gz','rb')as s:
            for line in s:
                x=json.loads(line.split(b',"rows":',1)[0]+b'}')
                k=(x['i'],tuple(x['r']),x['order'])
                if k in ids:
                    ids.remove(k);src.update(line)
    assert not ids
    with gzip.open(results/'v20backexc_input.jsonl.gz','rb')as s:
        assert src.hexdigest()==hashlib.file_digest(s,'sha256').hexdigest()
    return src.hexdigest()

def check_table():
    data=load('backexc')
    assert list(data)==['101','211']
    assert len(signatures())==37
    assert len(set(signatures()))==37
    assert sum(x!=y for x,y in zip(*data.values()))==31
    for seed,tab in data.items():
        assert [(v['i'],tuple(v['r']),v['order'])for v in tab]==signatures()
        cells=[u for k in tab for u in k['b'].values()]
        assert len(cells)==84 and all(u['-1']=='0'for u in cells)
        assert sum(bool(Q(u['0'])) for u in cells)==59
    return {'faces':37,'color_slots_per_seed':84,'nonzero_constants_per_seed':59,'seed_dependent_faces':31}

if __name__=='__main__':
    check_kernel()
    out=check_table()
    out['filtered_sha256']=source_check()
    out['table_sha256']=hashlib.sha256((results/'v20backexc.json').read_bytes()).hexdigest()
    print(json.dumps(out,indent=1))
