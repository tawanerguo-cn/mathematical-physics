"""Verify the previous N=0 projections with the divided recurrence and current tree coordinates."""
from v20rfeuler_run import *
from v20cycleeuler import keys,orient
from v20jfull_energy import cases
from v20edge10f import chart
from v20jthirteen_axes import axis

def lower_source(idx,c):
    if idx==200:
        I=(15,);J=(5,)
        return I,J,cases(c)[I,(0,3,4),J]
    key=keys[int(idx==172)]
    return key[0],*orient(key,c)

def previous(idx,c,e):
    if idx==200:
        V=json.loads((results/'v20jfull_energy.json').read_text(encoding='utf8'))
        return [Q(1)],V[str(((15,15),(e,4),(5,)))]['b']
    group=114 if idx==164 else 117
    A=json.loads((results/f'v20cycleeuler_{group}_{c}.json').read_text(encoding='utf8'))
    if idx==164:
        keys=[str(((13,15,15),(e,4),(5,)))]
        if e==3:keys.append(str(((13,13,15),(e,4),(5,))))
    else:keys=['edge10x' if e==0 else 'edge10f']
    return [Q(v)for v in A['denom']],total(A['rows'][name]['b']for name in keys)

def adjust(i,e,D,E,o):
    if i==172:
        T={k:Rat(v.coeffs())for k,v in E.items()}
        if e==3:
            D,T=chart(D,T)
            o=(11,2,0,10,4,3)
        else:
            D,T=axis(D,T,(0,8),(0,1,2,3,4,8,11))
            o=(11,3,8,4,0,1)
        E={k:Poly(w.coeffs())for k,w in T.items() if w}
    return D,E,o

def compare(idx,c,e,show=False,alt=False):
    I,J,U=lower_source(idx,c)
    x=partition(I,J,U)
    key=tuple(sorted(I+(15,))),(e,4),J
    D,E,o=unit(idx,key,x[key])
    if alt:D,E,o=adjust(idx,e,D,E,o)
    rays=audit(D,E,list(o),False)
    assert not [r for r in rays if r[1]==0 and r[2]<=0]
    from v20rfeuler_tight import push2
    V=push2(f'old_{idx}_{e}_{c}',D,compact2(E,D),o,show)
    g,w=previous(idx,c,e)
    res=defaultdict(int)
    for n,v in V.items():
        for j,q in enumerate(g):res[int(n)+j]+=s.sympify(v)*s.Rational(str(q))
    for n,v in w.items():res[int(n)]-=s.sympify(v)
    delta={n:str(s.expand(v))for n,v in res.items()if n<=0 and s.expand(v)}
    assert not delta,(idx,c,e,delta)
    return dict(idx=idx,c=c,e=e,N=0,count=len(U),rays=len(rays),order=o,exact=True)

def run_old():
    f=results/'v20rfeuler_old.json'
    D=json.loads(f.read_text(encoding='utf8'))if f.exists()else {}
    t=time.monotonic()
    for i in (200,164,172):
        for e in (0,3):
            key=f'{i}_{e}'
            if key in D:continue
            D[key]=compare(i,0,e,alt=(i==172))
            print('old',i,e,D[key],round(time.monotonic()-t,2),flush=True)
            temp=f.with_suffix('.new')
            temp.write_text(json.dumps(D,indent=1)+'\n',encoding='utf8');temp.replace(f)
            gc.collect()
if __name__=='__main__':
    guard(900);run_old()

