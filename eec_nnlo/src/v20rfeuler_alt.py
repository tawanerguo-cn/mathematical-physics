"""Additional physical checks using the original Schwinger numerator or different transfer charts."""
from v20rfeuler_run import *
from v20edge10f import chart
from v20jthirteen_axes import axis
from v20rfthirteen import solve as independent
from v20rffin import gaussian,parts

def change(i,e,D,E,o):
    assert i==172
    Z={k:Rat(v.coeffs())for k,v in E.items()}
    if e==3:
        D,Z=chart(D,Z)
        o=(11,2,0,10,4,3)
    else:
        D,Z=axis(D,Z,(0,8),(0,1,2,3,4,8,11))
        o=(11,3,8,4,0,1)
    return D,{k:Poly(w.coeffs())for k,w in Z.items()if w},o

def eval172(i,e,c,key,T,show=True):
    D,E,o=unit(i,key,T)
    D,E,o=change(i,e,D,E,o)
    rays=audit(D,E,list(o),False)
    assert not [r for r in rays if r[1]==0 and r[2]<=0]
    initial=len(E)
    E=compact2(E,D)
    a=push(D,E,o,show,limit=6)
    return dict(idx=i,c=c,edge=e,I=key[0],p=key[1],J=key[2],
                chart='additional ratio'if not e else 'rescale by 1+e',
                combined_t_w=bool(e==3),rays=len(rays),initial=initial,packed=len(E),
                order=o,b={m:v for m,v in a.items()if int(m)<=0 and v})
def resume172():
    K=checkpoint();B=bank()
    for e in (0,3):
        for c,(k,t)in B[172,e].items():
            uid=f'172_{e}_{c}'
            if uid in K['rows']:continue
            K['rows'][uid]=eval172(172,e,c,k,t)
            summary(K,B)
            print('recovered',uid,flush=True)
            gc.collect()

def alternative(i,e,c,key,T,show=False):
    if i==172:return eval172(i,e,c,key,T,show)
    if i==164:
        assert e==0
        a=independent(key,{c:T},'raw',show)
        a['b']=a['b'][str(c)]
        return a
    assert i==200
    U=[(c,j,X,D,v)for j,X,D,v,k in T]
    D,E=gaussian(key,U,[c])
    V=parts(D,E,key[1]);scores=[];coeffs=[]
    for D,E,o in V:
        val=audit(D,E,list(o),False)
        assert not [r for r in val if r[1]==0 and r[2]<=0]
        scores.append(dict(order=o,rays=len(val),terms=len(E)))
        coeffs.append(push(D,E,o,show,limit=6))
    return dict(method='gaussian',units=scores,b=total(coeffs))

def compare(names,show=False):
    f=results/'v20rfeuler_alt.json'
    result=json.loads(f.read_text(encoding='utf8'))if f.exists()else {}
    K=checkpoint();B=bank();tic=time.monotonic()
    for uid in names:
        if uid in result:continue
        i,e,c=map(int,uid.split('_'))
        key,T=B[i,e][c]
        prev=K['rows'][uid]['b']
        # The full five- and six-variable direct Schwinger expansion can be very large.
        # Use a single physical angular monomial for this independent test.
        sample=None
        if i in (164,200):
            w=min(T,key=lambda t:(sum(t[2]),t[0],degree(key[0],key[2],t[1]),sum(abs(z)for z in t[1]),t[1]))
            T=[v for v in T if v[1:3]==w[1:3]]
            sample=dict(X=w[1],D=w[2],rows=len(T))
            D0,E0,O=unit(i,key,T)
            prev=push(D0,E0,O,show,limit=6)
        x=alternative(i,e,c,key,T,show=show)
        x['sample']=sample
        V=x['b']
        for j in range(-7,1):
            d=s.expand(s.sympify(V.get(str(j),'0'))-s.sympify(prev.get(str(j),'0')))
            assert d==0,(uid,j,d)
        x['equal_through_b0']=True
        result[uid]=x
        tmp=f.with_suffix('.new');tmp.write_text(json.dumps(result,indent=1,default=str)+'\n',encoding='utf8');tmp.replace(f)
        print('checked',uid,round(time.monotonic()-tic,2),flush=True)
        gc.collect()
if __name__=='__main__':
    guard(900)
    if sys.argv[1:]==['resume172']:resume172()
    else:compare(sys.argv[1:]or ['200_0_0','164_0_0'],True)

