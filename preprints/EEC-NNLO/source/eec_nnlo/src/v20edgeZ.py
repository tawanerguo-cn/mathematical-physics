"""Z scalar of K3q;4 in the convention of v20jetray, with unit numerator."""
from pathlib import Path
import json
import sympy as sy

root=Path(__file__).resolve().parents[1]
archive=root/'results/v20edgeZ.json'
def exact():
    """Coefficients of b^-2, b^-1 and b^0, including the full prefactor in (1)."""
    return tuple(map(sy.sympify,json.loads(archive.read_text(encoding='utf8'))['exact']))

def polynomials():
    from v20jetr import ring
    x,y,r,s,a,t,k=ring().gens()[:7]
    C=s*((1+t)*x+y)
    G=(r+s)*((1+t)*x+y)+a*r*(x+y)+k
    J=y*((1+a)*r+s)+k
    M=J+(1+a)*x*y
    D=C+(1+t)*s*r
    A=G*M-J**2
    E=G*D-C**2
    B=C*J-s*y*G
    F=(E*A-B**2)/G
    assert E*A-B**2==G*F
    vals={};der={}
    for q,P in zip('GAEBF',[G,A,E,B,F]):
        vals[q]=P.subs({'t':0});der[q]=P.derivative(6).subs({'t':0})
    W=x+y+r+s;L=x+y+r
    assert vals['F']==r*s*x*y*(W+a*L+t*(x+r+s))*(W+a*L+t*((1+a)*(x+r)+s))
    return vals,der

def _fan(forms,indices):
    import numpy as np
    from v20fan import dd
    def support(q):
        assert all(v>0 for k,v in q.terms())
        return np.array([[int(m[j]) for j in indices] for m,v in q.terms()],dtype=np.int64)
    parts=[support(q) for q in forms if len(q)>1]
    I=np.eye(len(parts),dtype=np.int64)
    mat=np.vstack([np.c_[p,np.tile(I[i],(len(p),1))] for i,p in enumerate(parts)])
    V=dd(mat)[:,:len(indices)]
    V=V[V.any(axis=1)]
    def val(q):return np.min(V@support(q).T,axis=1)
    return V,val

def fan():
    import numpy as np
    from v20jetr import ring
    x,y,r,s,a,t=ring().gens()[:6]
    f,d=polynomials()
    S=x+y+r+s;L=x+y+r
    forms=[x,y,r,s,a,t,S,L]+list(f.values())+list(d.values())
    V,val=_fan(forms,[0,2,3,4,5])
    m=3*val(x)+4*val(y)+2*val(r)+3*val(s)+val(a)+val(t)-5*val(S)-val(L)-val(f['A'])
    slope=2*val(x*y*r*s)-8*val(S)-3*val(f['G'])+3*val(f['A'])-val(f['F'])
    p={q:val(d[q])-val(f[q]) for q in f}
    lam=2*val(f['B'])-val(f['E'])-val(f['A'])
    assert np.array_equal(lam,np.maximum(0,2*val(f['B'])-val(f['G'])-val(f['F'])))
    a0=m+np.minimum.reduce([p[k] for k in 'AGF'])
    r0=m+lam+np.minimum.reduce([p[k] for k in 'GAFEB'])
    return [[v.tolist(),int(i),int(j),int(l),int(k)]for v,i,j,l,k in zip(V,a0,slope,lam,r0)]

def outer():
    import numpy as np
    from v20jetr import ring
    x,y,r,s,a=ring().gens()[:5]
    L=x+y+r;S=L+s;K=(1+a)*(x+r)+s;Z=(1+a)*L+s
    H=(1+a)*r+s;R=r+s;U=x+R;V=x+r
    D,val=_fan([R,L,S,U,V,K,Z,H,x+y,1+a],[0,1,2,4])
    m=val(x**2*y**3*r**2*s**3*a)-5*val(S)-val(L)-val(R)-val(K)
    v=[-val(y*K),val(x*(1+a)**2)-val(H*K*Z),-val((x+y)*H),val(x)-val(r*V*Z),val(s)-val(V*K*Z)]
    return [[z.tolist(),list(map(int,b))] for z,b in zip(D,(m+np.array(v)).T)]

def build():
    from v20edgeZ_period import evaluate
    inner=fan();external=outer()
    assert [v for v in inner if v[1]<=0 or v[-1]<=0]==[[[0,0,0,0,-1],0,2,1,1]]
    assert all(min(v)>0 for _,v in external)
    c,ranks=evaluate()
    d=dict(scope='K3q;4, v20jetray (1), p/q=1, k=0, b=-epsilon',
           I=[7,13,15],J=[7],X=[0,1,0,1],D=[0,0,1,0,-1],
           powers=[-2,-1,0],exact=list(map(str,c)),decimal=[str(sy.N(t,35)) for t in c],
           order=['a','y','x','r'],gauge='s=1',ranks=ranks,
           inner_columns=['ray(x,r,s,a,t); y=1','power','slope','lambda','remainder_power'],
           inner=inner,outer_columns=['ray(x,y,r,a); s=1','powers(alpha,J,rootG,rootU,rootK)'],
           outer=external)
    archive.write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
    return d
if __name__=='__main__':print(build()['exact'])
