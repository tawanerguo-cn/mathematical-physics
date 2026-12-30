"""All-order MZV certificate for the physical sum of RV11."""
from v20rmvglobal_pinches import *
from v20rmvglobal_euler import classify,ordered
import v20rmvglobal_cut as pc
from hashlib import sha256
from collections import Counter
def checkpath(r,p):
    if p['method']=='split4':F=split4(r,p['fix'])
    elif p['method']=='shift3':F=shift3(r,p['fix'],p['variant'])
    else:
        assert p['method']=='full'
        assert p['fix']in range(3)and p['pivot']in r['I']and p['choice']in (*r['B'],0)
        F=source(r,p)
    dim=1+len(r['I'])+len(r['B'])
    assert sorted(p['path'])==list(names[:dim])and set(p['signs'])<={1,-1}and len(p['signs'])==dim
    signed=tuple((names.index(v)+1)*w for v,w in zip(p['path'],p['signs']))
    for t in F:
        assert pos(t)
        lc=min((tuple(int(m[abs(x)-1])*(1 if x>0 else -1)for x in signed),c)for m,c in cache[t].terms())[1]
        assert lc==1,(r,p,t,lc)
    out=[]
    for k,(W,j)in enumerate(ordered(F,p)):
        L=classify(W,j,signed[k+1:])
        assert all(c in (['1'],['-1'])for v,c in L)
        out.append(L)
    return out

def checkgeo():
    T=read('short');E=read('euler');U=read('alternates');V=read('triangle')
    assert all(sha256((results/f'v20rmvglobal_{k}.json').read_bytes()).hexdigest()==v for k,v in E['digest'].items())
    assert not (U.keys()&V.keys())
    allids=set();done=set();ext=[];signs={};native=set()
    for i,r in enumerate(T):
        if len(r['B'])==3:continue
        sid=str(i);allids.update(tuple(v)for v in r['ids'])
        if any(row['euler']for row in E['entries'][sid]):
            if sid in U or sid in V:
                signs[sid]=checkpath(r,(U if sid in U else V)[sid])
            else:
                assert len(r['I'])==4 and len(r['N'])==5 and r['N'][3:]==[7,15]and 7 in r['B']and not r['R']
                ext.append(i)
                continue
        done.add(i)
    assert len(done)==476 and len(allids)==788 and len(ext)==15 and len(signs)==34
    for g,i,k,l,E0,N,I,*_ in lanes():
        if k*l!=1:continue
        if len(N)==5 and len(I)==4 and 7 in E0:
            assert I==(0,1,2,3)and not set(E0)-{3,5,6,7}and E0.count(7)==1
            native.add((g,i))
    assert native=={tuple(v)for i in ext for v in T[i]['ids']}
    assert set(U.keys())|set(V.keys())==signs.keys()
    P=read('pinches')
    counters=Counter();seen=set();extra={}
    for r,(pin,det,A) in zip(P,geomrows(),strict=True):
        assert (r['pinch'],r['det'])==(pin,det)
        assert tuple(tuple(r[k])for k in ('N','I','R','B'))==A
        N,I,R,B=A;seen.add((pin,det,B));counters[r['kind']]+=1
        t=physical(*A)
        if not t:assert r['kind']=='scaleless_plane';continue
        W=audit(t)
        if not W:assert r['kind']=='scaleless_lineality';continue
        assert all(w or ok for v,w,ok in W)
        if r['kind']=='table':
            i=r['native'];assert i in done
            assert tuple(tuple(T[i][k])for k in ('N','I','R','B'))==A
        else:
            assert r['kind']=='new'
            extra[str((pin,det,B))]=checkpath(r,r['p'])
    assert len(seen)==117
    for pin,det,B in seen:
        if pin in (-1,4)and len(B)==2:assert (pin,det,B[1:])in seen
    return dict(direct=len(done),joint=ext,raw_rays=sorted(native),pinch_count=counters,extras=extra,direct_scales=signs)

def cuts():
    T=pc.polynomial()
    assert T==pc.numerator()
    assert set(T)=={(c,j)for c in pc.colors for j in(0,1)}
    out=[]
    for (c,j),A in sorted(T.items()):
        C,W,B=pc.division(c,j)
        assert set((sum(e[:3]),sum(e[3:6]))for e,v in B.terms())=={(j+3,2-j)}
        assert all(not any(e[6:19])for e,v in B.terms())
        assert all(e[2]==0 for e,v in B.terms())
        out.append(dict(color=c,j=j,terms=len(A),remainder=len(B),tail=len(W),pinches=list(map(len,C))))
    return out
def checksource():
    import sympy as s
    import v20jpent_boxinput as T
    p,q,f,x,y,r,b,v=T.p,T.q,T.f,T.x,T.y,T.r,T.b,T.v
    G=T.G.subs({x:1-v,q:1-p-f,y:v-r})
    M=s.Matrix([[0,0,p,1],[0,0,0,f],[p,0,0,0],[1,f,0,0]])
    J=s.Matrix([[1,1,1,1],[1,v,r,0]])
    out=[]
    for d in (0,1,2):
        X=r if d==1 else p
        B,Z=T.source(d)
        W=s.Matrix(4,4,lambda i,j:Z[i].diff(T.al[j]))
        tr=0 if d==1 else -1
        R=s.expand((G*tr+sum(W)-B*(1+v+r))/4)
        for i in range(4):W[i,i]=R+B*J[1,i]-sum(W[:,i])
        A=W.T*M+M*W+G*X*M.diff(X)
        assert not any(map(s.expand,A))
        H=J*W+G*X*J.diff(X)
        sigma=H[1,0]
        assert not any(map(s.expand,H-s.Matrix([[R,B],[0,sigma]])*J))
        k=(1-2*b)*R-sigma+tr*G
        dh=(s.Rational(1,2)-b)*X*G.diff(X)+(b-1)*G
        assert not s.expand(dh-k)
        for h,Y in enumerate((*Z,B)):
            P=s.Poly(Y,p,f)
            assert P.total_degree()<=2 and P.degree(p)<=2
            out.append([d,h,P.total_degree(),P.degree(p)])
    return out
def main():
    guard(840)
    t=checkgeo();print(t['direct'],len(t['joint']),len(t['raw_rays']),t['pinch_count'],flush=True)
    t['differential_identities']=checksource()
    t['cut_degrees']=cuts()
    t['sources']={k:sha256((results/f'v20rmvglobal_{k}.json').read_bytes()).hexdigest()
                  for k in ('short','descent','alternates','triangle','pinches','euler','weight')}
    save('mzv',t)
    print('verified',len(t['cut_degrees']),len(t['differential_identities']))
if __name__=='__main__':main()
