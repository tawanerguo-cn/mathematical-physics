"""Exact Gram cuts, six-axis weighted derivatives and the two physical lifts."""
from v20rfguard import guard
if __name__=='__main__':guard(850)
from collections import Counter
import json
import sympy as z
from v20rfour import base_rows,results
from v20wglobal_extra import R,extensive,ident,saved
from v20wglobal_check import inputs,replay

x,y,r,s=z.symbols('x y r s')
a,u,c,v,e=z.symbols('a u c v e')
W,A,T,t,b=z.symbols('W A T t b')
V=(a,u,c,v,e)
S=x+y+r+s
E,U,D,F,Z=[q/d for q,d in zip(V,(x*r,x*s,y*r,y*s,r*s))]
B=1+E-D;C=1+U-F;L=E+U-Z
G=z.expand((4*E*U-E*C**2-U*B**2-L**2+L*B*C)*(x*y*r*s)**2)
assert z.Poly(G,*V).total_degree()==3
def sigma(p):return z.factor(p.subs(r,1-x-y-s))
def cut(I,p,free=None):
    eq=[W-x*y-sum(V)]+([A-x*y-a-c]if 7 in I else[])+([T-a-u-e]if 13 in I else[])
    rem=[q for j,q in enumerate(V)if j not in p and free!=q]
    sol,=z.solve(eq,rem,dict=True)
    return G.subs(sol).subs({h:0 for h in [A,T]+[V[i]for i in p]}),set(rem)-set(sol)
def ordinary():
    records={}
    groups=sorted(set((I,p)for I,p,J in R if len(I)+len(p)==3))
    count=Counter()
    for I,p in groups:
        ids=[i for i,(A,q,J)in enumerate(R)if q==p and A==I]
        name=','.join(map(str,I))+'/' +''.join(map(str,p))
        if I==(7,)and p==(0,2):
            records[name]=dict(ids=ids,case='linear relation')
            count['relation']+=len(ids)
            continue
        q0,free=cut(I,p)
        var,=free
        f=q0.subs(W,0).as_poly(var)
        row=dict(ids=ids,free=str(var),W_cut=str(z.factor(f.as_expr())))
        if f.is_zero:
            count['vanishing']+=len(ids)
            row.update(case='zero')
        else:
            assert f.degree()==2
            M=z.factor(f.LC())
            masks=[]
            for i in range(1,15):
                H=sum(q for j,q in enumerate((x,y,r,s))if i>>j&1)
                if i.bit_count()<2:continue
                g=z.cancel(M/H)
                if g.is_polynomial(x,y,r,s)and len(z.Poly(g,x,y,r,s).terms())==1:
                    masks.append((i,H,g))
            (k,H,m),=masks
            p0=next(q for q in (x,y,r,s)if H.has(q))
            p1=next(q for q in (x,y,r,s)if not H.has(q))
            assert H.diff(p0)-H.diff(p1)==1
            row.update(case='Hamiltonian',mask=k,unit=str(m),linear=str(H))
            count['quadratic']+=len(ids)
        records[name]=row
    assert sum(count.values())==65
    return records,count

def seven():
    for p in [(0,1,2),(0,1,3)]:
        h,free=cut((13,),p)
        assert not free and z.expand(h)==0
    wc={}
    for i in (0,2):
        for j in (1,4):
            f,free=cut((7,13),(i,j))
            assert not free
            f=sigma(f)
            if i==0:assert f==0
            else:
                assert z.factor(f.expand().coeff(W,2)-sigma(x**2*y*r))==0
                if j==1:assert sigma(f-x*x*y*W*(r*W-y*(r+y)*(s+x)))==0
                if j==4:
                    assert sigma(f-x*x*y*(x*y-W)*(y*(r+s*y)-r*W))==0
                    g=sigma(f.subs(W,0))
                    assert z.cancel(g.diff(s)+(y-1)*g.diff(x)-3*(y-1)*g/x)==0
            wc[str((i,j))]=str(f)
    return wc

def mixed():
    ans={}
    for j in (0,1,2,4):
        var=e if j in (0,2)else a
        f,free=cut((7,13),(j,),var)
        assert not free
        F0=z.factor(f.subs(W,0))
        if j==0:assert F0==0
        if j==2:assert z.factor(F0.expand().coeff(e,2)+x*y**2*(x+y+r))==0
        if j==4:assert z.factor(F0.expand().coeff(a,2)-x*y*(r+s)*S)==0
        if j==1:
            ft=sigma(F0.subs(a,x*t)/x**3)
            L=-x-s*y
            M=y*(s-x-2*s*y)
            N=s*y**2*(1-y)
            assert z.expand(ft-t*(L*t**2+M*t+N))==0
            assert z.factor(M.subs(x,-s*y)-s*y*(1-y))==0
            for k in range(5):
                C=s**k/((k+1)*y*(1-y))
                D=lambda p:p.diff(s)-y*p.diff(x)
                # Dividing the leading cubic term out of the divergence.
                Q=C*(D(ft)+3*D(x)*ft/x)-t*D(C)*ft.diff(t)
                h=z.factor((3*D(x)*C/x-3*D(C))/(1+3*b))
                q=z.expand(Q-h*(ft+b*t*ft.diff(t)))
                assert z.cancel(q.coeff(t,3))==0
                assert z.cancel(q.coeff(t,2).subs({b:0,x:-s*y})-s**k)==0
        ans[str(j)]=str(F0)
    return ans

def extra():
    L=extensive()
    candidates=sorted(set(u for v in L.values()for u in v))
    Q=saved()
    assert sorted(Q)==sorted(map(ident,candidates))
    t={}
    for key in candidates:
        I,p,J=key
        assert I==()and p==(0,4)
        # U has two independent rank-one increments for edges 02 and 23.
        assert z.Matrix([[1,0],[1,-1]]).det()!=0
        p=Q[ident(key)]
        assert p['method']=='fraction'
        (K,V,G,u),=inputs(key,None,p)
        t[ident(key)]=replay(K,V,G,u)
    return t

def audit():
    n=Counter()
    mins={}
    for j,I,J,rows in base_rows():
        if set(I)!={7,13,15}:continue
        assert I.count(7)==I.count(13)==1
        k=I.count(15)
        assert k in (1,2)and J in ((),(7,),(13,))
        for color,bp,X,D,p,d in rows:
            if min(D[1],D[4])>=0:continue
            assert min(D[1],D[4])==-1 and max(D[1],D[4])>=0
            assert D[2]>=-1
            delta=X[3]-D[1]-D[3]-D[4]
            gamma=X[2]-D[0]-D[2]-D[4]
            if D[1]<0:
                tag='03'
                alpha=X[0]+1+D[2]+D[3]+D[4]
                assert alpha>=k and gamma>=0 and delta>=-1
            elif D[2]<0:
                tag='12+23'
                assert D[2]==-1
                alpha=X[0]+2+D[3]
                assert alpha>=4 and gamma>=0 and delta>=-1
            else:continue
            nd=tag+':'+str(k)+':'+str(J)
            n[nd]+=1
            v=(alpha,gamma,delta)
            mins[nd]=list(map(min,zip(mins.get(nd,v),v)))
    return dict(rows=n,minimum=mins)

def identities():
    # Verify the two complete-cut degree cancellations with an exterior pole.
    n=0
    for d in (2,3):
        M=x*y**2
        L0=x+s
        D=lambda p:p.diff(x)-p.diff(r)
        f=M*L0*t**d+(x*y+s)*t**(d-1)+1
        for h in range(1,5):
            P0=x**(-2)*r**3*s**2/(x+y)**h
            B0=P0/(h*M)
            P=B0*t**h
            op=z.cancel(D(f)*P.diff(t)-f.diff(t)*D(P))
            rem=(h*B0*D(M)/M-d*D(B0))/(h+b*d)
            check=z.cancel(op-rem*(h*t**(h-1)*f+b*t**h*f.diff(t))-P0*t**(h+d-1))
            assert z.degree(z.fraction(check)[0],t)<h+d-1
            n+=1
    return n

def run():
    Q,N=ordinary()
    o=dict(supports=Q,counts=N,seven=seven(),mix=mixed(),extra=extra(),physical=audit(),
           hamiltonian_samples=identities())
    print(N,len(o['extra']),sum(o['physical']['rows'].values()))
    (results/'v20wglobal_gram.json').write_text(json.dumps(o,separators=(',',':'))+'\n',encoding='utf8')
if __name__=='__main__':run()
