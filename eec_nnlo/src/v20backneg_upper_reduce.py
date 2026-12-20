"""Chi=-1 measured-soft overlaps. Integrate A,B and, for one remaining vertex, D,E."""
from v20backneg_upper import *
if __name__=='__main__':install(865)
from v20rvjet_rat import R,poch,put,b,gamma
from math import factorial
from flint import fmpq_poly as P
def verify_support(M,v,e):
    # Use r=(1-Y)t/(1-X). Each pair carries the displayed monomial at order 3.
    assert set(e)<={3,5,6,7,9,10,11,13,14,15}
    labels={3:(1,'D'),5:(1,'Y'),6:(1,'r'),9:(2,'w'),10:(0,'D'),12:(0,'Y'),
            7:(1,'P'),11:(0,'D'),13:(0,'Y'),14:(0,'1'),15:(0,'1')}
    p,s,q=v.count(2),v.count(0),v.count(1)
    assert v==[2]*p+[0]*s+[1]*q
    f={(i,j):labels[k][1]for i,j in combinations(range(len(M)),2)
       if (k:=M[i]^M[j])in labels and labels[k][0]+v[i]+v[j]==3}
    z=len(M)-1
    raw={(0,p):'r',(0,z):'1',(p,z):'w'}
    if q==2:raw[0,z-1]='1'
    if s==2:raw[0,p+1]='P'
    if p==2:
        raw[1,z]=f[1,z]
        if q==2 or s==2:raw[1,z-1]=f[1,z]
    assert f==raw,(M,v,f,raw)
def weights(orient=None):
    rays=json.loads((results/'v20backr1s_chi.json').read_text())['rows']
    for i,c,j,F,M,e,v,dm,T in load():
        s=rays[j][2]
        if orient is not None and s[orient]!=-1:continue
        N=len(M);L=N-2
        assert F==3
        rev=v[0]==1
        if rev:M=M[::-1];v=v[::-1]
        assert v[0]==2 and v[-1]==1
        verify_support(M,v,e)
        p=v.count(2);q=v.count(1);s=v.count(0)
        assert s in (1,2)and p in (1,2)and q in (1,2)
        assert not(s==2 and q==2)
        ym=False
        if p==2:
            # The coefficient of beta_B times all its partners equals Y or 1-Y.
            k=M[1]^M[-1]
            assert k in (10,11,12,13)
            ym=k in (12,13)
        z=-e.count(7)
        for nu,h,y,t,x in T:
            if rev:nu=nu[::-1]
            a=nu[0]+1;d=nu[-1]+1
            m=nu[1]+1 if p==2 else 0
            o=nu[-2]+1 if q==2 else 0
            u=nu[p]+1;w=nu[p+1]+1 if s==2 else 0
            k=a+m-L
            # C=1-X, D is the right beta. w=rY/(1-Y) in the text.
            C=poch(L-dm,-1)/poch(L,-1)*poch(-k,-1)*factorial(a-1)
            if m:C*=factorial(m-1)
            C*=b**t*Q(x)
            rk=h-e.count(6)-e.count(9)+k
            yy=y-e.count(5)-e.count(9)-e.count(13)+k-(m if ym else 0)
            dd=1-e.count(3)-e.count(6)-e.count(10)-e.count(11)-rk-(0 if ym else m)
            if w:
                # (1-X)^b D^b r^b [Y/(1-Y)]^b
                yield c,1,(rk,yy,dd,z,w-1,u+k-1,d+k-1,-a,-m),C
            else:
                # Set D+E=Z and integrate D/Z, followed by Z.
                V=d+k
                if o:C*=factorial(o-1)*poch(V,1)/poch(V+o,1)
                H=V+o-m
                C*=poch(H,1)*poch(a-H,-1)/factorial(a-1)
                yield c,0,(rk+H-a,yy,dd,z),C
def group(orient=None):
    out={}
    for c,f,key,p in weights(orient):put(out,(c,f,key),p)
    return {k:v for k,v in out.items()if v}
def residues(orient=None):
    t=group(orient)
    for f in (0,1):
        for c in range(7):
            D={key:q for (a,j,key),q in t.items()if j==f and c==a}
            if not D:continue
            C=Ctx.get(('b','r','y','x','d'))
            B,R,Y,X,W=C.gens()
            gens=(R,Y,1-Y,1+R,X,1-X,W,R+X+W,X+W)
            den=P([1])
            for q in D.values():
                den*=q.v//q.v.gcd(den)
                den=den/den[den.degree()]
            common=list(map(min,zip(*D)))
            def cv(u):return C.from_dict({(i,0,0,0,0):q for i,q in enumerate(u.coeffs())if q})
            g=C.constant(0)
            for h,q in D.items():
                r=cv(q.u*(den//q.v))
                for x,k,l in zip(gens,h,common):r*=x**(k-l)
                g+=r
            if not g:continue
            for i,x in enumerate(gens[:len(common)]):
                while True:
                    p,q=divmod(g,x)
                    if q:break
                    g=p;common[i]+=1
            yield c,f,common,g,den
def audit():
    out=[]
    assert sum(1 for _ in load())==90
    # Symmetrize the measured pair 0<->1 and recoil pair 2<->3 before
    # introducing independent q_X,q_Y,q_t.  The Laurent coefficients reported
    # here are all sums over these images, including the single-face correction.
    for orient in (None,):
        for c,f,r,g,d in residues(orient):
            print(orient,c,f,r,len(g),d,set(j[1]for j in g.monoms()))
            assert f==1 and r[0]==-2 and not r[3] and not r[7] and not any(j[1]for j in g.monoms())
            out.append([orient,c,f,r,str(g),str(d)])
    phases=Counter((f,c)for c,f,key,p in weights())
    assert sum(phases.values())==5095 and [row[1]for row in out]==[1,2]
    data=dict(scope='Chi=-1 measured-soft regions at fixed r=t*(1-Y)/(1-X). '
                    'After exact summation, every nonzero expression has only a pure r^(-2) '
                    'times r^(b*q_t) on (0,infinity), hence scaleless. '
                    'Both measured orientations and both t endpoints are combined before regulating.',
              powers='r,Y,1-Y,1+r,x,1-x,d,r+x+d,x+d',
              fields='orientation (null=sum),color,two leading vertices,integer powers,numerator,denominator in b',
              terms=[[f,c,n]for (f,c),n in sorted(phases.items())],
              rows=out,additional_residue=0)
    (results/'v20backneg_upper_reduce.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':audit()

