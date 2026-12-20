"""Extend the primary-sector audit by the first azimuthal correction."""
from v20rvjet_pall import *

def blocks(T,N,order):
    lo,wl,out=combine(T,N,order)
    P,B,V,M,cones,slope=chart(N,order)
    C=P[0].context()
    zero=C.constant(0)
    *u,z=C.gens()
    t=u[2]
    v=u+[zero]
    p={}
    for m,Q0 in out.items():
        for j in range(3):
            p[m,j]=Q0.compose(*v)
            Q0=Q0.derivative('z')
        # p[m,2] already includes the factorial.
    h=Poly([0,1])
    ph=Poly([1,-1,1])
    for k,(i,j) in enumerate(pairs):
        th=Poly([int(lo[-1]),-3*int(order[0]not in(i,j))])
        a=Poly([int(wl[4])])
        b=Poly([int(wl[5]),1])
        parts={(0,0):[th*(th+h),1+h+2*th,Poly([1])],
               (1,0):[a*(1+h+2*th),2*a],
               (0,1):[b*(1+h+2*th),2*b],
               (1,1):[2*a*b],(2,0):[a*(a-1)],(0,2):[b*(b-1)]}
        for (df,dg),co in parts.items():
            w=wl.copy()
            w[4]-=df
            w[5]-=dg
            mult=t*P[4].derivative('z')**df*P[5].derivative('z')**dg
            for level in range(3):
                R=sum((p[m,J]*q for J,g in enumerate(co)for m in out if m<=level and (q:=(ph*g)[level-m])),zero)
                if R:yield k,level,w,lo,R*mult
def source(N,T):
    for order in perm:
        P,B,V,M,cones,slope=chart(N,order)
        for k,b,wl,lo,G in blocks(T,N,order):
            D=list(G.terms())
            i,j=pairs[k]
            terms=np.array([list(map(int,e)) for e,v in D])
            assert not any(terms[:,-1])
            w0=V@(lo[:-1]+B[i]+B[j])+M@wl
            L=terms[:,:-1]@V.T+w0
            S=slope-3*int(order[1]not in(i,j))*V[:,2]
            neg=L<=0
            used=np.flatnonzero(neg.sum(1)>=2+b)
            if not len(used):continue
            D=[D[g]for g in used]
            L=L[used];terms=terms[used];neg=neg[used]
            for q in cones:
                n=neg[:,q].sum(1)+1-b
                sel=np.flatnonzero(n>=3)
                if len(sel):yield order,b,D,terms,k,P,V,M,wl,lo,q,n,sel,L,S

def check(c,N=(0,1,3,7,15)):
    stamp=time.time()
    name=''.join(map(str,N))
    T=rows(c)[N]
    vals={}
    for tag,fn in [('derivative',source),('frozen',catalog)]:
        D,F=records(N,T,fn)
        vals[tag]=dict(four=quadrature({(a,b,0):v for (a,b),v in F.items()},18),three=[quadrature(D,n)for n in (15,23)])
        print(c,tag,vals[tag],time.time()-stamp,flush=True)
    fp=s.Rational(fetch('v20jric_audit4_fp')[c]['by_N'][name][3])
    vals['fp']=str(fp)
    ref=fetch('v20jpent_all48')['A3_RV_b'][c]
    vals['analytic']={j:str(16*s.sympify(ref[str(j)]))for j in (-4,-3)}
    vals['difference']={'four':vals['derivative']['four']+vals['frozen']['four']-float(s.sympify(vals['analytic'][-4])),
                        'three':[u+v+float(fp-s.sympify(vals['analytic'][-3]))for u,v in zip(vals['derivative']['three'],vals['frozen']['three'])]}
    print(c,vals['difference'],flush=True)
    return vals
if __name__=='__main__':
    for color in sys.argv[1:] or ('FFA','FAA'):
        Z=check(color)
        (results/('v20rvjet_angular_audit_'+color+'.json')).write_text(json.dumps(Z,indent=1)+'\n',encoding='utf8')

