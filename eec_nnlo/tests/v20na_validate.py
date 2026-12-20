from v20na_psdiag import *
mp.dps=55
P=node(.5,.4,.3,.5,.3,.4)
X,A,B,s,v,C,F=P
eps=.03
z,m=numeric(P,mp.mpf(eps))
H=np.array([[0,A*v/2,C*v/2],[A*v/2,s*v,0],[C*v/2,0,-s*v]])
O=np.array([X,B,F])/2
T=np.linalg.cholesky(O[:,None]*O[None,:]-H)
n=85
r,w=np.polynomial.legendre.leggauss(n)
c=np.pi*(np.arange(2*n)+.5)/n
p=np.sqrt(1-r[:,None]**2)
arr=np.broadcast_arrays(r[:,None],p*np.cos(c),p*np.sin(c))
x,y,G=(O[:,None]+T@np.array(arr).reshape(3,-1))
L=[x+eps*X,y,y+s,B+s-y,A+s+y,A+s+x+y,y+G+eps*(B+F),G]
errs=[]
for (ds,ps),Y in m.items():
    a=prod(L[i]for i in ps)/prod(L[i]for i in ds)
    goal=np.sum(w[:,None]*a.reshape(n,2*n))/(4*n)if ds or ps else 1
    err=abs(float(Y)-goal)/(1+abs(goal))
    errs.append(err)

import json
assert max(errs)<1.e-10
d=dict(regulator=eps,moments=len(errs),max_moment_error=max(errs))
d['exact_split']=[ident(g)for g in [[1,4,2,7,3,10,5,6,2,3],[3,7,1,14,13,24,1,9,-4,1]]]
d['checks']=[]
for z,u,h,t,l,c in [(.5,.4,.3,.5,.3,.4),(.25,.38,.06,.7,.071,-.35),(.75,.62,.08,.35,.25,.17)]:
    P=node(z,u,h,t,l,c)
    values=[]
    for g in [0,mp.mpf('1e-25')]:
        a0,_=numeric(P,g);a1,_=numeric((*P[:5],-P[5],-P[6]),g)
        values.append(sum(a0.values())+sum(v for k,v in a1.items()if k[0]))
    test=float(sphere(*P));ref=float(values[0])
    err=abs(test-ref)/(1+abs(ref));reg=float(abs(values[0]-values[1])/(1+abs(values[0])))
    print(z,ref,test,err,reg,flush=True)
    assert err<1.e-8 and reg<1.e-13
    d['checks'].append(dict(z=z,fields=list(P),mp=ref,compiled=test,scaled=err,regulated_delta=reg))
d['soft_tests']=[]
from v20na_pssum import angular,sampled
for p in [(.5,.4,.3,.5),(.25,.31,.3,.5),(.75,.62,.17,.62)]:
    rule=angular(24,1)
    val=rings(*p,2.e-9,quad=True,rule=rule)
    ref=sampled(*p,rule)
    dev=float(abs(val-ref)/(1+abs(ref)))
    assert dev<2.e-5
    d['soft_tests'].append(dict(args=list(p),direct=float(val),soft=float(ref),scaled=dev))
(ROOT/'results/v20na_pscheck.json').write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
