"""All-order b-form angular equation. The t alphabet is extracted over
Q(k,z), including marked (r=2) and unmarked (r=1) spheres."""
from v20four_gpl import t,x,y,z,k,g,q,m,X,Y,Z,Rat,Q,b,J,v,description,split,variable,root,degree,linear,root_t
from v20four_reduction import lift
from v20four_k import accum,parse
from functools import lru_cache
from collections import defaultdict,Counter
from math import prod
import time,gzip,json

axis=0
def der(p):
    if not p:return Rat(0)
    return Rat(p.num.derivative(axis)*p.den-p.num*p.den.derivative(axis),p.den**2).reduce()
def logd(p):
    return (der(p)/p).reduce()
A=(x-g).reduce();V=(y-g).reduce()
a=[None,Rat(0),Rat(1),(-g/A).reduce(),(-y/A).reduce(),(x/A).reduce(),(1+y/A).reduce()]
d=(4*V**2*Z*(1-Z)).reduce()
I={6:[0,1,2,3,6],10:[0,1,2,4,5],7:[0,1,2,3,4],11:[0,1,2,5,6]}
C0=(g+V*Z).reduce();E=(x+V*(1-Z)).reduce()
CE={6:(V*Z,V*(1-Z)),10:(V*(1-Z),V*Z),7:(C0,E),11:(E,C0)}
Linf=(t*(1-q)).reduce()
def state(i,j):return f'Y{i}_{j}'
@lru_cache(None)
def norm(i,j):
    if j==0:return V if i in (6,10)else Linf
    if j in (1,2):return CE[i][j-1].reduce()
    # The sign is fixed so that at t=1 L_a=C(a). For H the line
    # agrees with v or -vbar at a shifted pole, and conversely for Hbar.
    u,v=(r.reduce()for r in CE[i])
    c=(u+a[j]*(v-u)).reduce()
    sq=(c**2-d*a[j]*(1-a[j])).reduce()
    h=Z if j in (3,6)else 1-Z
    l=(V*(a[j]-h)).reduce()
    if i in (10,11):l=-l
    assert not (l**2-sq).reduce()
    return l

def equation(i,j,r):
    C,E=(h.reduce()for h in CE[i])
    L=norm(i,j)
    A0=a[j]
    q2=norm(i,0)**2
    q0=C**2
    q1=(2*C*(E-C)-d).reduce()
    if i in (6,10):
        w=Z if i==6 else (1-Z).reduce()
        v=Rat(0)if not j else logd((A0-w).reduce())
        c=(der(w)-v*w).reduce()
        u=Rat(0)
        lam=(logd(q2)+2*v).reduce()
    else:
        w=(-q1/(2*q2)).reduce()
        v=logd((-g*d/(q2**2)).reduce())/2
        c=(der(w)-v*w).reduce()
        h=(der(A0)-c-v*A0)/(L**2) if j else Rat(0)
        h=h.reduce()
        lam=(logd(q2)+2*v+h*q1).reduce()
        c=(c+h*q0).reduce();v=(v+h*q1).reduce();u=(h*q2).reduce()
    w=(c+v+u).reduce()
    if j:
        assert not (der(A0)-c-v*A0-u*A0**2).reduce()
    # Remove the diagonal b^0 scaling of the simple denominator.
    # V_field=c+v xi+u xi^2. lambda=lambda0+2u xi.
    row={}
    if not j:
        accum(row,state(i,0),lam-logd(d)+(r-1)*v)
        accum(row,state(i,1),(r-1)*c*L/C)
        accum(row,'U1',c*L/C)
        accum(row,'U2',w*L/E)
    else:
        s=lam-logd(d)+(r-1)*v+(r+1)*u*A0
        if j!=1:
            s+=(r-1)*c/A0
            accum(row,state(i,1),-(r-1)*c*L/(A0*C))
            accum(row,'U'+str(j),c*L/(A0*C))
            accum(row,'U1',-c*L/(A0*C))
        if j!=2:
            accum(row,'U'+str(j),w*L/((A0-1)*E))
            accum(row,'U2',-w*L/((A0-1)*E))
        accum(row,state(i,0),(r+1)*u*L/norm(i,0))
        accum(row,state(i,j),s)
    return {k:v.reduce()for k,v in row.items()if v}

def table(r):
    rows={'U1':{},'U2':{}}
    for j in range(3,7):
        h=logd(a[j]);g=logd(a[j]-1)
        rows[f'U{j}']={f'U{j}':r*h+g,'U1':-r*h,'U2':-g}
    for i,idx in I.items():
        for j in idx:rows[state(i,j)]=equation(i,j,r)
    return rows

def dlog(r):
    out={}
    for p,n,v in split(r.reduce()):
        assert p is not None and n==1,(p,n,description(r))
        assert v.den.is_constant()and v.num.is_constant(),(description(v),description(r))
        out[description(p)]=str(v.num.leading_coefficient()/v.den.leading_coefficient())
    return out
def save():
    record={};alphabet=set()
    for r in (1,2):
        rows=table(r)
        result={}
        for k,row in rows.items():
            result[k]={}
            for j,R in row.items():
                q=dlog(R)
                alphabet.update(q)
                result[k][j]=q
        record[str(r)]=result
        print(r,len(rows),sum(len(q)for row in result.values()for q in row.values()),flush=True)
    record['letters']=sorted(alphabet)
    print('letters',record['letters'],flush=True)
    (root/'results/v20fourw_de.json').write_text(json.dumps(record,indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':save()
