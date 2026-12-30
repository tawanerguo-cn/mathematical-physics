"""Direct q g Q Qbar jet: two primary legs or two secondary legs measured."""
import sympy as s
from collections import defaultdict
from functools import lru_cache
import json
from v20endface_primary import M,H,e,x,y,U,V,W,S,t,ROOT,angular_terms,evaluate
from v20endface_phi import angular,energy,tensor,canonical,moment
from v20end_barnes import truncate
from v20endface_ss import trunc

@lru_cache(None)
def trace():
    return list(angular_terms())

def rows(scheme):
    # (i,j,m) are powers of x,y,t. Polynomial QCD traces have only t,y poles.
    h=H+1-3*e
    for mode,input in enumerate(trace()):
        if scheme=='PP' and mode:continue
        if scheme=='PP':
            h=H
            spin=(M-1)/M
        else:
            b=1/(2*h+1)
            d=(1-b)/(2*H)
            spin=(d-b if mode else 1-d)
        for (a,z,c,k),val in input.items():
            num,den=s.fraction(val)
            order=s.degree(den,x)
            J=s.degree(s.cancel(den/(1-x-y)**order),y)
            co=s.cancel(den/y**J/(1-x-y)**order)
            assert not co.has(x,y)
            A=a+(3*e if scheme=='PP' else 0)
            B=s.Integer(z)
            C=c+(3*e if scheme=='SS' else 0)
            pp=s.Integer(scheme=='PP')
            X=H+(1-3*e)*pp
            for (i,j),w in s.Poly(num,x,y).terms():
                P=j-J+X
                Q=2*H-order+C+2*(1-3*e)*(1-pp)
                L=i+X
                R=L+Q+B
                T=L+P+A
                D=L+Q+A
                coeff=spin*w/(co*H)
                g=[H+A,H+C,2*H+B+C,h,h]
                d=[H,H,2*H+C,k,2*h]
                yield (P,Q,L,R,T,D,A,B,C),(coeff,g,d)

def integer(a):
    return int(s.expand(a).subs(e,0))

def validate(scheme):
    diag=defaultdict(int)
    for data,row in rows(scheme):
        P,Q,L,R,T,D,A,B,C=data
        assert min(integer(P),integer(Q))>=0 and max(integer(P),integer(Q))>0
        assert integer(L)>0 and integer(L+2*H+C+A+B)>0
        assert integer(R)>=0 and integer(T)>=0
        g=s.expand(evaluate([(row[0],row[1]+[R,T],row[2]+[R+T])],1))
        leading=min((j for j in range(-7,2) if g.coeff(e,j)),default=2)
        diag[leading]+=1
    print(scheme,diag,flush=True)

def raw(scheme):
    bulk=defaultdict(list)
    edge=[]
    for data,(c,num,den) in rows(scheme):
        P,Q,L,R,T,D,A,B,C=data
        if integer(P)==0:
            edge.append((c/P,num+[Q-P,T],den+[Q-P+T]))
        if integer(Q)==0:
            edge.append((c/Q,num+[P-Q,R],den+[P-Q+R]))
        key=tuple(map(integer,(Q-1,L-1,-A,-B,2*H+C,D,R,R+T)))
        bulk[key].append((c,num+[R,T],den+[R+T]))
    return bulk,edge

def calculate(scheme):
    sums=defaultdict(int)
    bulk,edge=raw(scheme)
    addback=evaluate(edge,1)
    print(scheme,'edge',addback,len(bulk),'groups',flush=True)
    for g,((r,q,i,j,k,a,b,c),vals) in enumerate(bulk.items()):
        base=tensor(angular(scheme,i,j,k),energy(scheme,a,b,c))
        low=min(t[0] for t in base)
        pre=evaluate(vals,1-low)
        pref={l:pre.coeff(e,l) for l in range(-5,2-low) if pre.coeff(e,l)}
        for (n,m,w,t),v in base.items():
            for l,p in pref.items():
                if n+l<=1:sums[n+l,m+r,w+q,t]+=p*v
        if (g+1)%8==0:print(scheme,g+1,flush=True)
    zz=canonical(sums)
    print(scheme,'weights',min(l for l,i,j,k in zz),len(zz),flush=True)
    U=defaultdict(int)
    for (l,r,w,a),v in zz.items():
        for m in range(2-l):U[l+m]+=v*moment(scheme,r,w,m)[a]
    finite=s.expand(sum(t*e**n for n,t in U.items()))
    return {'edge':addback,'finite':finite,'value':s.expand(finite+addback)}

if __name__=='__main__':
    out={}
    for scheme in ('PP','SS'):
        validate(scheme)
        out[scheme]=calculate(scheme)
        print(scheme,out[scheme]['value'],flush=True)
        (ROOT/'results/v20endface_pp.json').write_text(json.dumps(out,indent=2,default=str)+'\n',encoding='utf-8')
