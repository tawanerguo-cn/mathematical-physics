"""Energy derivative for I=(13,15), p=012, J=6 after reflecting spectators."""
from collections import defaultdict
from math import prod
import json
import sympy as sy
from flint import fmpq_poly as Poly,fmpq_series as Rat
from v20rfthirteen import cases,degree,solve,valdict,results,emit
from v20rfthirteen_tri import angular,records,project_ang,v_terms,system,reduce_v,compact_first,compact_last,contract,periods_for
from v20rfthirteen_triple import solve as solve_triple

def reflect(x,d):
    return (*x[:2],x[3],x[2]),(d[1],d[0],d[3],d[2],d[4])
def lower(key,raw):
    I,p,J=key
    assert key==((13,15),(0,1,2),(6,))
    poles=tuple(sorted({2+X[1]+X[2]for t in raw.values()for j,X,D,w,idx in t}))
    assert min(poles)>0
    out=defaultdict(lambda:defaultdict(Poly))
    for c,t in raw.items():
        for j,X,D,w,idx in t:
            H=5-degree(I,J,X)
            x,d=reflect(X,D)
            k=2+x[1]+x[3]
            z=prod([Poly([j0,4])for j0 in poles if j0!=k],start=Poly([0]*j+[w]))
            out['triple'][c,x,d,idx]+=z*Poly([H,8])
            for i,branch,sign in ((0,'triangle',-1),(3,'forest',1)):
                a,b=(0,2)if i==0 else (1,3)
                y=tuple(r+int(m in (a,b))for m,r in enumerate(x))
                u=tuple(r+int(m==i) for m,r in enumerate(d))
                y,u=reflect(y,u)
                out[branch][c,y,u,idx]+=z*sign
    T={}
    keys={'triple':(I,(0,1,3),()),'triangle':((13,15,15),(0,2),J),'forest':((13,15,15),(0,1),J)}
    for name,group in out.items():
        data=defaultdict(list)
        for (c,x,d,idx),w in group.items():
            for j,z in enumerate(w.coeffs()):
                if z:data[c].append((j,x,d,z,idx))
        T[name]=(keys[name],data)
    return T,prod([Rat([j,4])for j in poles])
def merged_triangle(key,raw):
    V,P,R,A=system(6)
    G=angular(records(key,raw))
    # The sum 1/(S Q^2) + 1/(S^2 Q) gives one additional factor 1+u.
    T={((c,m+1,*K),*k):w for ((c,m,*K),*k),w in G.items()}
    X=reduce_v(v_terms(project_ang(T),6,1),V)
    end=compact_last(compact_first(X,R),A)
    assert all(v.prec>=7 for v in end.values())
    tab=[[c,i,j,[str(v[l])for l in range(7)]]for (c,i,j),v in sorted(end.items())]
    vals=contract(periods_for(6),tab)
    return dict(method='triangle Euler',energy_v2=True,b={str(c):valdict({k-6:sy.expand(z)for k,z in enumerate(row)})for c,row in vals.items()})
def run():
    target=results/'v20rfthirteen_rows.json'
    store=results/'v20rfthirteen_parts_87.json'
    rows=json.loads(target.read_text('utf8'))
    if '87'in rows:return
    key,data=next(a for i,a in enumerate(cases())if i==87)
    parts,den=lower(key,data)
    saved=json.loads(store.read_text('utf8'))if store.exists()else {}
    for name,f in [('triangle',merged_triangle),('forest',lambda k,t:solve(k,t,show=True)),('triple',lambda k,t:solve_triple(k,t,show=True))]:
        if name not in saved:
            print(name,flush=True)
            saved[name]=f(*parts[name])
            emit(store,saved)
    inv=1/den
    b={}
    for c in data:
        z=defaultdict(int)
        for v in saved.values():
            for j,t in v['b'].get(str(c),{}).items():z[int(j)]+=sy.sympify(t)
        b[str(c)]=valdict({j:sy.expand(sum(sy.Rational(str(inv[j-k]))*v for k,v in z.items()if k<=j))for j in range(-7,1)})
    rows['87']=dict(I=key[0],p=key[1],J=key[2],count={c:len(t)for c,t in data.items()},
                    method='energy',table=store.name,id=next(iter(data.values()))[0][-1],b=b)
    emit(target,rows)
if __name__=='__main__':run()
