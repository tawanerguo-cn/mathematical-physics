"""At m=0 prove the rational factors of each of the five radial
projections. This test keeps b as an indeterminate; no expansion is used."""
from v20fourw_reduce import Rat,ring,Q,X,Y,g,A,B,m,b,load,root,basis,json
from v20four_reduction import H,Hx,Hy,Hxb
from functools import lru_cache
import time

def specialize(r):
    if not r:return Rat(0)
    W=list(ring.gens());W[2]=W[0]+W[1]-1
    r=r.reduce()
    d=r.den.compose(*W)
    assert d
    return Rat(r.num.compose(*W),d).reduce()
def zero(r):
    if not r:return True
    return not specialize(r)
def expected():
    # T_g times F times the parent color, before the marked edge.
    h=1+b
    Iq=2*(1+2*b)-2*b+b*h/2
    Qx=2*(1+3*b)-2*b+b*h*h/(2+3*b)
    Qy=(1+3*b)-2*b+b*h*(1+2*b)/(2+3*b)
    Ig=2*(1+2*b)-2*b+b*h/(2*(1+2*h))
    Gx=3*(1+3*b)/2-2*b+b*h*(1+2*b)/((2+3*b)*(3+3*b))
    If=b*(1-1/(1+2*h))
    Fx=b-2*b*(1+2*b)/((2+3*b)*(3+3*b))
    colg,colm,colu,softg,softu0,softu1=[[Rat(0)for _ in basis]for _ in range(6)]
    hard=[g,A,B]
    for a in range(3):
        e=hard[a];f,r=[s for j,s in enumerate(hard)if j!=a]
        T=h*(2*e+h*(f*f+r*r)+2*b*f*r)/(f*r)
        cas=[(2,-1)if j==a else(0,1)for j in range(3)]
        for i,u in enumerate(cas[0]):
            if a:colg[i]+=T*u*Iq
            else:
                colg[i+1]+=T*u*Ig
                colg[i+3]+=T*u*If
            for l,v in enumerate(cas[0]):softg[i+l]+=T*u*v
            softg[i+1]-=T*u
            for l,v in enumerate(cas[1]):softu0[i+l]+=T*u*v
            softu1[i+1]+=T*u
        if a:colm[1]+=T*Iq
        else:
            colm[2]+=T*Ig;colm[3]+=2*T*If;colm[4]-=T*If
        for i,u in enumerate(cas[1]):
            if a:
                colu[i]+=T*u*Qx
                colu[i+1]+=T*u*(Qy-Qx)/2
            else:
                colu[i+1]+=T*u*Gx
                colu[i+3]+=T*u*Fx
    return colg,colm,colu,softg,softu0,softu1

def check():
    st=time.time()
    data=load()
    colg,colm,colu,softg,softu0,softu1=expected()
    L=1+2*b
    raw=[1,0,2*L/(A*B),(L-(A+B)*H)/(g*A),(L-(A+B)*H)/(g*B),
          (L+(A+B)*H)/A,(L+(A+B)*H)/B,H]
    vals={f'B{i}':s for i,s in enumerate(raw)}
    U=(1+3*b)/2
    # Divide out N(b). Hx = b <x^b / H> / N(b), Hy likewise for Hbar.
    marked={'N':1,'I6_0':U/B,'I10_0':2*U/B,'I6_2':-3*U/B,
        'I10_1':3*U/B,'I7_0':Hx,'I11_0':Hy,'I7_1':(U-(A+B)*Hx)/g,
        'I11_1':U+(A+B)*Hy,'I11_2':-(2*U-(A+B)*Hy)/g,'I7_2':-2*U-(A+B)*Hx,
        'P6_7':(U-(A+B)*Hx)/(B*g),'P10_11':(2*U-(A+B)*Hy)/(B*g)}
    out=[]
    for c in range(6):
        G,M,R=(data[j][c]for j in (0,5,1))
        def limit(row,refs):
            return sum(specialize(m*e)*v for h,e in row.items()if (v:=refs.get(h)) is not None)
        def at(row,h):return specialize(row.get(h,Rat(0)))
        def co(h):return specialize(m*R.get(h,Rat(0)))
        w=[limit(G,vals)-colg[c],limit(M,vals)-colm[c],
           2*limit(R,marked)-colu[c],at(G,'B1')/g-softg[c],at(M,'B1'),
           -2*at(R,'I10_2')*A/g-softu0[c],2*at(R,'I6_1')*A/g-softu1[c],
           co('I6_0')-co('I6_2')+co('P6_7')/g+co('P6_11')]
        checks=list(map(zero,w))
        print(c,checks,round(time.time()-st,1),flush=True)
        if not all(checks):
            for i,t in enumerate(w):
                if not checks[i]:
                    r=specialize(t)
                    print('error',i,len(r.num),str(r.num)[:260],r.den.factor(),flush=True)
        out.append(checks)
    assert all(all(row)for row in out)
    return dict(columns=basis,identities=['colg','colm','colu','softg','softm_zero',
        'softu_at_1','softu_at_0','softu_single_zero'],checks=out)
if __name__=='__main__':
    (root/'results/v20fourw_boundary.json').write_text(json.dumps(check(),indent=1)+'\n',encoding='utf-8')
