"""Euler moments at a low contiguous index for endpoint continuation."""
from v20rb14_Douter import *
from v20rv_fuchs import blocks,stack
from v20rb9_fast import moment
from types import FunctionType

def first_low(F,a,D,N):
    # The low-index direction can meet zero-slope parameters at infinity.
    a=C(a)+C('1e-44')
    d=F.A.nrows()
    nr=next(iter(D.values())).nrows()
    I=eye(d);Z=Mat(nr,d)
    m=min(i for i,r,s in D)
    W=defaultdict(lambda:Mat(nr,d*2))
    T=defaultdict(lambda:defaultdict(lambda:Mat(nr,d)))
    for (i,r,s),v in D.items():T[i][r,s]+=v
    for k in range(max(T)-1,m-1,-1):
        A=F.A+(a+k)*I
        X=(A+F.B+I).inv().mid()
        for (r,s),v in T.pop(k+1).items():
            y=(v*X).mid()
            W[k+r,1,s]-=Mat([p+q for p,q in zip(y.tolist(),Z.tolist())])
            T[k][r,s]+=y*A
    for (r,s),v in T[m].items():
        W[m+r,0,s]+=Mat([p+q for p,q in zip(Z.tolist(),v.tolist())])
    z=F.euler(a+m,1,N).v
    G=Sys(blocks(F.A,0*I,I,-(a+m)*I),blocks(F.B,0*I,0*I,0*I),
          stack(F.v,Mat(z.tolist()[:d])))
    return G,dict(W)

def second_low(F,a,b,D,N):
    nr=next(iter(D.values())).nrows()
    I=eye(F.A.nrows())
    m=min(i for i,r,s in D)
    Z=lambda:Mat(nr,I.nrows())
    T=defaultdict(lambda:defaultdict(Z))
    for (i,r,s),v in D.items():
        assert not s
        T[i][i+r]+=v
    # Reduce S_k = x^k J_k to the lowest two indices. The exponent j
    # includes the x power in S_k.
    for k in range(max(T)-2,m-1,-1):
        M=(a+k)*I+F.A
        U=(M+F.B+(b+1)*I).inv().mid()
        for j,Y in T.pop(k+2).items():
            W=(Y*U).mid()
            T[k+1][j-1]+=W*(M+b*I)
            T[k+1][j]+=W*(M+F.B+I)
            T[k][j-1]-=W*M
    A=(a+m)*I+F.A
    V=(A+F.B+b*I).inv().mid()
    X=V*A;Y=V*F.B
    G=F.euler(a+m,b,N)
    T0,T1=T[m],T[m+1]
    W=defaultdict(Z)
    for k,U in T1.items():
        T0[k]+=U*X
        W[k]+=U*Y
        W[k-1]-=U*Y
    return G,{(k,0,0):Mat([p+q for p,q in zip(T0[k].tolist(),W[k].tolist())])for k in set(W)|set(T0)}

def lowering(all_steps=True,initial=False):
    def clone(f,**kw):
        d=dict(f.__globals__,**kw)
        return FunctionType(f.__code__,d,f.__name__,f.__defaults__,f.__closure__)
    initial_stage=clone(stage,second=second_low if all_steps else second,
                        moment=first_low if initial else moment)
    return clone(block,stage=initial_stage,second=second_low)

if __name__=='__main__':
    from v20rv_fuchs import gauss,ctx
    from v20rrsum_eval import euler
    from v20ledger import points
    ctx.prec=686
    h=C('1.022','.006')
    F=gauss(2*h-1,h+2,4*h+1)
    W={(1,0,-1,1,0):{(0,1):C(5)},(2,0,0,0,0):{(0,0):C(2)},(6,0,1,1,0):{(0,0):C(4)}}
    args=(F,W,0,h,224,points,'1e-16','1e-17')
    ref=euler(*args)
    for all_steps,initial in ((False,False),(True,False),(True,True)):
        v=lowering(all_steps,initial)(*args)
        err={z:float(abs((x.mid()-ref[k][z].mid())/(1+abs(x.mid()))))for k,row in v.items()for z,x in row.items()}
        print('synthetic',all_steps,initial,err,flush=True)
        assert max(err.values())<1e-16

