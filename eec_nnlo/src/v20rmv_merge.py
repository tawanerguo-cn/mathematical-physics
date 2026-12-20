"""Recombine F012 with the alpha0 alpha3 coefficient of the internal box."""
from v20rmv_k1 import *
def chart(E,N,fix,style):
    i,j,k=[(N[d+1]^N[d]).bit_length()-1 for d in range(3)]
    src=iter(a)
    e=[one if t==fix else next(src)for t in range(3)]
    X,Y,c,s=[next(src)for _ in range(4)]
    x,y,r=[e[v]for v in (i,j,k)]
    T=x+y+r
    row=[x,y,r,T,X,Y,c,s,1+s]
    J=1+s
    row+=[1+J*Y+c*(1+J*X),T+J*Y*(y+r)+c*J*X*r]
    def edge(i,j):return (1<<i)|(1<<j)
    def make(v,m):
        if m in E:
            u=next(src);row.append(u)
            if style%3==0:v+=u
            if style%3==1:row.append(v);v*=1+u
        return v
    D={edge(i,j):make(1+X,edge(i,j)),edge(i,k):make(one,edge(i,k)),edge(j,k):make(1+Y,edge(j,k))}
    P,Q,F=D[3],D[5],D[6]
    x,y,r=e
    A=x*Q+y*F;B=P*A+r*Q*F
    row+=[A,B]
    return fact_all(row)
def residual():
    rows=json.loads((results/'v20rmv_k1_4.json').read_text(encoding='utf8'))
    for r in rows:
        if r['order']is None:yield r
