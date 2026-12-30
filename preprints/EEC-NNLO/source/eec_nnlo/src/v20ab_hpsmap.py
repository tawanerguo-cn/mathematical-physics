"""Rationalize H_PS, proving the numerator powers in the r,w,t cube."""
import time,json,math
from pathlib import Path
from flint import fmpz_mpoly_ctx
ROOT=Path(__file__).resolve().parents[1]
R=fmpz_mpoly_ctx.get(('w','v','t','z'))
w,v,t,z=R.gens()
s=1-t;g=w*v;d=1-g;P=s+t*d
A=w+z*(1-w)*(1-v)
B=1-A
D=1-t*A;M=(1-z)*w+z*v
one=R.constant(1);zero=R.constant(0)

def lift(src):
    # Homogenise a,b simultaneously; group terms by (i,j) before substitution.
    scale=math.lcm(*(q[-1] for q in src))
    degree=max(q[0]+q[1] for q in src)
    table={}
    for i,j,k,l,n,h in src:table[i,j]=table.get((i,j),zero)+n*(scale//h)*w**k*v**k*t**(2*k)*z**l
    ap=t*(g*D+s*(A-g))
    bp=t*(B+s*g)
    out=zero
    for i in range(degree,-1,-1):
        col=zero
        for j in range(degree-i,-1,-1):
            col=col*bp+table.get((i,j),zero)*D**(degree-i-j)
        out=out*ap+col
    return out,degree,scale
def transform(j,src):
    st=time.time()
    n,m,c=lift(src)
    print(j,len(n),m,c,n.degrees(),time.time()-st,flush=True)
    return n,m,c
def factors(j):
    # powers of a,b,a-u,b-u,1-b,1-a,det for the ring-projected scalar columns
    return [(2,2,1,1,1,1,1),(2,1,2,0,0,2,0),(1,2,0,2,2,0,0),
     (2,2,0,0,0,0,2),(2,2,2,2,0,0,2),(1,1,0,0,0,0,2),(2,1,0,0,0,0,0),(1,2,0,0,0,0,0)][j]
def check_denominator(j,src):
    n,m,c=lift(src)
    I,J,H,K,U,V,W=factors(j)
    delta=B*(1-t*t*g)+s*s*g
    expected=(t*(g*D+s*(A-g)))**I*(t*(B+s*g))**J*(t*s*P*A)**H*(t*delta)**K*(s*P)**U*(s*D+t*B*P)**V*(t*d)**(2*W)
    assert n*D**(I+J+H+K+U+V)==expected*c*D**m
def strip(j,src):
    st=time.time()
    n,m,c=transform(j,src)
    I,J,H,K,U,V,W=factors(j)
    tr=int(j==5)
    # Remove common factors of the integrand, apart from the explicit 2*d*w*v.
    den=[('t',t,4+I+J+H+K+2*W+tr),('s',s,4+H+U),('R',P,4+H+U),
      ('D',D,m-3-I-J-H-K-U-V),('d',d,2*W+tr),('M',M,8),
      ('A',A,H),('a',g*D+s*(A-g),I),('b',B+s*g,J),('beta',B*(1-t*t*g)+s*s*g,K),('y',s*D+t*B*P,V)]
    left={}
    for key,f,k in den:
        for _ in range(k):
            q,r=divmod(n,f)
            if r:break
            k-=1;n=q
        left[key]=k
    print('reduced',j,len(n),n.degrees(),left,time.time()-st,flush=True)
    return n,left,c
if __name__=='__main__':
    import sys
    src=json.loads((ROOT/'data/v20ab_hpspol.json').read_text(encoding='utf-8'))
    for j in list(map(int,sys.argv[1:])) or range(8):
        check_denominator(j,src[j][1])
        strip(j,src[j][0])
