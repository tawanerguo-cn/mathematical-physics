from v20rvjet_pthree import *
from math import fsum
def numeric(values,n):
    x,y=np.polynomial.legendre.leggauss(n)
    x=(1+x)/2;y*=.5
    x3=np.meshgrid(x,x,x,indexing='ij')
    xy=np.meshgrid(x,x,indexing='ij')
    a3=np.einsum('i,j,k->ijk',y,y,y);a2=np.outer(y,y)
    sums=defaultdict(list)
    for j,(a,h) in enumerate(values):
        F=sy.sympify(a)
        H=sy.sympify(h)
        if not H:
            val=np.sum(a3*sy.lambdify((u,v,qz),F,'numpy')(*x3))
        elif H==1:
            val=np.sum(a2*sy.lambdify((u,v),F,'numpy')(*xy))
        else:
            Y=list(xy);Y0=a2
            if H in (u,v):
                k=int(H==v)
                Y0=Y0*8*Y[k]**7
                Y[k]=Y[k]**8
            val=np.sum(Y0*sy.lambdify((u,v),F*sy.log(H),'numpy')(*Y))
        sums[str(H)].append(float(val))
    return {p:fsum(L)for p,L in sums.items()}
if __name__=='__main__':
    vals=json.loads((results/'v20rvjet_p3raw.json').read_text(encoding='utf8'))
    for n in [25,45]:
        U=numeric(vals,n);print(n,U,fsum(U.values()),'corrected',fsum(U.values())+2/9)

