"""Contiguous Mellin recurrences for the 1+3 box scalar masters."""
from v20rv_box import *
def vector(d):return [one if d==v else 0*one for v in basis]
class Rat:
    def __init__(self,n,d=one):
        if not hasattr(n,'gcd'):n=one*n
        g=n.gcd(d)
        self.n=n//g
        self.d=d//g
    def times(self,n,d=one):return Rat(self.n*n,self.d*d)
    def __add__(self,z):return Rat(self.n*z.d+self.d*z.n,self.d*z.d)
    def __repr__(self):return f'{self.n} / ({self.d.factor()})'
def factors():
    @lru_cache(None)
    def U(n,z):
        if n==0:return list(map(Rat,vector(z)))
        p=n if n<0 else n-1
        i,j=z
        E=i*alpha+j*beta
        L=X+p-E-(i+j)*B
        A=X+p+Y-E
        g=L if n<0 else A
        w=[x.times(A if n<0 else L,g) for x in U(n+1 if n<0 else n-1,z)]
        for count,low in ((i,(i-1,j)),(j,(i,j-1))):
            if count:
                w=[a+d.times(count*(-1 if n<0 else 1),g)for a,d in zip(w,U(p,low))]
        return w
    for i,j in basis:
        out=[Rat(0) for k in basis]
        for k in range(i+1):
            for l in range(j+1):
                n=1-j+k
                g=(B+alpha-1)**i*beta**j
                m=comb(i,k)*comb(j,l)*(-1)**(j-l)*(alpha-1)**k*(B+beta)**l
                out=[x+y.times(m*s*beta,g*(s+4)*(alpha-1))for x,y in zip(out,U(n,(k,l)))]
        den=one
        for x in out:den*=x.d//den.gcd(x.d)
        yield den,[x.n*(den//x.d)for x in out]
if __name__=='__main__':
    for i,(den,row)in enumerate(factors()):print(i,den.degrees(),den.factor(),[x.degrees()for x in row],row[i].factor())

