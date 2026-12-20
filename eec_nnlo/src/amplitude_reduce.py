"""Recover the 10 rational coefficients of the (+--) helicity square from its Gram form."""
from pathlib import Path
import sympy as s
import json
x,y,w,X,Y,D=s.symbols('x y w X Y D')
def f(a,b,la,lb):
    return 2*(b*(1/(a+w)-1/w)-a*(2*b+w)/w**2*la-a*b*(w+(a+w)*(2*b+w))/(a+w)**2/w**2*lb-a*(2*b*b+2*b*w+w*w)/w**3*D)
c=2*(x*(1/(y+w)-2/w)*X+y*(1/(x+w)-2/w)*Y-(x*(y+w)+y*(x+w))/w**2*D)
r,t=f(x,y,X,Y),-f(y,x,Y,X)
a,b=x+w,y+w
H=((w+2*x*y)*c*c+w*((a*r)**2+(b*t)**2 - 2*c*(a*r-b*t)+2*(x*y-w)*r*t))/(8*x*y)
def main():
    out=[]
    for n,R in s.Poly(H,X,Y,D).terms():
        K=s.cancel(R.subs(w,1-x-y))
        p,q=s.fraction(K)
        q0,fac=s.factor_list(q)
        assert abs(q0)==1
        e=[0]*3
        for den,j in fac:
            for i,h in enumerate((1-x,1-y,1-x-y)):
                if s.expand(h-den)==0 or s.expand(h+den)==0:
                    e[i]=j
                    break
            else: raise ValueError(den)
        pol=s.cancel(K*(1-x)**e[0]*(1-y)**e[1]*(1-x-y)**e[2])
        terms=[[int(co),*ij] for ij,co in s.Poly(pol,x,y).terms()]
        assert s.expand(sum(co*x**i*y**j for co,i,j in terms)-pol)==0
        out.append(dict(powers=n,denominators=e,numerator=terms))
    path=Path(__file__).resolve().parents[1]/"results"/"amplitude_rational.json"
    path.write_text(json.dumps(out,indent=1))
    print('Derived',len(out),'rational functions, all denominators verified.')
if __name__=='__main__':main()
