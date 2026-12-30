"""Integrals of finite q-series for secondary-current SS. Independent of GPL moment code."""
from mpmath import mp
import json
import sympy as s
from abss_series import coeff,evaluate
from abmom import ROOT,grid

def logs(N):
    # J(m,a,k) = int_0^1 q^a log^k(4q) dq/(1+q)^m
    L=mp.log(4)
    J={}
    for a in range(N+5):
        u=mp.one/(a+1)
        J[0,a,0]=u
        J[0,a,1]=u*(L-u)
        J[0,a,2]=u*(L*L-2*u*(L-u))
    J[1,0,0]=L/2
    J[1,0,1]=L**2/2-mp.zeta(2)/2
    J[1,0,2]=L**3/2-L*mp.zeta(2)+3*mp.zeta(3)/2
    for m in range(1,6):
        for k in range(3):
            if m>=2:
                J[m,0,k]=(L**k/2**(m-1)+(m-2)*J[m-1,0,k]-k*J.get((m-1,0,k-1),0))/(m-1)
            for a in range(1,N+5):
                J[m,a,k]=J[m-1,a-1,k]-J[m,a-1,k]
    return J

def finite(coefficients):
    J=logs(len(coefficients)-1)
    def sums(n,j,k):
        return mp.fsum(sign*J[2*j-1,n+j-3+i,k] for i,sign in enumerate([1,-3,3,-1]))
    def term(n,j):
        A,B,C=coefficients[n]
        return mp.mpf(4)**(j-2)/3*(C*sums(n,j,0)+B*sums(n,j,1)+A*sums(n,j,2)/2)
    total=mp.zeros(3,1)
    for n in range(2,len(coefficients)):
        term_n=mp.matrix([term(n,j) for j in (1,2,3)])
        total+=term_n
        yield n,total,term_n

def quadrature(arr,N,p):
    # Integrate the same finite polynomial using the exposed point evaluator.
    total=mp.zeros(3,1)
    for q,w in grid(N,p):
        z=4*q/(1+q)**2
        measure=w*4*(1-q)**3/(1+q)**5
        total+=mp.matrix([z,z*z,z**3])*(measure*evaluate(z,arr))
    return total

def run(sizes=(25,50,75,100,150,200,250,300),dps=74):
    mp.dps=dps
    reference=json.loads((ROOT/'results/abmom_higher.json').read_text())
    ref=mp.matrix([mp.mpf(str(s.sympify(v['total']).evalf(dps))) for v in reference])
    assert len(ref)==3
    arr=coeff(max(sizes))
    previous=[]
    out={'dps':dps,'GPL':list(map(str,ref)),'truncations':{},'quadrature_N150':{}}
    for n,total,last in finite(arr):
        previous=([total]+previous)[:5]
        if n in sizes:
            err=total-ref
            print(n,'errors',*[mp.nstr(e,12) for e in err],flush=True)
            out['truncations'][n]=dict(series=list(map(str,total)),minus_GPL=list(map(str,err)),last_term=list(map(str,last)))
            smooth=sum((a*S for a,S in zip([1,4,6,4,1],previous)),mp.zeros(3,1))/16
            out['truncations'][n]['smooth4_minus_GPL']=list(map(str,smooth-ref))
            print(n,'smoothed',*[mp.nstr(e,12) for e in smooth-ref],flush=True)
            if n==150:
                fresh=coeff(150)
                assert fresh==arr[:151]
                for g,p in ((24,4),(48,5),(72,6)):
                    v=quadrature(fresh,g,p)
                    print('quad',g,*[mp.nstr(e,7) for e in v-total],flush=True)
                    out['quadrature_N150'][g]=dict(p=p,series=list(map(str,v)),minus_finite=list(map(str,v-total)))
    (ROOT/'results/abmom_series.json').write_text(json.dumps(out,indent=2))

if __name__=='__main__':run()
