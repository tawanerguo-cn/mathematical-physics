"""Four moments for the unshifted Schwinger subfamilies.

Use g[k] = Gamma(P+alpha_k)/Gamma(P+beta_k) as additional state.
Sets are indexed by 0, 1, 2, 3; slot i corresponds to bit i.
"""
from math import comb
def forward(P,alpha,beta,kappa,C,g,M):
    """One exact step in P. All entries may be generic rational functions."""
    s=P+kappa
    J0=s*M[0]/(s+C)
    J1=M[1]-g[0]*M[0]
    J2=M[2]-g[1]*M[0]
    lifted=M[3]-g[0]*M[2]-g[1]*M[1]+g[0]*g[1]*M[0]
    q=[g[i]*(P+alpha[i])/(P+beta[i])for i in range(2)]
    diag=s+1-2*P-sum(beta)
    cross=s-1+C-2*P-sum(alpha)
    J12=(cross*lifted-(P+beta[0])*q[0]*J2-(P+beta[1])*q[1]*J1)/diag
    return q,[J0,J1,J2,J12]
def insert(P,alpha,beta,g,D):
    """Finite polynomial factors (D)_k/k! by Euler differentiation.
    Each key (j,l,f) stands for t^j/(1-t)^l times F_P^f, f=0,1.
    """
    if D==0:return {(0,0,0):1}
    z={(0,0,1):1}
    for d in range(1,D):
        u={}
        def a(j,l,f,c):
            u[j,l,f]=u.get((j,l,f),0)+c
        for (j,l,f),c in z.items():
            a(j,l,f,c*(d+j))
            if l:a(j+1,l+1,f,c*l)
            if f:
                a(j,l+1,1,c*(1-P-beta))
                a(j+1,l+1,1,c*(P+alpha))
                a(j,l+1,0,c*(P+beta-1)*g)
        from fractions import Fraction
        z={k:(Fraction(c,d)if isinstance(c,int)else c/d)for k,c in u.items()if c}
    return z
def evaluate(P,alpha,beta,g,D,M):
    """M[j,l] is the list of four moments at kappa+j,C-l."""
    A,B=[insert(P,alpha[i],beta[i],g[i],D[i]) for i in range(2)]
    return sum(x*y*M[u+v,r+s][j+2*k] for (u,r,j),x in A.items()for (v,s,k),y in B.items())
