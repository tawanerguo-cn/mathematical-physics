"""Exact source of the unintegrated UV-renormalized, IR-unsubtracted VV operator.

Q[CF,CA,f,pi²,zeta3,Y,Z,W,1/Y,...,logs,Li_n(-x)] with independent
generators for reciprocal factors. The only cancellations performed in the
ring beyond polynomial arithmetic are removal of pairs Y * (1/Y), etc.
See derivations/v20vv.md and derivations/ibp_vv.md for the conventions.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations
from flint import fmpq_mpoly_ctx

COLS = ('FFF','FFA','FAA','FFf','FAf','Fff')
COL_EXP = [(2,0,0),(1,1,0),(0,2,0),(1,0,1),(0,1,1),(0,0,2)]
RATIOS = list(permutations(range(3),2)) + [(i,3) for i in range(3)]
NAMES = ('F C f p u Y Z W ry rz rw ay az aw ly lz lw'.split()
         + ['Li%d_%d_%d'%(n,i,j) for i,j in RATIOS for n in range(1,5)])
RING = fmpq_mpoly_ctx.get(NAMES)
F,C,f,p,u,*GEN = RING.gens()
arg,inv,opp,logs,li = [GEN[i:i+3] for i in range(0,12,3)] + [GEN[12:]]
Y,Z,W = arg
ly,lz,lw = logs
tree = (Y*inv[1]+Z*inv[0]+2*W*inv[0]*inv[1],-Y*inv[1]-Z*inv[0]-2)

def bubble(l):
    """Coefficients eps^-1,...,eps^3, including the timelike real part."""
    c,d = 7*p/12, 7*u/3
    r2 = 4-2*l+l*l/2
    r3 = 8-4*l+l*l-l**3/6
    return 1,2-l,r2-c,r3-(2-l)*c-d,2*r3+l**4/24-c*r2-d*(2-l)+73*p*p/1440

def box(i,j,k):
    """(1-2 eps) Box6 up to eps^2, eqs. (A.3)-(A.4) of hep-ph/0112081."""
    def term(a,h):
        start = 4*RATIOS.index((k,a))
        l1,l2,l3,l4 = li[start:start+4]
        t = l2-h*l1
        return t, l3-h*l2+h*h*l1/2, l4-h*l3+h*h*l2/2-h**3*l1/6-7*p*t/12
    return [(a+b-c)*inv[k] for a,b,c in zip(term(j,logs[i]),term(i,logs[j]),term(3,0))]

def interference(i,j):
    """One ordering, before division by 2(1-eps). Eqs. (4.13) and (4.14)."""
    zero = RING.constant(0)
    b0,by,bz,bw = map(bubble,(zero,logs[i],logs[j],logs[2]))
    y,z = arg[i],arg[j]
    a,b,c = inv[i]*inv[j], y*inv[j], inv[j]
    d,g,h = y*opp[j]**2, y*opp[j], opp[j]
    r,ri = y+z,opp[2]
    def linear(terms,B,D):
        out = [zero]*5
        for bub,coeff in terms:
            for j,x in enumerate(coeff):
                for i in range(5-j):
                    out[i+j] = out[i+j]+x*bub[i]
        for j,x in enumerate(D):
            for i in range(3-j):
                out[2+i+j] = out[2+i+j]+x*B[i]
        return out
    A = linear([
        (b0,(0,-3*a-3*b+6*c-d-3*g+4*h,a+4*b-2*c+d+4*g-3*h,2*a+b-4*c+g-3*h,-2*b-2*g-2*h)),
        (by,(-4*a-2*b+4*c,12*a+8*b-12*c,-8*a-10*b+8*c,4*b)),
        (bz,(-2*b+4*c,8*b-12*c+d+3*g-4*h+4,-10*b+9*c-d-5*g+3*h-9,3*b-c+3*h+6,b+2*g+2*h-1))
    ],box(i,j,2),(-8*c-2*y*b+6*b-2*z+4+2*a,8*c+4*y*b-8*b+2*z-3-2*a,-2*y*b+2*b-8*z+3))
    B = linear([
        (b0,(0,3*a+3*b-6*c-2*ri**2+d+3*g-2*h,-a-4*b+2*c+2*ri-d-4*g-h,-2*a-b+4*c-g+5*h,2*b+2*g+2*h)),
        (bw,(2*a+2*b-4*c,-6*a-8*b+12*c+2*ri**2-4,4*a+10*b-8*c-4*ri+10,-4*b-4)),
        (bz,(0,-d-3*g+2*h+2,c+d+5*g+h-7,-b-c-5*h+2,b-2*g-2*h+3))
    ],box(2,j,i),(8-4*(1-y)*c-4*r-2*y*b,-4+4*(1-y)*c+4*r+4*y*b,-6*r-2*y*b))
    return [C*a+(C-2*F)*b for a,b in zip(A,B)]

def sources():
    """Return b^-4,...,b^0, b=-epsilon, with the external CF stripped."""
    beta = (11*C-4*f)/3
    K = (67*C/18-C*p/6)-10*f/9
    gq = (-3*F**2/2+2*p*F**2-24*u*F**2)+(-961*F*C/54-11*p*F*C/6+26*u*F*C)+130*F*f/27+2*p*F*f/3
    gg = -692*C**2/27+11*p*C**2/18+2*u*C**2+256*C*f/27-2*p*C*f/9+4*F*f
    S = 2*F+C
    rho = lambda n: C*(ly**n+lz**n)+(2*F-C)*lw**n
    sigma = lambda n: (3*C/4+beta/4)*(ly**n+lz**n)+3*(2*F-C)*lw**n/2
    L = rho(1)
    J = L-3*F-beta/2
    P = [S*S/2, -S*J+3*S*beta/8, J*J/2-(K*S+beta*J)/4, K*L/2+(2*gq+gg)/8]
    D0 = -rho(2)/2+sigma(1)+7*p*S/12
    D1 = rho(3)/6-sigma(2)/2-7*p*J/12+u*S/3
    X0 = beta*D1/2+K*D0+p*(beta*J/4-K*S/4)/4-7*u*beta*S/24
    m = -ly-lz-lw
    M = [1,m,m**2/2-p/12,m**3/6-p*m/12-u/3,m**4/24-p*m*m/24-u*m/3+p*p/1440]
    def product(A,n):
        return sum(M[n-i]*v for i,v in enumerate(A[:n+1]))
    T = [product(tree,n) for n in range(5)]
    # Sum epsilon^n/(1-epsilon) before subtracting q F_epsilon and beta F_epsilon/(2 epsilon).
    V = []
    for a,b in zip(interference(0,1),interference(1,0)):
        V.append((a+b)/2+(V[-1] if V else 0))
    T0 = Y*inv[1]+Z*inv[0]+2*(inv[0]*inv[1]-inv[0]-inv[1])
    assert V[0]+S*T0 == 0
    assert V[1]+S*tree[1]-(J+beta/2)*T0 == 0
    H = [V[2]-(J+beta/2)*tree[1],V[3],V[4]]
    h = [product(H,n) for n in range(3)]
    values = [sum(P[j]*T[n-j] for j in range(min(n+1,4))) for n in range(5)]
    for n in range(2,5):
        values[n] -= S*h[n-2]
        if n>2:
            values[n] += J*h[n-3]
    values[4] += D0*h[0]+(X0-D0*D0/2)*T[0]
    return [(-1)**i*a for i,a in enumerate(values)]

def decode(index):
    """Li_n(-s_i/s_j), j=3 means Li_n(-s_i/(s_j s_k))."""
    q,n = divmod(index-3,4)
    return (*RATIOS[q],n+1)

def permute(index,perm):
    if index<3:
        return perm[index]
    i,j,n = decode(index)
    return 3+4*RATIOS.index((perm[i],perm[j] if j<3 else 3))+n-1

def dlog(word):
    """Differential of a monomial. Letters s_i and 1-s_i have indices i and i+3."""
    for k,item in enumerate(word):
        tail = word[:k]+word[k+1:]
        if item<3:
            yield tail,item,1
            continue
        i,j,n = decode(item)
        den = [j] if j!=3 else [a for a in range(3) if a!=i]
        if n>1:
            lower = tuple(sorted(tail+(item-1,)))
            yield lower,i,1
            for a in den:
                yield lower,a,-1
        else:
            for a in den:
                yield tail,a,1
                yield tail,3+(3-i-j if j!=3 else a),-1

@lru_cache(None)
def projected_source():
    """Sum the six folded measurement routings before reducing by parts."""
    result = defaultdict(lambda:defaultdict(Q))
    perms = list(permutations(range(3)))
    maps = {perm: [permute(i,perm) for i in range(39)] for perm in perms}
    for n,poly in enumerate(sources()):
        for e,c in poly.terms():
            e = tuple(map(int,e))
            col = COLS[COL_EXP.index(e[:3])]
            scale = -4*Q(int(c.p),int(c.q))
            powers = tuple(e[5+i]-e[8+i] for i in range(3))+tuple(-k for k in e[11:14])
            word = tuple(i for i,m in enumerate(e[14:]) for _ in range(m))
            assert sum(1 if i<3 else decode(i)[2] for i in word)+2*e[3]+3*e[4]<=n
            for perm in perms:
                order = perm + tuple(i+3 for i in perm)
                exp = [0]*6
                for i,j in enumerate(order):
                    exp[j] = powers[i]
                w = tuple(sorted(maps[perm][i] for i in word))
                result[n,col][tuple(exp),w,e[3],e[4]] += scale
    return {key: [(e,w,c,k,l) for (e,w,k,l),c in terms.items() if c] for key,terms in result.items()}
