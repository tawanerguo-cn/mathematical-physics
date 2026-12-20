"""Residual pentagon, contraction 3, via a stereographic angular projection."""
from v20jreik_solve import *
from v20jreik_run import save_json,encode
from v20jpent_last import last
from v20rvjet_ibp import addterm
from v20rvjet_acomp import compress

r,y,x,t,Y,v=map(ej,range(6))
Z=minus(y,v)
W=minus(r,v)
Vx=minus(v,x)
base_power=(-1,-1,-1,0,0,0)

def atom(i):
    return {(X0,i):R(1)}

@lru_cache(None)
def moments0():
    # R,C,G in canonical normalization; all angular moments carry a common 1/(2b).
    R0,C0,G0=map(atom,range(3))
    D=sumx(shiftx(C0,k=2),shiftx(R0,Z,-1))
    E=sumx(shiftx(G0,W,(1-3*b)/(1-b)),shiftx(D,k=b/(1-b)))
    F=sumx(shiftx(E,Z,3-2/b),D,shiftx(R0,add(Z,W),2*(1-3*b)/b))
    H=shiftx(sumx(C0,shiftx(E,k=-(1+b)/(1-3*b)),shiftx(D,k=2*b/(1-3*b))),neg(Z))
    return {(0,0):C0,(0,1):D,(-1,0):H,(-1,1):E,(-1,2):F}

@lru_cache(None)
def moments2():
    J={-1:(1-2*b)/(1-b),0:R(1),1:R(1)/2}
    row={}
    for a in (-1,0):
        row[a,0]=shiftx(atom(0),k=J[a])
        row[a,1]=sumx(shiftx(atom(0),Z,J[a]-J[a+1]),shiftx(atom(0),W,J[a+1]))
    row[-1,2]=sumx(shiftx(atom(0),add(Z,Z),J[-1]-2*J[0]+J[1]),
                   shiftx(atom(0),add(W,W),J[1]),shiftx(atom(0),add(Z,W),2*(1+1/b)*(J[0]-J[1])))
    return row

@lru_cache(None)
def angles(j,p,f):
    assert j in (0,2) and p in (-1,0) and f>=0 and p+f<=1
    if j==0:
        moments=moments0()
        scale,H=1/(2*b),()
    else:
        moments=moments2()
        scale,H=gamma(((0,1),(1,-1),(1,-2),(0,1)),((1,-1),))
        scale*=-2*b
    out=[]
    for k in range(f,2-p):
        w=add(base_power,times(Vx,k))
        out.append(shiftx(moments[p,k],w,scale*comb(1-p-f,k-f)*dimension(1)))
    return sumx(*out),H

def angular_connection(j):
    if j==2:return [s.zeros(1)for i in range(6)]
    # z=y/(1-x), 1-z=r/(1-x)
    A=s.Matrix([[-1,0,0],[0,0,0],[0,2,-2]])
    B0=s.Matrix([[-2,0,0],[-1,0,0],[0,-2,-1]])
    return [B0,A,s.zeros(3),s.zeros(3),s.zeros(3),-A-B0]

def orbit(j):
    E=angular_connection(j)
    n=E[0].rows
    M=[kron(g,s.eye(3))+kron(s.eye(n),k)for g,k in zip(E,eikmat())]
    el=(4,4,3,0,0,-3)if j==0 else (1,4,3,0,0,0)
    for i,k in enumerate(el):M[i]+=s.eye(3*n)*k
    return (M[1]+M[2]+M[3],M[0],M[1],M[2],M[4],M[5])

class LastEnergy(Energy):
    def __init__(self,j):
        self.j=j
        E=orbit(j)
        root=E[2:];d=E[0].rows
        F=[s.diag(*(4*[v]))for v in (E[0]+E[4]+E[5],E[1],s.zeros(d))]
        for i in range(4):
            for l in range(4):
                if i==l:continue
                for k,coeff in enumerate(delta(1,i,l)[1]):
                    if coeff:
                        F[k][i*d:(i+1)*d,i*d:(i+1)*d]+=coeff*root[l]
                        F[k][i*d:(i+1)*d,l*d:(l+1)*d]-=coeff*root[l]
        self.Z,self.T=root,F
        self.M=[None,tuple(map(mat,root)),tuple(map(mat,F))]
    def boundary(self):
        if self.j==2:
            v=[s.Matrix([int(i==0),0,0])for i in range(N+1)]
        else:
            c=regular_gamma((1,1,1,-1),(2,))
            rr=regular_gamma((1,1,-2,2),(3,-1))
            v=[kron(s.Matrix([3*rr[i],2*c[i],2*c[i]]),s.Matrix([1,0,0]))for i in range(N+1)]
        K=moments(self.Z[0],self.Z[1],v)
        return [u.col_join(s.zeros(u.rows,1))for u in K]

def table(j):
    n,H=norm()
    result={}
    for pw,nu,eta,A,tag,val in last(3,j):
        p,q,f,x0,y0,r0,V,U,D,g=pw
        assert A==2 and not eta and g==1
        if j==1:
            assert not angular(j,1,(p-A,q,f))[0]
            continue
        assert q==0 and tag=='p'
        ex=(r0+int(j!=2),y0+1,x0+int(j!=0),D,U,V)
        ang,ga=angles(j,p-A,f)
        gl,lp=simple(15,A,nu,1)
        gt=combine(H,ga,gl)
        for (h,i),w in ang.items():
            for (k,l),t in lp.items():
                key=mapx(add(ex,add(h,k))),i*3+l,gt
                put(result,key,n*val*w*t)
    return {k:v for k,v in result.items()if v}

def solve_last(j):
    start=time.time()
    raw=table(j)
    if j==1:
        assert not raw
        return {}
    print('raw',j,len(raw),min(z.val()for z in raw.values()),time.time()-start,flush=True)
    E=LastEnergy(j)
    M={(pw,i,h):cv(z*b)for (pw,i,h),z in raw.items()}
    for stage in (1,2):
        M=grouped(stage,E,M,True)
    E.clear()
    shift=min(z.valuation()for z in M.values())
    print('shift',shift,flush=True)
    assert shift>=1
    terms={(i,h):Series(w.coeffs()[1:],prec=7) for (pw,i,h),w in M.items()if w.length()}
    K=E.periods(7-shift)
    result=combine_row(terms,K)
    print('computed',j,time.time()-start,result,flush=True)
    return result

if __name__=='__main__':
    for j in list(map(int,sys.argv[1:]))or [1,2,0]:
        save_json('v20jreik_last%d.json'%j,encode(solve_last(j)))
