"""Second route to the t-axis periods. Both halves map to s in [0,1]."""
from v20jpent_l2 import *
from v20rvjet_afinal import split,assemble,inv
from v20jric_exact import alternating6
from v20jpent_project import read,base
def collect(line,d):
    return split(assemble(line,d))
def applyword(M,V,w):
    for i in reversed(w):
        V=M[i]*V
        if not V:break
    return V
def transfer(M,Y,reverse=False):
    G=alternating6()
    d=M[0].nrows()
    at=[defaultdict(lambda:Mat(d,1))for k in range(N+1)]
    ints=[[defaultdict(lambda:Mat(d,1))for q in range(3)]for k in range(N+1)]
    for j,v in enumerate(Y):
        for c,x in v.items():
            for l in range(N+1-j):
                for w in product((0,1,-1),repeat=l):
                    g=applyword(M,x,w)
                    if not g:continue
                    v0=G(w[::-1])*sign(l) if reverse else G(w)
                    if v0:
                        at[j+l][c*v0]+=g
                    if reverse or j+l==N:continue
                    for r in (0,1,-1):
                        z=G((r,)+w)
                        if z:ints[j+l+1][r][c*z]+=g
    return [collect(u,d)for u in at],ints
def subtract(i,j,d):
    a=defaultdict(lambda:Mat(d,1));a.update(i)
    for c,x in j.items():a[c]-=x
    return a
def hperiods():
    F,Y=edge()
    T,X,H=map(mat,F);D=-T-X-H;d=T.nrows()
    left=[split(v)for v in Y]
    middle,I=transfer((T,H,D),left)
    assert all(not H*v for r in middle for v in r.values())
    right,_=transfer((X,H,D),middle,True)
    mid2,J0=transfer((X,H,D),right)
    assert mid2==middle
    ti,tp=inv(T);xi,xp=inv(X)
    K=[]
    for j in range(N+1):
        L=I[j];R0=J0[j]
        diff=subtract(L[-1],R0[-1],d)
        a=subtract(L[0],diff,d);b0=subtract({},R0[0],d)
        for c,w in diff.items():b0[c]-=w
        c0=subtract(subtract(L[1],R0[1],d),diff,d)
        for c0a,z in left[j].items():
            assert not tp*z
            a[c0a]+=ti*z
        for c0a,z in right[j].items():
            assert not xp*z
            b0[c0a]-=xi*z
        v=[assemble(a,d),assemble(b0,d),assemble(c0,d)]
        assert sum((f*x for f,x in zip(F,v)),s.zeros(d,1)).applyfunc(s.expand).is_zero_matrix
        K.append(s.Matrix.vstack(*v))
        print('level',j,flush=True)
    return K
def compare():
    K=hperiods()
    A=REuler()
    output={}
    for tag,inp,fn in [('rpole',data2()[1],'v20jpent_rpole_cut2h.json'),('last',datafull()['r'],'v20jpent_last_cut2det1r.json')]:
        Z=results2(A,inp,1,1)
        q=contract2(Z,K)
        old=read(base/fn)
        delta=[str(s.expand(q[i]-s.sympify(old[str(i)])))for i in range(-6,2)]
        output[tag]=delta
        print(tag,delta,flush=True)
    (results/'v20jpent_halves.json').write_text(json.dumps(output,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':compare()

