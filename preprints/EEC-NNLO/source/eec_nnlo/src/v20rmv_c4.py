"""Ordinary box pinch of the F-containing 11 pentagon."""
from v20r11box_sum import basis_v
from v20rvjet_bpoly import *
import v20rmv_cut as cut
def specs(c,j):
    for pw,nu,eta,A,val in cut.fullterms(c,4,j):
        p,q,f,x,y,r,U,V,W,g=pw
        assert V==W==eta==0
        yield A,nu[::-1],(f,q,p,r,y,x,U,-g),val
def evaluate(c,j,E):
    A=initial(specs(c,j),0)
    W=spread(A,j)
    Y=polyzero(E,W)
    if j==2:
        assert not any(k//4==3-j and v.length()for (p,k,g),v in Y.items())
    T=polyone(E,Y)
    D=grouped(2,E,T,False)
    V=defaultdict(lambda:Mat(7,384))
    for (p,k,g),w in D.items():
        if not w:continue
        assert j!=2 or k%32//4!=3-j
        for i,q in enumerate(w.coeffs()[:7]):V[g][i,k]+=q
    out=defaultdict(lambda:s.S.Zero)
    for g,R0 in V.items():
        for h,level in enumerate(basis_v(j,0)):
            for z,P in level.items():
                w=R0*P
                for n in range(7-h):
                    a=w[n,0]
                    if a:
                        A=s.Rational(str(a))*z
                        for l in range(7-n-h):
                            out[n+h+l-6]+=A*reg(g)[l]
    return {str(k):str(v)for k,x in out.items()if(v:=s.expand(x))}
def run():
    path=results/'v20rmv_c4.json'
    ans=json.loads(path.read_text(encoding='utf8'))if path.exists()else {}
    for j in range(3):
        E=PolyBox(j,0)
        for c in cut.colors:
            key='%s_%d'%(c,j)
            if key in ans:continue
            f=evaluate(c,j,E)
            print(key,f,flush=True)
            ans[key]=f
            path.write_text(json.dumps(ans,indent=1)+'\n',encoding='utf8')
        E.clear()
if __name__=='__main__':run()
