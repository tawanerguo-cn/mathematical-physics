"""Cut 1 and 2 pentagons with E containing 7. Build the conditional spherical coordinates."""
from v20rfourp_basis import *
from v20rmv_cut import fullterms as raw, colors
from v20input import save_lines
import gzip,json,time
from pathlib import Path
srcfile=results/'v20rfourp_input.jsonl.gz'
def records(c,i,provider=raw):
    out=defaultdict(R);counts=[]
    for det in range(3):
        size=0
        for pw,nu,eta,A,val in provider(c,i,det):
            size+=1
            if i==2:
                p,q,f,x,y,r,v,w,d,g=pw
                pw=(f,q,p,r,y,x,d,w,v,g)
            for j,dt,ex,a in charts(pw,det if i==1 else 2-det):
                p,q,f,x,y,r,v,d,g=ex
                l=x+int(j!=2);k=y+int(j!=1);h=r+int(j!=0)
                power=(1+q+f+h-2*g+dt,1+p+l+k+v+d-2*g,-g,h-g,-2-h-l-k-v-d+2*g)
                out[j,power,l,k,v,f,q,g,tuple(nu),int(eta),int(A)]+=a*val
        counts.append(size)
    return {k:u for k,u in out.items()if u},counts
def generate():
    from v20rfguard import guard;guard(900)
    def rows():
        for i in (1,2):
            for c in colors:
                D,counts=records(c,i)
                print(i,c,counts,len(D),flush=True)
                for j in range(3):
                    out=[];num=0;minp=99
                    for (k,power,x,y,v,f,q,g,nu,eta,A),z in D.items():
                        if k!=j:continue
                        r,G,L=triangle(i,nu,eta,A,g);Y=spherical(j,f,q,g)
                        num+=len(L)*len(Y)
                        minp=min(minp,r.val()+z.val()+min(w.val()for w in L.values())+min(w.val()for w in Y.values()))
                        out.append([[power,x,y,v,f,q,g,nu,eta,A],list(map(str,z.u.coeffs())),list(map(str,z.v.coeffs()))])
                    print(' ',j,'count',len(out),num,minp,flush=True)
                    yield [i,c,j,counts,minp,out]
    save_lines(srcfile,rows())
def read(i0,c0,j0):
    from flint import fmpq_poly as Poly
    with gzip.open(srcfile,'rt',encoding='utf8')as f:
        for l in f:
            i,c,j,counts,minp,T=json.loads(l)
            if i!=i0 or c!=c0 or j!=j0:continue
            P=lambda a:Poly([Q(w)for w in a])
            return {(tuple(p),x,y,v,t,q,g,tuple(nu),eta,A):R(P(u),P(d))
                    for (p,x,y,v,t,q,g,nu,eta,A),u,d in T}
    raise KeyError((i0,c0,j0))
if __name__=='__main__':generate()
