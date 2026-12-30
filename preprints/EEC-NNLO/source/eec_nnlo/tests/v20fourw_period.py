"""Checks independent of the Gauss-Manin reduction: elementary marked
masters through b^2, complete t GPL primitive through b^1 with detector
exchange, and the total derivative relation for every period through b^4."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from v20fourw_period import *
from v20fourw_t import getweights,project
from v20fourw_masters import num
from v20four_anchor import anchor,tensor
from v20fourw_transport import read
from v20four_gpl import t
from v20four_reduction import ring
from v20fourw_gauss import de,parse,variable

def eval_R(v,T,k,z):
    def pol(p):
        return sum(R(q)*T**int(e[0])*k**int(e[1])*z**int(e[2])for e,q in p.terms())
    return pol(v.num)/pol(v.den)

def checks(z,k,n):
    table=read()
    def point(k):
        st=time.time()
        P={};smax=0.;err=0.
        for j in (0,1,5):
            data=get(j)
            p,m,t=periods(j,z,k,4,n,True)
            P[j]=p
            chk=[Jet([])for _ in range(26)]
            for i,l,s,w in data['angular']:
                chk[i]+=R(w)*p[l+26*data['letters'].index(s)]
            smax=max(smax,max(float(abs(v[h]).upper())for v in chk for h in range(5)))
            ctx.cap=3
            X,Y,G,A,V,m0,J=events(z,k,t)
            a0=(z*(1-z)*(X*Y)**2*m0*{0:G,1:A,5:m0}[j]).log()
            pref=(Jet([0,1])*a0).exp()
            a,b=num(z,k,t)
            for name,U in (a if j==1 else b).items():
                v,ids=project(j,name)
                r=eval_R(v,t,k,z)
                if name=='N':r=2/(1+3*Jet([0,1]))
                if name=='B0':r=1/(1+2*Jet([0,1]))
                out=r*sum(m[l]*c for l,c in ids)
                diff=out-pref*U
                err=max(err,*(float(abs(diff[h]).upper())for h in range(3)))
            ctx.cap=5
        def arat(v):
            c=[R(0)for _ in range(5)]
            for (_,a,b,s),q in v:c[s]+=R(q)*k**a*z**b
            return Jet(c)
        vals=[]
        for c in range(6):
            w=getweights(c)
            vals.append(sum(arat(u)/arat(d)*P[int(j)][i]for j,col in w.items()for i,u,d in col))
        ctx.cap=4
        refs=tensor(table,k,z,anchor(table,k,z,n))
        print('point',k,'masters',err,'flux',smax,'time',time.time()-st,flush=True)
        return err,smax,vals,refs
    err1,s1,t1,r1=point(k)
    err2,s2,t2,r2=point((1-k)/(1-z*k))
    jac=(1-z)/(1-z*k)**2
    delta=[[float(abs((t1[i][h]-r1[i][h])+jac*(t2[i][h]-r2[i][h])).upper())
        for h in range(4)]for i in range(6)]
    print('delta',delta,flush=True)
    out=dict(angle=z.str(8),k=k.str(8),n=n,masters=[err1,err2],flux=[s1,s2],primitive=delta)
    assert max(err1,err2,s1,s2,*[max(r)for r in delta])<1.e-12
    return out
if __name__=='__main__':
    ctx.dps=75
    q=checks(R(1)/2,R(2)/5,230)
    (root/'results/v20fourw_period.json').write_text(json.dumps(q,indent=1)+'\n',encoding='utf-8')
