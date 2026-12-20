"""Check the iterated system on the full integrated v interval.
A rational remainder uses only fixed elliptic constants. All nine moving terms use ODE transport.
"""
from v8split import *
from v8alphabet import aa
def jet(f,p):
    return strip(f,p,5)
class Transport(Forward):
    def reset(self,e):
        self.replace=[];self.active={}
        for i,(c,G,h,d,V,maps) in enumerate(self.charts):
            z,const=self.initial[i]
            for mask,r,l in maps:
                x=aa(r,e)/aa(l,e)
                Z,n=continue_Z(d,V,z,x,self.M0,self.C,N=85)
                self.steps+=n
                self.active[mask]=Z
                if not i:self.replace.append((acb(c)-x,acb(0)))
                else:
                    a,b,g=h;A=aa(a,x);u=aa(d,x).sqrt()
                    even=const-self.M0*(x+b(a[0])/A)
                    odd=u*self.M0/A
                    for sign in (1,-1):
                        p=(-aa(b,x)+sign*u)/(2*A)
                        y=-p*p+aa(b.derivative(),x)*p+g[1]
                        self.replace.append((p,(even+sign*odd)/(2*y)))
    def moments(self,p,k):
        matched=[w for q,w in self.replace if p.overlaps(q)]
        if not matched:return Ell.moments(self,p,k)
        assert len(matched)==1 and k==2
        f=jet(self.F,p)
        A=self.C-(p*p+self.F[3]*p/2)*self.M0
        return {1:matched[0],2:(A-f[1]*matched[0]/2)/f[0]}
def verifyit(N=82,save=True):
    ctx.prec=500;ctx.cap=90
    H=Transport();B,M=load();tab=table()
    H.charts=[(*curves(H.W,i),[param(H.W,i,j) for j in range(3)]) for i in range(3)]
    F=[(f,int(j)) for f,j in B.factor()[1] if f.degrees()[2]]
    y,w=zip(*(arb.legendre_p_root(N,j,weight=True) for j in range(N)))
    nodes=[(x+1)/2 for x in y]
    A=[eval_at(nodes,M[c]) for c in colors];D=eval_at(nodes,B)
    rows={c:arb(0) for c in colors}
    for k,e in enumerate(nodes):
        H.reset(acb(e))
        weights=H.value(F,e,[u[k] for u in A],D[k])
        for c,f in zip(colors,weights):
            for m,Z in H.active.items():
                a,b=tab[m][c]
                f+=Z.real*(aa(a,e)/aa(b,e)).real
            rows[c]+=f.mid()*w[k]/2
        if not k%20:log('ODE',k,H.steps)
    ref=json.loads((root/'results/v8period.json').read_text())
    out=dict(order=N,steps=H.steps,precision=ctx.prec,checks={},note='numerical cross-check only, no truncation enclosure')
    for c,r in rows.items():
        z=arb(ref['values'][c])
        err=abs(z-r)/(1+abs(z))
        log(c,r.str(36),err.str(8))
        out['checks'][c]=[r.str(36,radius=False),err.upper().str(8)]
        assert err<arb('1e-24')
    if save:(root/'results/v8iter.json').write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__':verifyit()
