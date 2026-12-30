"""A posteriori inward-disk bounds for the joint r/phi series.

All checks use Arb inequalities. Certification is for the specified positive
recoil shape, not an error estimate for the remaining shape moments.
"""
from v20sing_rrprimitive import *

def majorant(q,R):
    v=arb(0)
    for h in q[::-1]:v=v*R+abs(h)
    return v

class Bounded(Primitive):
    def __init__(self,data):
        super().__init__(data)
        rows=[compact(v)for v in data]
        D=P1
        for a,b,p in rows:
            D*=exact(b,D.gcd(b))
            assert p(0)>0 and p(1)>0
        # A repeated value of an angular pole can give an apparent real
        # singularity. Use exactly the same Arb root object as the center
        # and as a zero of the rational denominator to identify its order.
        self.cuts=[acb(0),acb(1)]
        self.zeros=[];self.branch=[]
        for p,m in D.factor()[1]:
            for u,h in p.complex_roots():
                self.zeros.append((u,int(m*h)))
                if u.imag.contains(0) and not (u.real<0 or u.real>1):
                    assert u.imag.is_zero()
                    if u.is_zero() or (u-1).is_zero():continue
                    assert 0<u.real<1
                    self.cuts.append(u)
        self.cuts.sort(key=lambda a:float(a.real))
        assert all(a.real<b.real for a,b in zip(self.cuts,self.cuts[1:]))
        assert sum(h for u,h in self.zeros)==D.degree()
        for a,b,p in rows:
            for u,h in p.complex_roots():self.branch.append(u)
        self.tail=arb(0)
    def local(self,a,d):
        self.steps+=1
        assert a.imag.is_zero() and d.imag.is_zero()
        X=AP([a,d])
        denom=self.D(X).coeffs()
        width=abs(d)
        assert width>0
        shift=0
        distances=[]
        for u,h in self.zeros:
            r=abs(u-a)
            if r.contains(0):
                assert u is a or (r.is_zero() and (a.is_zero() or (a-1).is_zero()))
                shift+=h
            else:distances.append((r,h))
        # Disks with |t| <= A around a, x=a+d*t.
        # Lower bound on |D(a+d*t)/t^shift| by splitting into its linear factors.
        A=arb(2)
        assert ctx.cap>shift
        low=abs(denom[shift])
        assert low>0
        for r,h in distances:
            assert r>A*width
            low*=(1-A*width/r)**h
        assert low>0
        for u in self.branch:assert abs(u-a)>A*width
        s=Jet([]);M=arb(0)
        for n,p in self.N:
            nn=n(X).coeffs();pp=p(X).coeffs()
            assert pp[0].real>0 and pp[0].imag.is_zero()
            s+=Jet(nn)*Jet(pp).sqrt()
            M+=majorant(nn,A)*majorant(pp,A).sqrt()
        v=s/Jet(denom[shift:])
        for i in range(shift):
            assert v[i].contains(0)
            self.bad=max(self.bad,float(abs(v[i]).upper()))
        bnd=width*M/low/A**ctx.cap/((ctx.cap+1-shift)*(1-1/A))
        self.tail+=bnd
        return d*sum((v[j]/(j+1-shift)for j in range(shift,ctx.cap)),acb(0))
    def value(self,n=200,ratio=.31):
        old=ctx.cap
        try:
            self.tail=arb(0)
            ans=super().value(n,ratio)
            assert ans.imag.contains(0)
            return ans.real+arb(0,self.tail.upper())
        finally:ctx.cap=old

def record(params,order=200,dps=150):
    report=dict(inputs=list(map(str,params)),order=order,dps=dps,channels={})
    with ctx.workdps(dps):
        data=shape(*params)
        for ch in ('same','cross','qg'):
            st=time.perf_counter()
            N,D=combined(data,ch)
            val,info=decompose(N,D)
            P=Bounded(val)
            v=P.value(order)
            report['channels'][ch]=dict(ball=v.str(50),tail=P.tail.upper().str(10),steps=P.steps,
                    shortfall=P.bad,seconds=time.perf_counter()-st)
            print(ch,report['channels'][ch],flush=True)
    return report
if __name__=='__main__':
    cases=json.loads((ROOT/'results/v20sing_rrprimitive.json').read_text(encoding='utf-8'))['cases']
    out=dict(scope='Arb enclosures including Taylor truncation for joint r/phi only.',
             coordinates=['z','bx','kx','ky','L','tau'],cases=[])
    for c in cases[:int(sys.argv[1])if len(sys.argv)>1 else 1]:
        row=record(tuple(map(Q,c['inputs'])))
        out['cases'].append(row)
        (ROOT/'results/v20sing_rrbound.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf-8')
