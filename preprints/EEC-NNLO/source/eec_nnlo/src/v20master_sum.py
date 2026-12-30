"""Check all 58 same-quartet first moments via the inclusive v18 unordered trace."""
from v18harmonic import assemble
from v18frobenius import integrals
from v20master_rr import root,ctx,mass,C,R,defaultdict
import json

def check(n=18,r='.019',N=98):
    ctx.prec=207
    table=assemble()
    shapes={u for c,j,u in table}
    out=defaultdict(lambda:[R(0)]*7)
    for i in range(n//2+1):
        b=R(r)*(C(2*i)/n).exp_pi_i()
        h=1+b
        Y=integrals(h,shapes,N)
        factor=((-3*R.const_euler()*b).exp()*h.gamma()**4*(2*h).gamma()
               /(h*(5*h).gamma()*(4*h).gamma()))*mass(h,1,1)/2
        vals=defaultdict(lambda:C(0))
        for (c,k,U),v in table.items():
            vals[c]+=(-b)**k*Y[U]*v
        for c,v in vals.items():
            for j in range(7):
                out[c][j]+=(factor*v*b**(6-j)).real*(1 if i in (0,n//2) else 2)/n
    observed=json.loads((root/'results/v20master_rr.json').read_text(encoding='utf8'))
    ref=observed['results']['all58']['values']
    assert set(ref)==set(out)
    err=max(float(abs(a-R(v))/(1+abs(a))) for c,L in out.items()for a,v in zip(L,ref[c]['M1']))
    return dict(n=n,r=r,N=N,scaled_shift=err,
                M1={k:[a.mid().str(24,radius=False) for a in row]for k,row in out.items()})

if __name__=='__main__':
    record=check()
    print(record['scaled_shift'])
    (root/'results/v20master_sum.json').write_text(json.dumps(record,indent=1)+'\n',encoding='utf8')
