"""Direct complex-circle evaluation of selected joint Laurent summands."""
from v20vvbulk_series import *
from mpmath import mp
def verify():
    samples=json.loads((root/'results/v20vvbulk_series_test.json').read_text(encoding='utf-8'))['samples']
    rows=[]
    with mp.workdps(75):
        n=48;r=mp.mpf(1)/64
        def num(x):return mp.mpf(int(x.p))/int(x.q)
        for h in samples:
            v=dict(P={c:Poly(list(map(Q,x)))for c,x in h['coeffs'].items()},shift=h['shift'],arg=Q(h['arg']),paired=h['paired'])
            exact=coefficients(v,72)
            p=int(v['paired']);delta=num(v['arg'])
            out={c:[0]*len(Y)for c,Y in exact.items()}
            for j in range(n):
                b=r*mp.exp(2j*mp.pi*j/n)
                common=mp.exp(-3*mp.euler*b)*mp.cos(mp.pi*b)*mp.gamma(1-b)*delta**b
                common*=mp.gamma(1+b)**(2*p)/((1+b)*mp.gamma(1+2*b)**(1+p)*mp.pi)
                for c,P in v['P'].items():
                    val=common*mp.fsum(num(y)*b**i for i,y in enumerate(P.coeffs()))
                    for k in range(len(out[c])):out[c][k]+=val/(n*b**k)
            err=max(abs(y-x)/(1+abs(x))for c in exact for x,y in zip(exact[c],out[c]))
            assert err<mp.mpf('1e-56')
            rows.append(dict(k=h['k'],scaled_error=mp.nstr(err,10),shift=h['shift'],
                  coefficients={c:[mp.nstr(x,35)for x in values]for c,values in exact.items()}))
    print([s['scaled_error'] for s in rows])
    (root/'results/v20vvbulk_series_local.json').write_text(json.dumps(rows,indent=2)+'\n',encoding='utf-8')
if __name__=='__main__':verify()
