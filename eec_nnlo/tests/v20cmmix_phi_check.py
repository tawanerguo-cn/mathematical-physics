"""Independent grids for the algebraic azimuth average and the repeated-root shift."""
from v20cmmix_phi import *
def test():
    x=qmc.Sobol(8,scramble=True,seed=24302).random_base2(5)*.8+.1
    for j in range(4):
        x[4*j:4*(j+1),j]=1e-26
    rows=[dict(x=p.tolist(),**integral(p,check=1024))for p in x]
    er=max(d['scaled_error']for d in rows)
    z=np.array([.3+.1j,.3+.1j,.35-.25j,0,.6+.2j,.6+.2j,.6+.2j])
    n=8192;u=np.exp(2j*np.pi*np.arange(n)/n)
    f=1/abs(np.prod(1-z[:,None]*u,axis=0))**2
    v=np.fft.ifft(f)[:33];m=moments(z,32)
    re=max(abs(v-m)/(1+abs(m)))
    print('largest scaled discrepancy',er,'repeated roots',re,'max condition',max(d['condition']for d in rows))
    assert er<1e-9 and re<1e-11
    corners=[interior(p,check=512)for p in x[16:20]]
    assert max(abs(d['value']-d['direct'])for d in corners)<1e-9
    difficult=x[14]
    raw=integral(difficult,check=1024,center=False)
    return dict(rows=rows,maximum=er,shift_error=re,corners=corners,uncentered_case14=raw)
if __name__=='__main__':save('v20cmmix_phi_check',test())
