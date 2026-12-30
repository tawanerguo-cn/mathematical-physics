"""Small deterministic checks of the finite blocks used in v20ident.md."""
from v20ident import *
import sys
def ladder(z=.5,mode=DEFAULT,powers=(10,11,12,13,14),*,legacy=False):
    x=halton(1,1+2**max(powers))
    U=local(x,z,mode,legacy=legacy)
    V=lower(x,z,mode)
    out=[]
    for n in powers:
        N=2**n;M=2**(19+n/16)
        s=U[:N]+V[:N]
        clipped=np.clip(s,-M,M)
        length=int(np.ceil((18+n)*np.log(2)/(-np.log(z))))
        T=matching(np.zeros(4),hard_series(z,length),mode)[1]
        total=clipped.mean(0,dtype=np.longdouble).astype(float)+T
        out.append(dict(n=n,local_mean=U[:N].mean(0).tolist(),E4_mean=V[:N].mean(0).tolist(),
                        E3=T.tolist(),clip_count=int(np.count_nonzero(s!=clipped)),total=total.tolist()))
        print(mode,n,total,flush=True)
    return out
if __name__=='__main__':
    legacy='--legacy'in sys.argv
    out={'z':.5,'radial_transport':not legacy,'default_mode_140':ladder(legacy=legacy),
         'alt_mode_45':ladder(mode=45,powers=(11,12,13),legacy=legacy),
         'note':'Individual finite Halton sums, diagnostic only. No bound on truncation error.'}
    if '--save'in sys.argv:
        name='v20ident_series.json'if legacy else 'v20ident_corrected_series.json'
        (root/'results'/name).write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')

