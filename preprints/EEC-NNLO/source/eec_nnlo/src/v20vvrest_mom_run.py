"""Full-colour logarithmic spectral moments with uncorrected comparison."""
from v20vvrest_mom import *
from v20vvrest_fast import kernel
from v20vvrest import RES,COLORS
from v20virt_gpl import evaluate as ct_gpl
from hashlib import sha256
from time import perf_counter
import json

def integrate(z,n,m,face_n,face_m,verbose=False,cutoff_level=0):
    start=perf_counter()
    corrected,plain=(2,1,2),(0,0,0)
    primary=[];secondary=[];guards=[]
    a=kernel();b=kernel(mixed=True);c=kernel(quad=True)
    for part in range(6):
        pts,w=nodes(z,part,n,m,corrected,cutoff_level=cutoff_level)
        v,w0=nodes(z,part,n,m,plain,cutoff_level=cutoff_level)
        S,U=angular_data(z,part,*pts,'hard')
        F=faces(z,part,pts)
        hard=a(S)
        term=hard*U[...,None]+F
        with np.errstate(invalid='ignore'):
            vals=(term*w[...,None]).sum(axis=-2)
            peak=np.max(abs(vals),axis=-1)
        i,j,k=np.indices(peak.shape)
        special=((i==0)&((j==0)|(k==0))) if part<5 else np.zeros_like(peak,dtype=bool)
        if part in (0,1,4,5):special|=(j==0)&(k==0)
        special|=~np.isfinite(peak)|(peak>80*(6/n)**3)
        if int(special.sum())>max(100,n*n*2):raise ArithmeticError('too many flagged groups')
        ix=np.nonzero(special)
        example=np.unravel_index(np.nanargmax(peak),peak.shape)
        if len(ix[0]):
            repaired=b(S[ix])
            comb=repaired*U[ix][...,None]+F[ix]
            diff=np.nansum((comb-term[ix])*w[ix][...,None],axis=(0,1))
            term[ix]=comb
            hard[ix]=repaired
        else:diff=np.zeros(6)
        # Full quadruple check of triple lower corners and raw peak groups.
        pin=((i==0)&(j==0)&(k==0))
        pin[example]=True
        pin|=~np.isfinite(term).all(axis=(-2,-1))
        xx=np.nonzero(pin)
        full=c(S[xx])
        delta=(full-hard[xx])*(w[xx]*U[xx])[...,None]
        term[xx]=full*U[xx][...,None]+F[xx]
        assert np.isfinite(term).all()
        P=(term*w[...,None]).sum(axis=(0,1,2,3))
        Q=(term*w0[...,None]).sum(axis=(0,1,2,3))
        primary.append(P);secondary.append(Q)
        guards.append(dict(mixed_groups=int(special.sum()),mixed_shift=diff.tolist(),
            peak=list(map(int,example)),quad_groups=int(pin.sum()),
            quad_shift=np.nansum(delta,axis=(0,1)).tolist(),quad_abs=np.nansum(abs(delta),axis=(0,1)).tolist()))
        if verbose:print(part,np.round(P,6),round(perf_counter()-start,2),flush=True)

    surface=face_integral(z,face_n,face_m,plain,(2,1.5,3),cutoff_level)
    CT=ct_gpl(str(z))
    def combine(p):return np.sum(p+surface,axis=0)-np.sum(CT,axis=0)
    val=combine(primary)
    alt=combine(secondary)
    if verbose:print('H4',n,m,np.round(val,8),'unmodified',np.round(alt,8),flush=True)
    return dict(z=z,order=[n,m],face_order=[face_n,face_m],log_modes=corrected,cutoff_level=cutoff_level,
       point_count=n**3*2*m*6,guards=guards,
       H4=val.tolist(),H4_plain=alt.tolist(),bulk=np.array(primary).tolist(),
       plain=np.array(secondary).tolist(),surfaces=surface.tolist(),ct=CT.tolist())

def orders(level):
    if not isinstance(level,int)or level<0:raise ValueError('nonnegative integer level')
    if level==0:return (6,4,14,8)
    return tuple(k*2**(level-1)for k in (8,5,18,10))

def evaluate(z,level=0,cutoff_level=0):
    """Six non-singlet H4 coefficients. Level 0 and 1 midpoint data are cached.

    Beyond the first two levels cost grows as 16**level. A single floating
    truncation is an approximation, not a precision guarantee.
    """
    z=float(z)
    if not 0<z<1:raise ValueError('open angle required')
    n,m,N,M=orders(level)
    snap=RES/f'v20vvrest_mom_{z}_{n}_{m}.json'
    if z in (.25,.5,.75) and level<=1 and cutoff_level in (0,None)and snap.exists():
        return np.array(json.loads(snap.read_text(encoding='utf8'))['H4'])
    return np.array(integrate(z,n,m,N,M,cutoff_level=cutoff_level)['H4'])

def output(z,n,m,N,M):
    q=integrate(z,n,m,N,M,True)
    q['description']='Finite truncation only. Three lower-dimensional faces separated. Corrected and plain use the same physical hard points. Numerical guards are not bounds.'
    q['colors']=COLORS[:6]
    q['kernel_sha256']=sha256((RES/'v20virt_blocks.json.gz').read_bytes()).hexdigest()
    (RES/f'v20vvrest_mom_{z}_{n}_{m}.json').write_text(json.dumps(q,indent=1,allow_nan=False)+'\n',encoding='utf8')
    return q
if __name__=='__main__':
    import sys
    if len(sys.argv)>1:output(float(sys.argv[1]),*map(int,sys.argv[2:]))
    else:
        for u in [(6,4,14,8),(8,5,18,10)]:output(.5,*u)
