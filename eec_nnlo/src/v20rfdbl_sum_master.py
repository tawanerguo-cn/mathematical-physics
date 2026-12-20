"""The additional linear master (x+y)/T times the parallel density."""
import v20rfdbl_parallel as rays
import v20rfdbl_terminal as terminal
import v20rfdbl as core
from unittest.mock import patch
from v20jetdbl_walk import initial as original
from v20rayform import Mat,Set
from v20rfguard import guard
import v20jetdbl_poly as common
rational0=common.rational

def rational(L,A):
    K,h,P=rational0(L,A)
    # Collect positive affine x factors into the numerator before the Taylor split.
    for i,f in enumerate(K.keys):
        poly=common.pol(f)
        if h[i]<=0 or not poly.degrees()[0]:continue
        a=poly.derivative(0).project_to_context(common.Y)
        z=poly.subs({'x':0}).project_to_context(common.Y)
        for _ in range(h[i]):
            Y=[{}for j in range(len(P)+1)]
            for j,w in enumerate(P):
                if z:common.plusmat(Y[j],w,z)
                if a:common.plusmat(Y[j+1],w,a)
            P=Y
        h[i]=0
    return K,h,P

def initial():
    D,_=original(rays.K)
    # (x+y)/T=1/(1+R+S): p is absent after the g primitive.
    c,h=Set(D).product([(a,p+d)for (a,p,z),d in zip(rays.raw(),
           (1,1,1,1,0,0,0,1,0,0,0,-1,0,0,0),strict=True)])
    return D,{h:Mat([[c]]+[[0]]*rays.K)}

def output(n,tag,ext='json'):
    return core.filename(n,tag.replace('parallel','sumtop'),ext)

def save(n,tag,v):
    return core.save(n,tag.replace('parallel','sumtop'),v)

def run(stages):
    with patch.object(common,"rational",rational),patch.multiple(rays,initial=initial,filename=output),patch.multiple(terminal,filename=output,save=save):
        if set(stages)&{'x','y'}:rays.run(stages)
        if 'z'in stages:terminal.contract()
        if 'finish'in stages:terminal.finish()

if __name__=='__main__':
    import sys
    guard(930)
    run(sys.argv[1:]or ['x','y','z','finish'])

