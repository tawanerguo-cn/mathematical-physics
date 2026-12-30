"""Pre-cut reshuffling of the split D weights. No replacement in D40i or A40."""
from v10a_build import build,ROOT,sys
from v6ab_build import functions
import v10a as engine
import numpy as np,ctypes as ct,json
def patch(src,key):
    if key=='ants':
        mark='      s15t3 = omx*s34+omy*s35+omz*s13'
        code=mark+'\n      epsmap=min(s13,s14,s15,s34,s35,s45)**2'
        for v in 's13t5 s34t5 s34t1 s45t1 s45t3 s15t3'.split():
            code+=f'\n      {v}=max({v},epsmap)'
        for name in ['D40a','D40c']:
            f=functions('core/ants.f',name)
            assert src.count(f)==1 and f.count(mark)==1
            src=src.replace(f,f.replace(mark,code))
        return src
    assert key=='spin' and src.count('if(cuts){')==1
    return src.replace('if(cuts){','''Real ms=min({s[i][j],s[i][k],s[i][l],s[j][k],s[j][l],s[k][l]});
   if(cuts && h>=ms*ms){''')
def probe(L,q):
    v=np.zeros(8,np.longdouble);u=np.ascontiguousarray(q,np.longdouble)
    L.probe(ct.c_void_p(u.ctypes.data),ct.c_void_p(v.ctypes.data))
    return np.array([v[0],v[0]+v[5]],float)
def check():
    from v10a_repair import axis,centre,point
    old=engine.lib(16,0)
    engine.WORK=ROOT/'build/fix10';engine.lib.cache_clear()
    new=engine.lib(16,0)
    rows=[]
    for w in axis:
        for j in (5,7,9,11,13):
            h=10.**(-j)
            q=[centre(point(h,2*np.pi*(n+.33)/32,w)) for n in range(32)]
            z=h*np.array([np.r_[probe(old,p),probe(new,p)] for p in q])
            rows.append(dict(w=w,h=h,mean=z.mean(0).tolist(),peak=np.max(abs(z),0).tolist()))
            print(w,h,z.mean(0),abs(z[:,-1]).max())
    return rows
if __name__=='__main__':
    if len(sys.argv)>1:
        build(int(sys.argv[1]),int(sys.argv[2]),patch)
    else:
        rows=check()
        (ROOT/'results/v10fix.json').write_text(json.dumps(rows,indent=1)+'\n')
