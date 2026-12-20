"""Generate compact, angularly regular triple-current polynomials in energy ratios and sqrt(u)."""
import v9factor as old
from flint import fmpq_mpoly_ctx
from pathlib import Path
import subprocess,json,os
root=old.root
folder=root/'build'/'v20ang'
lib=folder/('trijet.dll' if os.name=='nt' else 'trijet.so')
ctx=fmpq_mpoly_ctx.get(('r','s','v','c'))
r,s,v,c=ctx.gens()
P=1+r+s
def generate(tag,channel,row):
    key=tag+'_'+channel
    p,d=map(old.read,row)
    maxdeg=max(max(int(t[5]+t[6]) for t,w in poly.terms()) for poly in [p,d])
    def got(poly,kind,degree):
        ans=ctx.constant(0)
        f,g=(v**2,1+v**2-2*v*c) if kind==0 else (1+v**2+2*v*c,v**2)
        for t,w in poly.terms():
            i,j,k,x,y=map(int,t[2:7])
            if int(t[10])!=degree:continue
            ans+=w*(-1)**degree*r**(i+k+y)*s**(j+k)*f**j*g**k*P**(maxdeg-x-y)
        return ans
    ret=[]
    for kind in [0,1]:
        p0,p1=[got(p,kind,i)*v**2*r**2*s**2 for i in [0,1]]
        d0,d1=[got(d,kind,i)*P**2 for i in [0,1]]
        assert not d1 or d1==d0
        if d1:p1-=p0
        common=p0.gcd(p1).gcd(d0)
        a,b,m=p0/common,p1/common,d0/common
        print(kind,key,len(a),len(b),len(m),flush=True)
        assert m.subs({2:0})
        print(m.factor()[0],[(str(r0),d) for r0,d in m.factor()[1]])
        ret.append((a,b,m))
    return ret
names=['FFF_Q','FFA_Q','FFf_Q','FAA_G','FFf_G','FAf_G']
def build():
    folder.mkdir(exist_ok=True,parents=True)
    table=json.loads((root/'results/v9factor.json').read_text(encoding='utf8'))
    dat=[]
    for idx,name in enumerate(names):
        tag,ch=name.split('_')
        for j,(a,b,m) in enumerate(generate(tag,ch,table[tag][ch])):
            for h,p in enumerate([a,b]):
                for k,w in p.terms():
                    assert max(k)<24
                    dat.append([j,idx,h,*map(int,k),str(w.numerator)+'.L/'+str(w.denominator)])
    out=['static constexpr struct {int n,i,h,r,s,v,c;R d;} num[]={']
    for t in sorted(dat):out.append('{'+','.join(map(str,t))+'},')
    (folder/'trijet.h').write_text('\n'.join(out)+'};\n',encoding='utf-8')
    subprocess.run(['g++','-std=c++17','-march=native','-O3','-fno-math-errno','-shared',('-static' if os.name=='nt' else '-fPIC'),'-Ibuild/v20ang','src/v20angtri.cpp','-o',str(lib)],cwd=root,check=True)
if __name__=='__main__':build()
