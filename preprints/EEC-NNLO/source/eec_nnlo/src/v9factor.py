"""Factor the triple-collinear tensor after spin average and isolate pair poles."""
from v9triple import *
import re
def read(p):
    if p=='0':return O
    d={}
    for t in p.replace(' ','').replace('-','+-').split('+'):
        if not t:continue
        k=[0]*11;v0=1
        if t.startswith('-'):v0=-1;t=t[1:]
        for w in t.split('*'):
            if w[0].isdigit():v0*=Q(w)
            else:
                j,_,n=w.partition('^')
                k['uvabcxyHJKe'.index(j)]=int(n or 1)
        d[tuple(k)]=v0
    return T.from_dict(d)
def hard(i,j,k):return (1-e)*i*(2*i*(i+j+k)+(1-e)*(j*j+k*k)-2*e*j*k)
def factorize(p,d):
    if not p:return [(O,I)]*2
    dh=tuple(next(iter(d.terms()))[0][7:10])
    assert all(t[7:10]==dh for t,w in d.terms())
    p*=prod(t**(1-j) for t,j in zip((H,J,K),dh))
    d=d.subs({7:1,8:1,9:1})*2*(1-e)
    sel=lambda i:T.from_dict({t[:7]+(0,0,0)+t[10:]:w for t,w in p.terms() if t[i]==3})
    q=sel(7);g=sel(9)
    assert 2*(1-e)*p==q*(hard(H,J,K)+hard(J,H,K))+g*hard(K,H,J)
    out=[]
    for t in (q,g):
        h=t.gcd(d)
        out.append((t/h,d/h))
    return out
def run():
    raw=json.loads((root/'results/v9triple.json').read_text())
    out={}
    for name,w in raw.items():
        p,d=map(read,w['mean'])
        tab=factorize(p,d)
        out[name]={}
        for key,(t,r) in zip(('Q','G'),tab):
            if not t:continue
            log(name,key,len(t),len(r),[(str(z),q)for z,q in r.factor()[1]])
            out[name][key]=[str(t),str(r)]
    return out
if __name__=='__main__':
    (root/'results/v9factor.json').write_text(json.dumps(run(),indent=1)+'\n')
