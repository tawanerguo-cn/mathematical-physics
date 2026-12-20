"""Test the two-pole projective residue directly at rational points, then its angular kernel."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(875)
from v20backfan_zero_rr import L,Q,results,gzip,json,permutations
from collections import defaultdict
from mpmath import mp
import re
def readpoly(text):
    out=L.constant(0)
    for word in re.split(r'(?=[+-])',text.replace(' ','')):
        a=word.removeprefix('-').removeprefix('+')
        if not a:continue
        g=L.constant(-1 if word.startswith('-')else 1)
        for u in a.split('*'):
            if u[0] in ('x','p','t'):
                key=u.split('^')
                g*=L.gens()[('x','p','t').index(key[0])]**(int(key[1])if len(key)>1 else 1)
            else:g*=L.constant(Q(u))
        out+=g
    return out
def verify(u,v,t):
    w=1-t;s=(u,v,1-u-v)
    x=(1-w*u,1-w*v,w*(u+v)-1)
    def basis(i):
        Y=1-s[i]-x[i]
        return [s[i],1-s[i],t+w*s[i],1-w*s[i],x[i],Y,Y+t*s[i]]
    B=[[[f**n if f else Q(0)for n in range(-6,11)]for f in sum((basis(i)for i in p),[])+[t,w]]for p in permutations(range(3))]
    rows=defaultdict(Q)
    for c,h,a in map(json.loads,gzip.open(results/'v20backfan_zero.jsonl.gz')):
        if sum(h[k]<0 for k in (6,13,20))<2:continue
        for S in B:
            if any(h[i]!=-1 and not S[i][6] for i in (6,13,20)):continue
            num=Q(a)
            for g,V in zip(h,S):
                if V[6] and g:num*=V[g+6]
            rows[c]+=num/2
    per=[]
    for c,k,N,D,f in json.loads((results/'v20backfan_zero_rr.json').read_text()):
        val=readpoly(N)(u+v,u*v,t)/readpoly(D)(u+v,u*v,t)
        assert rows[c]==val,(c,rows[c],val)
        per.append([c,str(val)])
    a,b,z=[mp.mpf(str(f))for f in (u,v,t)]
    w=1-z;A=1-w*(a+b);d=A-2*z*w*a*b;r=mp.sqrt(A*(A-4*z*a*b))
    f=mp.log((d+r)/(d-r))/r
    j=mp.quad(lambda h:1/(h*h*z*a*(1-w*a)+(1-h)**2*z*b*(1-w*b)+h*(1-h)*d),[0,1])
    assert abs(f/j-1)<mp.mpf('1e-48')
    return dict(s=[str(u),str(v)],t=str(t),coefficients=per,angle=str(f),relative_error=str(abs(f/j-1)))
if __name__=='__main__':
    mp.dps=55
    data=[verify(Q(2,11),Q(3,11),Q(3,7)),verify(Q(1,8),Q(5,8),Q(3,13))]
    print([r['relative_error']for r in data])
    (results/'v20backfan_zero_check.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
