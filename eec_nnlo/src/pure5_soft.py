"""Single-unresolved tests against lower multiplicity currents in four dimensions."""
from pure5_bg import *
from singlet_born import sample as event4
import json

def run():
    hard=event4(17)
    words=[(2,3),(3,2)]
    H,w=gram(hard,words=words)
    out={'seed':17,'ward4':float(w),'soft':{},'qg':{}}
    for tau in (1.e-2,1.e-4,1.e-6,1.e-8):
        k=tau*np.r_[1.,np.array([1.,-2.,3.])/np.sqrt(14.)]
        p=np.vstack((hard,k))
        W,_=gram(p,ward=False)
        def soft(i,j):return 2*dot(p[i],p[j])/(dot(p[i],k)*dot(p[j],k))
        v=[]
        for i,a in enumerate(orders):
            m=(0,)+a+(1,);l=m.index(4);b=words.index(tuple(c for c in a if c!=4))
            v.append(W[i,i]/(H[b,b]*soft(m[l-1],m[l+1]))-1)
        out['soft'][str(tau)]={'ordered':v,'abelian':W.sum()/(soft(0,1)*H.sum())-1}
    u=.37
    e=hard[0,0];n=hard[0,1:]/e
    h=pol(hard[0])[0][1:]
    for theta in (.05,.005,.0005,.00005):
        q=u*e*np.r_[1,np.cos((1-u)*theta)*n+np.sin((1-u)*theta)*h]
        k=(1-u)*e*np.r_[1,np.cos(u*theta)*n-np.sin(u*theta)*h]
        p=np.vstack((q,hard[1:],k))
        W,_=gram(p,ward=False)
        factor=(1+u**2)/(1-u)/dot(q,k)
        v=[W[i,i]/(factor*H[words.index(a[1:]),words.index(a[1:])])-1 for i,a in enumerate(orders) if a[0]==4]
        out['qg'][str(theta)]={'ordered':v,'abelian':W.sum()/(factor*H.sum())-1}
    for label,limit in [('soft',1.e-6),('qg',.002)]:
        for k,r in out[label].items():
            err=max(map(abs,r['ordered']+[r['abelian']]))
            print(label,k,err)
        assert err<limit
    (ROOT/'results/pure5_soft.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':run()
