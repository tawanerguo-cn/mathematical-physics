"""Frame transfer tested by an independent solid-angle integral."""
from v9a_poles import setup,s,combine,np,ROOT
from scipy.special import spence
from scipy.integrate import quad
import json
def check(ang):
    I,K,G,L=setup(ang);m,n=combine(I,G,K)
    Q=I+K+G+L
    axis=Q[:3]/np.linalg.norm(Q[:3]);S=s(I,K)
    def Z(i,j):return s(i,j)/(4*i[3]*j[3])
    def h(i):return (1-i[:3]@axis/i[3])/2
    edges=[(m,n,1),(I,K,-1),(m,L,-1),(n,L,-1),(I,L,1),(K,L,1)]
    def radial(u):
        v=0.
        for i,j,sign in edges:
            a,b=h(i),h(j)
            z=Z(i,j)
            pa,pb=abs(u-a),abs(u-b)
            d=(u+a-2*u*a)*(u+b-2*u*b)+pa*pb-2*u*(1-u)*(a+b-2*a*b-z)
            v+=sign*z*((u+a-2*u*a)/pa+(u+b-2*u*b)/pb)/d
        return v*np.log(np.sqrt(S)*(Q[3]-(1-2*u)*np.linalg.norm(Q[:3])))
    def d(x):return np.log(x)**2/2+spence(x)
    want=sum(sign*(d(Z(i,j))-d(s(i,j)/(s(i,Q)*s(j,Q)))+np.log(Z(i,j))*np.log(S)) for i,j,sign in edges)
    x,w=np.polynomial.legendre.leggauss(120)
    g=sorted({0.,1.,*[round(h(i),13)for i in(I,K,m,n,L)]})
    val=sum((b-a)/2*(w@radial((a+b+(b-a)*x)/2)) for a,b in zip(g,g[1:]))
    print(ang,want,val)
    assert abs(want-val)<1.e-8
if __name__=='__main__':
    for a in (.6,1.3,2.2):check(a)
    def read(z):return json.loads((ROOT/f'results/v17a{z}.json').read_text())
    pair=read('_pair')
    data=read('')
    assert abs(data['mean'][4][1]-pair['mean'][2])<4*np.hypot(data['se'][4][1],pair['se'][2])
    raw=read('_match')
    assert np.max(raw['data'][-1]['errors'])<1.e-7 and raw['symbolic_A40']==['0','0']
    assert abs(np.array(read('_angle')['scaled_log_diff'])).max()<.08
