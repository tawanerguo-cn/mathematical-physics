"""The r-pole contractions 0 and 3 vanish before either energy integration."""
from v20jpent_rpole import rpole
from v20jpent_kummer import angular,proj,write
def proof(i):
    assert i in (0,3)
    j=0 if i==0 else 1
    powers=set()
    for pw,nu,eta,A,h,v in rpole(i):
        p,q,f,x,y,r,L,M,Z,g=pw
        assert g==1 and not eta and A==2
        ns=(f-A,p,q)if i==0 else(p-A,q,f)
        assert sum(ns)<=0
        # At least one 1F1 factor is a polynomial. No exponential term at +infinity
        # can cancel exp(-T). Therefore 1/Gamma(sum(ns)) sets the integral to zero.
        assert any(a==0 and n>=0 for a,n in zip(proj(j),ns))
        assert not angular(j,g,ns)[0]
        powers.add(ns)
    assert len(powers)==8
    return sorted(powers)
if __name__=='__main__':
    for i in (0,3):
        print(i,proof(i))
        write('rpole','cut'+str(i),dict.fromkeys(range(-6,2),0))

