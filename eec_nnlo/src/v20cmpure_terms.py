"""Lower-particle insertions for the C moment. Same regulator as v20pure."""
from v20pure import mp,moment,mul,triple,cauchy,read,np

def operator(b):
    g1=mp.exp(mp.euler*b)*mp.gamma(1+b)
    g2=mp.exp(2*mp.euler*b)*mp.gamma(1+2*b)
    q=moment(b,0,2)
    j=moment(b,1,2)
    p=moment(b,-1,1)
    y=g1*g1/g2
    d=q-g2
    s=2*(y*g1*moment(b,0,1)-g1*j-g2*p/2)
    i=2*g1*(y*g1-g2)
    return [-2*d,-2*g1*g1,d*d+2*(p*q+s-i),4*g1*g1*(j-g2),2*g1**4]

def insertion(source='v20cmmix'):
    L=read('v20cmmix')['L']
    G=read(source)['GF']
    K=cauchy(operator)
    K[2]-=2*triple()
    parts=[mul(h,v)for h,v in zip(K,[*G,*L])]
    return np.sum(parts,axis=0),parts
if __name__=='__main__':
    import sys
    print(insertion(*sys.argv[1:]))

