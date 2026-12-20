"""Independent all-beta checks on two three-propagator central families."""
from v20rfseven_guard import install
if __name__=='__main__':install(858)
from v20backrrone_gamma import *
from v20backgap12_gauss import families,H,tag
from itertools import permutations

def build(rows,f):
    h=H(f)
    isC=f==(0,1,14)
    T=defaultdict(lambda:P([]))
    for col,R,u,v,w,z in h.basis(rows):
        assert not w[2]and not (w[4]and w[6]),w
        assert min(w[4],w[6])<0
        for (i,j,m,n,l),q in z.terms():
            m,n=int(m)-u,int(n)-u
            i,j=int(i)+1+w[1],int(j)+1+w[3]
            # V=A*l3+B*l1*l3+C*l1.
            #  A4: (A,B,C)=(r,1,s); C1: ((r+s)^2,r,s).
            #  l1^m l3^n / V^v integrates to A^(m-v) C^(n-v) B^(v-m-n) times Gamma factors.
            if isC:i+=v-m-n-u
            else:i+=m-v
            j+=n-v
            k=w[5]+(2*(m-v)if isC else 0)
            g=(u,R,v-m,v-n,m+n-v)
            T[col,g,i,j,k,w[4],w[6]]+=P([0]*int(l)+[q])
    return {key:p for key,p in T.items()if p}
@cache
def trans(g):
    u,R,m,n,h=g
    return at(gamma(2,((u,-2,0),(m,1,0),(n,1,0),(h,1,0)),((1-R,3,0),)),0)
@cache
def radial(c,i,j,k,p,q):
    # r^i s^j (r+s)^k (1+s)^p (1+r+s)^q [r/(r+s)]^(c*b).
    ans=ZERO
    for a,t in permutations((-2,3,-1),2):
        u=gamma(1,((i+j+k,0,a+t),(-i-j-k-p-q,0,-a-t)),((-p-q,0,0),))
        if not p:
            v=gamma(1,((i,c,a),(j,0,t)),((i+j,c,a+t),))
        else:
            v=gamma(1,((i,c,a),(-i-k,0,-a)),((-k,c,0),))
        ans+=at(mul(u,v),0)/6
    return ans
def evaluate(data):
    trans.cache_clear();radial.cache_clear()
    o=defaultdict(lambda:P([]))
    for (k,f),rows in data.items():
        for (col,g,i,j,l,p,q),coef in rows.items():
            o[k,tag(f),col]+=jet(coef*trans(g)*radial(2*int(f[2]==14),i,j,l,p,q))
    return o

def run():
    D={}
    for k in (2,3):
        fam=families(k)
        for f in ((0,1,3),(0,1,14)):
            D[k,f]=build(fam[f],f)
            print(k,tag(f),len(D[k,f]),flush=True)
    out=[]
    for i,j in ((0,0),(1,0),(-1,0),(0,1)):
        zetas(i,j)
        out.append(evaluate(D))
    R={}
    for name in ('A1_A2_A4','A1_A2_C1'):
        R[name]=results_table([defaultdict(lambda:P([]),{(k,c):v for (k,t,c),v in g.items()if t==name})for g in out])
    (results/'v20backrrone_A4C1.json').write_text(json.dumps(R,indent=1)+'\n',encoding='utf8')
    return R
if __name__=='__main__':run()
