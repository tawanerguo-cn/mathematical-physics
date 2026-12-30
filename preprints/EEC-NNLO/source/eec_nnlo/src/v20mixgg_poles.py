"""Independent pole assembly for FFA GG in the disk regulator."""
from v20mixgg_faces import pure,soft_base,ROOT,np,json
from v20pure import tree,cauchy,mp
from functools import lru_cache

def latest(pattern):
    p=max((ROOT/'results').glob(pattern),key=lambda x:int(x.stem.split('_')[-1]))
    return json.loads(p.read_text(encoding='utf8')),p.name
def prod(*terms):
    out=[1.]
    for t in terms:out=np.convolve(out,t)[:4]
    return out

@lru_cache(None)
def factors(z):
    def pg(b,k):return sum(tree(mp.mpf(z),b,k,True)[1:])
    def row(b):
        s=2*b
        Q=mp.beta(1-b,1+b)+mp.beta(3-b,1+b)
        Q0=mp.beta(1,1+b)+mp.beta(3,1+b)
        Bg=mp.beta(1+s,s)-2*mp.beta(2+s,1+s)+mp.beta(3+s,2+s)
        return [pg(b,0),pg(b,1),Q,Q0,s*16**b*Bg]
    return cauchy(row,n=16,radius='.012',dps=32,count=4)
def assemble(z,tri,mode=0):
    T,T1,Q,Q0,C=factors(z)
    two=2**np.arange(4)
    F=pure(z)[1:]
    A,pathA=latest(f'v20mixfour_{z}_*.json')
    G,pathG=latest(f'v20mixasym_{z}_*.json')
    pg=np.array(A['parts'][0][1][:4])
    ag=np.array(G['GG'][1:])
    soft,_=soft_base(z)
    exact2=[2*T[0],2*F[1]+soft[1]+4/3*(.5*(5*T[1]-4*T1[1])-13/12*T[0])]
    col=prod(C,ag)*2
    odd=prod(Q,pg-prod(C,two*T))
    even0=-prod(T,C,two*Q)/2
    rem=np.array([0.,0.,-8*np.log(2)*(F[1]-prod(Q0,T1)[1]),0.])
    subtotal=col+odd+even0+soft+rem
    tab=dict(z=z,GA=pathA,GF_asym=pathG,T=T,T1=T1,Q=Q,Q0=Q0,C=C,
             col=col,odd=odd,even_overlap=even0,ij=soft,soft_remainder=rem,
             closed_poles=exact2)
    tr=prod(T,tri)
    vals=(subtotal+tr)[:3]
    tab.update(triple=tr,total=vals,closed_residual=vals[:2]-exact2)
    assert np.max(abs(vals[:2]-exact2))<1e-4
    if mode:print(tab,flush=True)
    return {k:(v.tolist()if isinstance(v,np.ndarray)else v)for k,v in tab.items()}

if __name__=='__main__':
    import sympy as sp
    file=ROOT/'results/v20mixweighted.json'
    tri=[float(sp.sympify(v))for v in json.loads(file.read_text(encoding='utf8'))['values']][-4:]
    print('TR',tri,flush=True)
    table={}
    for z in (.25,.5,.75):
        table[str(z)]=assemble(z,tri,mode=1)
    (ROOT/'results/v20mixgg_poles.json').write_text(json.dumps(table,indent=1,allow_nan=False)+'\n',encoding='utf8')
