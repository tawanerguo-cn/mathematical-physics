"""Algebraic certificates for the projected matrix and the rationalizing variables."""
from si3scalar import Q,x,y,z,v,s,t,u,ROOT,R,poly,fmpq
import json
NAMES={'x':x,'y':y,'z':z,'x*y*z - x - y + 1':v,'z - 1':z-1,
       'x*z - 1':x*z-1,'y*z - 1':y*z-1,'x^2 - 4*x*y*z + 2*x*y + y^2':(x+y)**2-4*s}
def read():
    M=[[Q(0) for _ in range(5)] for _ in range(9)]
    for ij,(p,d) in json.loads((ROOT/'results/si3matrix.json').read_text())['matrix'].items():
        i,j=map(int,ij.split(','))
        n=Q(R.from_dict({(a,b,c)+(0,)*8:fmpq(x,y) for x,y,a,b,c in p}))
        for f,m in d:n=n/NAMES[f]**m
        M[i][j]=n
    return M
def sym(m):
    def swap(f):
        return R.from_dict({(t[1],t[0])+t[2:]:c for t,c in f.terms()})
    return Q(swap(m.p),swap(m.q))
def main():
    M=read()
    out={}
    def deg(q):
        return min(i[0]+i[1] for i,c in q.terms())
    for i in range(9):
        k=M[i][2]+M[i][3]+M[i][4]*2/(1-s)
        assert k.q.gcd(v.p)==1,(i,k.q.factor())
        for j in range(5):
            a=M[i][j]
            assert a==sym(M[[0,1,2,4,3,5,7,6,8][i]][[0,1,3,2,4][j]])
            if a==0:continue
            d=deg(a.p)-deg(a.q)
            assert d>=-4 and (i!=8 and j!=4 or d>=-2)
            out[f'{i},{j}']=int(d)
    data=dict(symmetry=True,combined_v_poles=[0]*9,chi_order=out)
    print(data)
    (ROOT/'results/si3check.json').write_text(json.dumps(data,indent=2)+'\n')
if __name__=='__main__':main()
