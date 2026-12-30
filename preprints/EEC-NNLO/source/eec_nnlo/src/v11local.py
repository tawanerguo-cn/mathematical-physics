"""Compare all generated dipole insertions with exact four-body rational residues."""
from v11weight import *
from v11col import read,edge,operator,Q
def run():
    from fractions import Fraction
    src=(ROOT/'src/v11weight.cpp').read_text().split('Row value(')[0]
    body=(ROOT/'src/v11weight.cpp').read_text().split('  V accum[6]={};')[1].split('  for(int i=0;i<6;i++){\n    int d=')[0]
    src+='''int main(){
 T X=1,Y=1,edge[6];for(auto &a:edge)std::cin>>a;
 T g=edge[0],b=edge[1],c=edge[2],d=edge[3],e=edge[4],m=edge[5];
 T Z[]={b*e-c*d,g*m-c*d,g*m-b*e};
 V accum[6]={};'''+body+'''
 for(auto &x:accum)for(auto &p:x)for(auto v:p)printf(" %.17g",v);
}'''
    (path/'local.cpp').write_text('#include<iostream>\n'+src)
    subprocess.run(['g++','-I'+str(ROOT/'src'),'-I'+str(path),'-O2','-std=c++17',str(path/'local.cpp'),'-o',str(path/'local')],check=True)
    tab=read()
    cols=['FFF','FFA','FAA','FFf','FAf']
    out={}
    for P in ((5,2,4,7,3,6),(7,4,2,1,8,6)):
        d=np.array(list(map(float,subprocess.check_output([str(path/'local')],input=' '.join(str(v/sum(P))for v in P).encode()).split()))).reshape(6,5,5)
        for ep in (Q(0),Q(1,4),Q(-1,3),Q(-1)):
            t=d@np.array([float(ep**i)for i in range(5)])
            u=np.zeros_like(t)
            for perm in permutations(range(4)):
                o=[edge(perm[i],perm[j])for i,j in pairs]
                w=[Q(P[i],sum(P)) for i in o]
                def mass(m):return sum(q for q,(i,j)in zip(w,pairs)if (m>>i)&(m>>j)&1)
                val={k:sum(p(*w,ep)/prod(map(mass,l))for l,p in row.items()) for k,row in tab.items() if k!='S'}
                for j,h in enumerate(o):
                    for typ in ('RRg','RRq','RRi'):
                        for c,r in operator(typ,j).items():
                            u[h,cols.index(c)]+=float(sum(v*val[k] for k,v in r.items()))/4
            err=np.max(abs(t-u)/(1+abs(u)))
            print(P,ep,err)
            if err>1e-10:print(t-u)
            assert err<1e-10
            out[str((P,str(ep)))]=float(err)
    return out
if __name__=='__main__':
    (ROOT/'results/v11local.json').write_text(json.dumps(run(),indent=1)+'\n')
