"""The t=0 tangential projection. Physical endpoint powers are nonzero.
Eliminate the corresponding simple pole on the nonzero generalized
eigenspaces without forming a dense 882-dimensional inverse.
"""
import math
from v20jettwin_107reduce import *
from flint import fmpz_mat as ZMat
from scipy.sparse import csr_matrix
import numpy as np
def read_t(ci):
    C=defaultdict(lambda:defaultdict(dict))
    for i,j,k,poly in json.loads((results/f'v20jettwin_107_c{ci}.json').read_text(encoding='utf8')):
        for n,v in enumerate(poly):
            if Q(v):C[n][i,j][k]=Q(v)
    return C
def decomp(M):
    from scipy.sparse.csgraph import connected_components
    a=csr(M);n,ids=connected_components(a,connection='strong')
    E=Counter()
    for i in range(n):
        B=a[ids==i,:][:,ids==i]
        for p,k in ZMat(B.toarray().tolist()).charpoly().factor()[1]:
            assert p.degree()==1 and p[1]==1
            E[-int(p[0])]+=k
    return E
def act(v,M):
    ans=[0]*882
    for i,x in enumerate(v):
        if x:
            for j,c in M.get(i,{}).items():ans[j]+=x*c
    return ans
def normalize(d,v):
    g=math.gcd(d,*v)
    return d//g,[x//g for x in v]
def inverse(v,M,ev):
    # u=v-W M, W maps the residue to the nonzero subspace.
    u=v;w=[0]*len(v);d=1
    for _ in range(8):
        for k in ev:
            if not k:continue
            w=[k*y+x for x,y in zip(u,w)]
            u=[k*y-x for x,y in zip(act(u,M),u)]
            d*=k
        z=u
        for _ in range(5):
            z=act(z,M)
            if not any(z):break
        else:continue
        assert all(a*d==x+y for a,x,y in zip(v,u,act(w,M)))
        return d,u,w
    raise ValueError('nonzero spectrum')
def csr(M):
    a=[(i,j,v)for i,row in M.items()for j,v in row.items()]
    return csr_matrix(([v for i,j,v in a],([i for i,j,v in a],[j for i,j,v in a])),shape=(882,882),dtype=np.int64)
def project(colors=(0,1,2)):
    M=connection()[2];ev=decomp(M[0]);print('spectrum',ev,flush=True)
    out={}
    for ci in colors:
        for n,weights in read_t(ci).items():
            den=math.lcm(*(int(x.q)for v in weights.values()for x in v.values()))
            a={k:[int(v.get(j,0)*den)for j in range(882)]for k,v in weights.items()}
            d,u,w=inverse(a[0,0],M[0],ev)
            found={}
            for j,m in enumerate(M):
                if j==0:found[0,0]=u;continue
                v=act(w,m)
                for k,y in enumerate(((1,),(1,),(1,),(1,2),(0,2))[j]):
                    C=a.get((j,k),[0]*882)
                    found[j,k]=[d*x-y*z for x,z in zip(C,v)]
            for key,row in found.items():
                if any(row):out[ci,n,*key]=normalize(d*den,row)
    return out

def boundary_vectors():
    # Basis directions at t=1. h roots 1+t and (1+t)/t both become 2.
    out={}
    for k in range(2):
        par=[1,0,1]if k==0 else [0,1,0]
        for v in range(3):
            n=([7,9,0,0,0,0,0],[0,0,1,3,1,3,0],[0,-9,0,0,0,0,0])[v]
            for a,j in enumerate((0,1,4,2,2,3)):
                z=out.setdefault((k,v,j),np.zeros(882,dtype=np.int64))
                for i,y in ((3,1),(4,-1)):
                    z[a*147+i*21:a*147+i*21+21]=np.kron(n,par)*y
    return out
def save():
    tic=perf_counter();T=project()
    print('row count',len(T),Counter((i,k)for c,n,i,k in T))
    print('max bits',[(n,max(abs(u).bit_length()for k,(d,v)in T.items()if k[1]==n for u in v))for n in range(7)],flush=True)
    D=[[list(k),d,v]for k,(d,v)in T.items()]
    (results/'v20jettwin_107_project.json').write_text(json.dumps(D,separators=(',',':'))+'\n',encoding='utf-8')
    print('project',round(perf_counter()-tic,2),flush=True)
if __name__=='__main__':save()
