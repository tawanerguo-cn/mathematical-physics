from v20jpent_seed import *
from v20rvjet_push import chain,det2,P,degrees,names
from v20rvjet_afinal import inv
class Test:
    def __init__(self,z):
        self.name='h';self.n=z.d
        root=sorted([i for i in z.next if degrees[i][names.index('h')]],key=lambda i:(str(P[i])!='h',str(P[i])))
        self.poles=[P[i]for i in root];self.M=[z.next[i]for i in root]
def probe():
    G=chain(det2(),'YX');T=boundary(2,G)
    xp=Test(G[-1]);W,Y,Z,R=start0(xp,T)
    print(xp.poles,flush=True)
    for M,out in [(xp.M[0],Y),(R,Z)]:
        h0,B=inv(M)
        print('P rank',B.rank(),'index',M.minpoly())
        for i,t in enumerate(out):
            v={str(c):[(i,str(x))for i,[x]in enumerate((B*j).tolist())if x]for c,j in t.items()if B*j}
            print(i,v if i<3 else list(v),flush=True)
if __name__=='__main__':probe()

