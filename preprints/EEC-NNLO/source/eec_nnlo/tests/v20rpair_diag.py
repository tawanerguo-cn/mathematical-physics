from v20rpair_euler import *

def exact(A,D,C,H,J,R0,M):
    r,g=gamma([(H,1),(C,2),(R0-H-C,4),(A,3),(D,-1),(R0-H-C+J-A-D-M,3),(A+D+M,2)],
              [(R0,7),(R0-H-C+J,5),(A+D,2)])
    a=r.series(2);f=reg(g)
    return {k:s.expand(sum(a.get(k-j,0)*x for j,x in enumerate(f)))for k in range(-6,1)}
def check():
    G=chain(True,())
    I=Integrals(G,start(G))
    count=0
    for a0 in [(1,1,1,1,5,1,0),(0,1,0,1,4,1,0),(2,0,0,0,3,2,-1),(0,0,0,0,0,0,0),(2,-1,2,0,5,2,-2),(1,0,0,1,1,1,0),(0,1,0,1,4,0,-1)]:
        A,D,C,H,R0,J,M=a0
        ex=[0]*20
        ex[1]=A-1;ex[8]=H-1;ex[15]=-R0;ex[16:]=[C-1,D-1,-J,M]
        T=ematrix(G,{tuple(ex):R(1)},3)
        out0=I.contract(T);out={k-1:v for k,v in out0.items()}
        want=exact(A,D,C,H,J,R0,M)
        diff={k:s.expand(out[k]-v)for k,v in want.items()if s.expand(out[k]-v)}
        assert not diff,(a0,diff)
        count+=1
    return count
if __name__=='__main__':print('exact Gamma tests',check())
