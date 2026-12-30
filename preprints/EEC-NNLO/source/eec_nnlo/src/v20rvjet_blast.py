"""Last ordinary boxes in the independent FAA direction, p and r poles."""
from v20rvjet_bq import *
from v20rvjet_bh import kernel_h
from v20jpent_last import last
def pref(h):
    for (p,q,f,x,y,r,v,w,z,g),nu,eta,A,T,c in last(4,1):
        if h and T!=h:continue
        assert w==z==eta==0 and v>=0 and g==1
        for i in range(v+1):
            U=(p,q,f,x,y+i,r+v-i,0,-1)
            yield A,nu,U,c*comb(v,i)
def qsource(j):
    for (p,q,f,x,y,r,v,w,z,g),nu,eta,A,T,c in last(4,0 if j==2 else 2):
        assert T=='p' and w==-1 and z==eta==0 and g==1
        for i in range(v+1):
            yield A,nu,(q,p,f,x,r+i,y+v-i,w,-1),c*comb(v,i)
def qsolve(j):
    tag='lastq'
    if not path(tag,j).exists():
        E=QBox(j)
        D=initial(qsource(j),1)
        T={}
        for (p,k,g),w in spread(D,j).items():
            i=base_angle.basis(j).index(k//4)*4+k%4
            P=add(p,(0,0,0,0,-1,0)+len(p[6:])*(0,))
            T[P,i,g]=w
        Y=polyzero(E,T)
        for (p,k,g),w in list(Y.items()):Y[p,k+20,g]=w
        Z=polyone(E,Y)
        D=grouped(2,E,Z)
        E.clear()
        stash(tag,j,D)
    return compute(tag,j,kernel_q(j))
def rsolve():
    tag='lastr'
    if not path(tag,1).exists():
        E=HBox();T={}
        for i,h in enumerate((0,'r')):
            D=initial(pref(h),0)
            for (p,k,g),w in spread(D,1).items():
                assert k<8
                T[p,k+8*i,g]=w
        Y=polyzero(E,T)
        Z=polyone(E,Y)
        D=grouped(2,E,Z)
        E.clear();stash(tag,1,D)
    return compute(tag,1,kernel_h())
def savepart(tag,D):
    print(tag,D,flush=True)
    (results/f'v20rvjet_last_{tag}.json').write_text(json.dumps(D,indent=2,default=str)+'\n',encoding='utf8')
if __name__=='__main__':
    savepart('q2',qsolve(2))
    savepart('q1',qsolve(1))
    savepart('r',rsolve())

