"""The ordinary box contribution to the last r pole in FFF minus twice FAA."""
from v20rvjet_bh import *
from v20jpent_rpole import rpole

def input_h(is_h):
    for (p,q,f,x,y,r,v,w,z,g),nu,eta,A,h,c in rpole(4):
        if is_h and not h:continue
        assert w==z==eta==0 and v>=0 and g==1
        # Expand v^n=(y+r)^n in the p reference chart.
        for d in range(v+1):
            yield A,nu,(p,q,f,x,y+d,r+v-d,0,-g),c*comb(v,d)
def apply_h():
    E=HBox()
    T={}
    for is_h in (0,1):
        L=initial(input_h(is_h),0)
        W=spread(L,1)
        for (p,k,g),v in W.items():
            assert k<8
            T[p,k+8*is_h,g]=v
    print('first',summary(T),flush=True)
    Y=polyzero(E,T)
    U=polyone(E,Y)
    V=grouped(2,E,U)
    stash('rH',1,V)
    return V
def solve():
    if not path('rH',1).exists():apply_h()
    K=kernel_h()
    out=merge(compute('rH',1,K))
    print(out)
    (results/'v20rvjet_rpole.json').write_text(json.dumps(out,indent=2,default=str)+'\n',encoding='utf-8')
if __name__=='__main__':solve()

