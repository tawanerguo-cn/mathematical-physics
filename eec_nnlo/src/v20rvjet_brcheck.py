"""Check constant parts of the residual box in two inequivalent reference charts."""
from v20rvjet_bpoly import *
from v20rvjet_bsix import kernel6
from v20rvjet_bhsolve import input_h
from v20jpent_rpole import rpole

def flip_h():
    for (p,q,f,x,y,r,v,w,z,g),nu,eta,A,h,c in rpole(4):
        assert w==z==eta==0 and v>=0 and g==1
        yield A,nu[::-1],(f,q,p,r,y,x,v,-g),c
def reduce(entries0,tag):
    E=PolyBox(1,0)
    T=spread(initial(entries0,0),1)
    W=polyzero(E,T)
    Y=polyone(E,W)
    Z=grouped(2,E,Y)
    E.clear()
    stash(tag,1,Z)
def run():
    reduce(input_h(0),'rpconstp')
    reduce(flip_h(),'rpconstf')
    K=kernel6(1,0)
    A=compute('rpconstp',1,K)
    B=compute('rpconstf',1,K)
    assert merge(A)==merge(B)
    D=json.loads((results/'v20rvjet_rpole.json').read_text(encoding='utf-8'))
    H=merge({int(i):s.sympify(x)for i,x in D.items()},{i:-x for i,x in A.items()})
    out=dict(identical_unit_in_two_charts=merge(A),H_minus_one=H)
    print(out)
    (results/'v20rvjet_rpole_check.json').write_text(json.dumps(out,indent=2,default=str)+'\n',encoding='utf-8')
if __name__=='__main__':run()

