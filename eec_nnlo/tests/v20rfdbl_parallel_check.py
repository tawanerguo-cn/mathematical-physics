"""Independent E,F endpoint test of the two leading parallel coefficients."""
from v20jetdbl_residue import coeff,sy
from v20rfdbl import save,load,filename

def weighted(R,L,order,sign=-1):
    def term(k):
        shifted=dict(R)
        shifted[k]=shifted.get(k,0)+1
        shifted[15]=shifted.get(15,0)-1
        return coeff(shifted,L,order)
    return tuple(sy.expand(v+sign*w)for v,w in zip(term(1),term(2)))

def check(order=0,parity=-1):
    p,u,dp,v=weighted({1:1,2:2,10:-1,6:-1,14:-1},{1:1,2:1,4:1,8:1,15:-4},order,parity)
    assert p==0 and dp==0
    group=[
        (1,{1:1,2:2,10:-1,8:-1,6:-1},{1:1,6:2,4:-1,2:-1,7:-1}),
        (-1,{1:1,2:2,10:-1,8:-1,14:-1},{1:1,14:2,4:-1,10:-1,15:-1}),
        (1,{1:1,2:2,10:-1,8:-1,5:-1},{2:1,15:1,7:-1,10:-1})]
    # The third logarithm is y total/[(x+y+r)(y+s)].
    val=2*v-u
    pole=0
    for sign,R,L in group:
        _,_,s,t=weighted(R,L,order,parity)
        pole+=sign*s;val+=2*sign*t
    assert not sy.expand(pole)
    return [sy.expand(8*x)for x in (u,val)]

if __name__=='__main__':
    for parity,name in [(-1,'parallel'),(1,'sumtop')]:
        a=check(0,parity)
        print(name,a,flush=True)
        assert a==check(-1,parity)
        if filename(1,name).exists():
            p=load(1,name)['b']
            assert all(sy.expand(sy.sympify(p[str(i-2)])-x)==0 for i,x in enumerate(a))
        save(1,name+'_residue',list(map(str,a)))
