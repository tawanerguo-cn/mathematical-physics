"""Independent algebra checks for the regular RV11 pentagon transport."""
from v20rfguard import guard
if __name__=='__main__':guard(550)
from v20r01pent import dest,original,work,inventory,planned,results
from v20r01pent_horner import compress
from v20rayform import Set,Mat,Q
import json
from math import prod
from random import Random

def value(T,D,order,pt):
    Fs=[sum(c*prod(Q(x)**int(u[j])for j,x in zip(order,pt))for u,c in f)for f in Set(D).keys]
    assert all(Fs)
    return sum((M*prod(x**i for x,i in zip(Fs,key))for key,M in T.items()),Mat(3,2))
def horner_check():
    rng=Random(1873)
    count=0
    for i in (1,5,10,15):
        L,order=planned(inventory()[i])
        D=L.conn
        K=Set(D)
        B={}
        # Perturb several actual factors at a time, allowing opposite signs.
        for _ in range(18):
            key=[-1]*K.n
            for j in rng.sample(range(K.n),3):key[j]+=rng.randint(0,2)
            B[tuple(key)]=Mat([[rng.randint(-7,8)for j in range(2)]for h in range(3)])
        Y=compress(B,D,order,False)
        for h in range(2):
            p=[rng.randint(1,8)for q in order]
            assert value(B,D,order,p)==value(Y,D,order,p)
            count+=1
    return count
def same_group(i):
    A=json.loads(original.dest(i).read_text(encoding='utf8'))
    B=json.loads(dest(i).read_text(encoding='utf8'))
    assert A['b']==B['b']
    return dict(id=i,colors=sorted(A['b']),nonzero=sum(len(v)for v in A['b'].values()))
def main():
    c='FAf';Y=work(1,[c])
    assert Y['b'][c]==json.loads(dest(1).read_text(encoding='utf8'))['b'][c]
    data=dict(horner_exact_evaluations=horner_check(),reference_groups=[same_group(i)for i in (0,3)],
              native_crosscheck=[1,c],mismatches=0)
    print(data,flush=True)
    (results/'v20r01pent_check.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':main()
