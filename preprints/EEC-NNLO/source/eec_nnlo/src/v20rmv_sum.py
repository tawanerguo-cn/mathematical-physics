"""Assemble the four bare RV small-angle branches and expand their z powers."""
from collections import defaultdict
from hashlib import sha256
import json
import sympy as s
from pathlib import Path
root=Path(__file__).resolve().parents[1]/'results'
colors=('FFF','FFA','FAA','FFf','FAf','Fff','S')
def read(name):
    return json.loads((root/('v20'+name+'.json')).read_text(encoding='utf8'))
def write(name,obj):
    (root/('v20'+name+'.json')).write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')
def total(D):
    return {k:y for k,v in D.items()if(y:=s.expand(v))}
def normalize(D):
    return [[*k,str(v)]for k,v in sorted(total(D).items())]
def add(T,name,mode=None):
    for c,n,d,j,w in read(name)['terms']:
        assert c in colors and d==0 and j<=0 and (n in (-1,0)if mode else n==0)
        idx=(c,n,d,j)if not mode else (c,n,mode,j)
        T[idx]+=s.sympify(w)
def build7():
    T=defaultdict(int);Y=read('rmv_tail');U=read('rmv_c4')
    assert set(map(int,Y))=={0,5,10,13,23,26,36}
    assert set(U)=={c+'_'+str(j)for c in ('FFF','FFA','FAA','FAf')for j in range(3)}
    for row in Y.values():
        for c,P in row['b'].items():
            for j,v in P.items():T[c,0,0,int(j)]+=s.sympify(v)
    for key,P in U.items():
        for j,v in P.items():T[key[:-2],0,0,int(j)]+=s.sympify(v)
    for name in ('rfourp_sum','rnagsp_sum'):add(T,name)
    S=total(T);assert not any(k[-1]<-4 for k in S)
    data=dict(scope='Bare RV, N=013715 with E containing 7 only. z^(3b) stripped. All three detectors.',
              colors=sorted({k[0]for k in S}),terms=normalize(S))
    write('rmv_7_sum',data)
    return data
def assemble11():
    build7();T=defaultdict(int)
    files=['r11low_sum','r11tri_sum','r11box_sum','r01pent_sum','rmv_7_sum']
    for name in files:add(T,name)
    assert len(read('r01pent_sum')['groups'])==27
    for c,W in read('rvjet_audit')['A3_RV_b'].items():
        for j,v in W.items():
            if int(j)<=0:T[c,-1,0,int(j)]+=s.sympify(v)
    S=total(T);assert not any(k[-1]<-4 for k in S)
    write('rmv_11_sum',dict(scope='All 788 rays of bare RV, 11 only. Multiply by z^(n+3b).',
                         sources=files+['rvjet_audit'],terms=normalize(S)))
    return S
def assemble(nonFAA=False):
    assemble11()
    T=defaultdict(int);D=defaultdict(int)
    r00='r00_nonFAA'if nonFAA else 'r00_sum'
    for name,m in [(r00,1),('r01_sum',2),('r10_sum',2),('rmv_11_sum',3)]:add(T,name,m)
    if nonFAA:
        info=read(r00)
        assert info['complete_for_listed_colors']and info['missing_colors']==['FAA']
        T={k:v for k,v in T.items()if k[0]!='FAA'}
    else:assert read(r00)['complete']
    T=total(T)
    for (c,n,m,j),v in T.items():
        for k in range(-j+1):D[c,n,k,j+k]+=v*m**k/s.factorial(k)
    ans=dict(scope='Bare RV a^3/Born in dz. b=-epsilon, through z^0 and b^0. No UV.',
             rays=2418,keys=['color','n','m','bpower','coefficient'],terms=normalize(T),
             monomial='z^(n+m*b) b^bpower',expanded_keys=['color','n','log_power','bpower','coefficient'],
             expanded=normalize(D))
    if nonFAA:ans.update(scope=ans['scope']+' FAA omitted entirely.',missing_colors=['FAA'])
    write('rmv_nonFAA'if nonFAA else 'rmv_sum',ans)
    return ans
if __name__=='__main__':
    import sys
    if '7'in sys.argv:print(build7()['terms'])
    elif '11'in sys.argv:print(normalize(assemble11()))
    else:print('rows',len(assemble('nonFAA'in sys.argv)['terms']))
