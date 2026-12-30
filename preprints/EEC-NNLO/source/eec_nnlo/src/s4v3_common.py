# SPDX-License-Identifier: GPL-3.0-or-later
"""D4-invariant common W_L across all ordered contributions. Exact detector transform."""
from s4v3_poly import *
from s4v3 import perms
from collections import defaultdict
from resource import getrusage,RUSAGE_SELF
ring=fmpq_mpoly_ctx.get(('g','A','B','D','E'))
def masks():
    local=Counter()
    for label,_,d in rows():
        d.pop('s56',None)
        if label.startswith('lsm1_2mh:'):d[label.split(':')[1].split(',')[1]]+=1
        local|=d
    full=Counter()
    # Work in local order, so the oriented sum is obtained by conjugation through 1432.
    for o in perms:
        p=''.join('1432'[int(i)-1] for i in o)
        for k,n in local.items():
            q=k[0]+''.join(sorted(p[int(i)-1] for i in k[1:]))
            full[q]=max(full[q],n)
    assert full==Counter({'s'+ij:2 for ij in pairlist})+Counter({'t'+i:2 for i in '1234'})+Counter({'h'+ij:1 if ij in ('14','23') else 2 for ij in pairlist})
    return local,full
def pieces(L,J):
    local,full=masks()
    P=order(L,J,True)
    assert P==relabel(P,'4321')
    rem=one
    for k,n in (full-local).items():rem*=(factors[k]*gfun(factors[k],L))**n
    assert rem==relabel(rem,'4321')
    return P,rem

def split(P,U,pair):
    tic=time.time()
    g,A,B,D,E=ring.gens()
    m=1-g-A-B
    ss=g,(A+D)/2,(A-D)/2,(B+E)/2,(B-E)/2,m
    perm=pair+''.join(i for i in '1234' if i not in pair)
    d={''.join(sorted([perm[int(i)-1],perm[int(j)-1]])):x for (i,j),x in zip(pairlist,ss)}
    args=[d[k] for k in pairlist]
    p=P.compose(*args)
    u=U.compose(*args)
    print(pair,len(p),len(u),'sec',time.time()-tic,flush=True)
    q=p*u
    print('expanded',len(q),'peak KiB',getrusage(RUSAGE_SELF).ru_maxrss,flush=True)
    parts=defaultdict(dict)
    for k in range(len(q)):
        i,j,l,u,w=q.monomial(k)
        if (u+w)%2==0:parts[u,w][i,j,l,0]=q.coefficient(k)
    del q
    result=out.constant(0)
    for (u,w),p in parts.items():
        O=omega((int(u),int(w),0))
        result+=out.from_dict(p)*out.from_dict({k[:4]:v for k,v in O.to_dict().items() if not any(k[4:])})
    print(pair,'done',len(result),'sec',time.time()-tic,flush=True)
    return result

def run(L,J):
    tic=time.time()
    p,u=pieces(L,J)
    print('degree',p.total_degree(),u.total_degree(),flush=True)
    data=dict(L=L,J=J,local=dict(masks()[0]),common=dict(masks()[1]),units='finite regulator, F=ref/16 only, kappa stripped, dz')
    coeff=data['coefficients']={}
    for k,first,second,w in [('same','14','23',8),('cross','12','13',4)]:
        v=(split(p,u,first)+split(p,u,second))/w
        print(k,'transforming',len(v),flush=True)
        coeff[k]=dump(transform(v,4))
        print(k,len(coeff[k]),flush=True)
    mp.dps=70
    data['nine_z']={}
    for z in (ROOT/'data/nine_z.txt').read_text().split():
        row={k:evaluate(read(v),z) for k,v in coeff.items()}
        data['nine_z'][z]={k:mp.nstr(v,35) for k,v in dict(**row,both=sum(row.values())).items()}
        print(z,data['nine_z'][z]['both'],flush=True)
    (ROOT/'results'/('s4v3_common_%d_%d.json'%(L,J))).write_text(json.dumps(data,separators=(',',':'))+'\n')
    print('time',time.time()-tic,'peak KiB',getrusage(RUSAGE_SELF).ru_maxrss,flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
