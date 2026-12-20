"""Independent certificate replay with integer polynomials and no path search."""
from v20rfseven_guard import install
if __name__=='__main__':install(800)
from v20rhardall import certificate,digest,write,results,getlines,fan,colors
from v20rhardall_bound import boundfile
from v20mfan import base,supp
from flint import fmpz_mpoly_ctx as Ctx, fmpz_mat as Mat
from itertools import combinations,product,chain
from collections import Counter
from math import prod,gcd
from functools import lru_cache
import json,time,numpy as np
C=Ctx.get(tuple('x y r s u v t a d c e w'.split()))
X=C.gens()
unit=C.constant(1)
V=(2,3,4)
def bits(m):return (m&28).bit_count()
def check_partition(row):
    e=row['masks'];k=e.count(3);B=row['branches'];rule=B[0]['method']
    assert all(b['method']==rule for b in B)
    if rule=='folded':
        masks=sorted(set(i for i in e if bits(i)==2))
        groups=[tuple(i for i in masks if i&28==t)for t in sorted(set(i&28 for i in masks))]
        assert len(groups)==2 and all(len(L)>1 for L in groups)
        assert sorted(tuple(b['knots'])for b in B)==list(product(*groups))
        for b in B:
            need=any(bits(i)==1 and i&3==3 for i in e)
            for i,L in zip(b['knots'],groups):
                for j in L:
                    dx=(j&1)-(i&1);dy=(j&2)-(i&2)
                    assert dx*dy>=0
                    need |= bool(dx*dy)
            assert b['fused']==need and b['gamma_poles_max']==2-int(need)
    else:
        assert rule in ('ordinary','paired')
        adj=B[0].get('pairs',[])
        assert sorted(tuple(b.get('chosen',()))for b in B)==list(product(*adj))
        assert all(b.get('pairs',[])==adj for b in B)
        assert len(set(chain(*adj)))==2*len(adj)
        # Directed variations act only in the last row or only in the last column of V.
        for b in (1,2):
            movements=[(0,t)for t in set(e)if bits(t)==1 and t&3==b]
            for u,v in adj:
                assert u<v and u in e and v in e and (u^v)in(1,2) and bits(u)>=2
                if u^v==b:movements.append((u,v))
            budget=0
            for u,v in movements:
                covered=[(i,j)for i,j in combinations(range(5),2)if (int((v>>i)&(v>>j)&1)-int((u>>i)&(u>>j)&1))]
                assert covered and all(b.bit_length()-1 in t for t in covered)
                budget+=e.count(v)+(e.count(u)-1 if u else 0)
            assert budget<3-k
        assert all(t['gamma_poles_max']==0 for t in B)
    for b in B:assert len(b['order'])+b['gamma_poles_max']==b['finite_weight_max']<=6
def normalized(x):
    return x if x.leading_coefficient()>0 else -x
def factors(v):
    assert v
    c,F=v.factor()
    return abs(int(c)),[(normalized(f),int(n))for f,n in F]
def get_shapes(row,br):
    e=sorted(set(row['masks'])-{3});g=br['gauge'];mode=br['method']
    assert g in V
    if mode=='paired':
        e=sorted(set(e)-set(chain(*br['pairs']))|set(br['chosen']))
    s=any(bits(i)==1 and (i&3)==3 for i in e)
    masks=([i for i in e if bits(i)==2]if mode!='folded'else br['knots'])+[i for i in e if bits(i)==3]
    if s and mode!='folded':masks+=[0]
    leg=iter(X);r={i:(unit if i==g else next(leg))for i in V}
    u={i:next(leg)for i in masks}
    H=unit+sum(u[i]for i in masks if bits(i)==3)
    for i in masks:
        if bits(i)!=3:u[i]*=H
    R=sum(r.values())
    mass=lambda k:sum(r[i]for i in V if k>>i&1)
    def w(i,j):return sum((u[k]for k in masks if (k>>i)&(k>>j)&1),C.constant(0))
    A,B=(R+sum(u[k]*mass(k)for k in masks if k>>i&1)+u.get(0,0)for i in (0,1))
    D=R+sum((r[i]+r[j])*w(i,j)for i,j in combinations(V,2))
    D+=sum(r[i]*prod(w(i,j)for j in V if i!=j)for i in V)
    axes=2+len(masks)
    fac=[(R,2),(H,0),(D,-1),(X[0],1),(X[1],1)]
    if mode=='folded':fac.extend((mass(k),0)for k in br['knots'])
    if mode=='paired':fac.extend((mass(k),0)for k in br['chosen'])
    if br.get('fused'):
        x=X[axes];axes+=1
        fac.extend([(A+x*B,-4),(1+x,0),(x,2)])
    else:fac.extend([(A,-2),(B,-2)])
    fac.extend((x,0) for x in X[:axes])
    assert sorted(br['order'])==list(range(axes))
    entries={};coeff=Counter()
    for v,k in fac:
        c,F=factors(v);assert c==1
        for f,n in F:
            entries[str(f)]=f;coeff[str(f)]+=n*k
    return entries,coeff
def verify(chart,order,F,slopes):
    dim=len(order)
    assert {k:int(w)for k,w in chart['twists']}==dict(slopes)
    active={k:f for k,f in F.items()if len(f)>1}
    count=0;pair_count=0;nonunit=[]
    for i,j in enumerate(order):
        step=chart['layers'][i]
        assert step['axis']==j
        L=step['active'];assert len(L)==len(set(L))and set(L)=={k for k,f in active.items()if f.degrees()[j]>0}
        roots=[]
        for label,flag in zip(L,step['flags'],strict=True):
            f=active.pop(label);assert f.degrees()[j]==1
            assert all(c>0 for p,c in f.terms())
            a=f.derivative(j);b=f-X[j]*a
            def head(q):return min((tuple(int(e[t])for t in order[i+1:]),int(c))for e,c in q.terms())
            u,c=head(a);v,h=head(b)
            assert flag==[[y-x for x,y in zip(u,v)],c,h] and c==h
            roots.append((a,b));count+=1
        new=list(chain(*roots))
        for ((a,b),(c,d)),sg in zip(combinations(roots,2),step['resultant_signs'],strict=True):
            w=a*d-b*c
            assert w and sg*int(w.leading_coefficient())>0
            new.append(w);pair_count+=1
        for y in new:
            c,P=factors(y)
            if c!=1:nonunit.append(c)
            for f,t in P:
                if len(f)>1:active[str(f)]=f
    assert not active
    support={label:[tuple(map(int,e[:dim]))for e,c in f.terms()]for label,f in F.items()}
    zeros=[]
    for v,n in chart['ray_slopes']:
        assert len(v)==dim and gcd(*v)==1
        A=[];s=0
        for label,h in support.items():
            q=[sum(a*b for a,b in zip(w,v))for w in h]
            m=min(q);s+=slopes[label]*m
            tight=[x for x,t in zip(h,q)if t==m]
            A.extend([a-b for a,b in zip(x,tight[0])]for x in tight[1:])
        assert s==n and n>=0 and Mat(A).rank()==dim-1
        if not n:
            assert v[0]==v[1]==0 and sum(v)==1 and min(v)>=0
            zeros.append(v.index(1))
    assert sorted(zeros)==chart['zero_mass_axes']
    return count,pair_count,len(nonunit)
def main():
    start=time.monotonic();doc=json.loads(boundfile.read_text(encoding='utf8'))
    assert doc['base_sha256']==digest(certificate)
    for file,h in doc['inputs'].items():assert h==digest(results/file)
    seen={};stats=Counter();slope_stat=Counter();pairs=Counter()
    for i,(row,(e,terms),(ext,loop,rays),(L,S))in enumerate(zip(doc['groups'],getlines('RR'),fan.directions('RR'),fan.degrees('RR'),strict=True)):
        assert row['id']==i and row['masks']==e==ext and not loop and row['k']==e.count(3)
        assert row['records']==len(terms)
        groups=Counter()
        for c,j,m,p,q in terms:
            assert len(m)==10 and sum(map(int,m))==len(e)-2 and q and j>=0
            groups[c,int(m[0])]+=1
        assert row['count_c_m01']==[[c,j,v]for (c,j),v in sorted(groups.items())]
        V0=np.asarray(rays,dtype=np.int64)
        P=base('RR',e,[])
        B=np.stack([(V0@np.asarray(supp(w),dtype=np.int64).T).min(axis=1)for w in P],axis=1)
        slope=V0[:,:3].sum(axis=1)-B@np.array([3,4,-1,2])
        assert list(slope)==S
        ids=[r for r,t in enumerate(rays)if S[r]==t[2]]
        p=row['ray_number'];assert p in ids
        assert rays[p]==row['ray']==[0,0,1]+[-int(j==3)for j in sorted(set(e))]
        assert L[p]==row['lmin']==row['xmin']+3==3-e.count(3)+min(j for c,j in groups)
        for t in ids:
            if t!=p:assert not rays[t][2] and L[t]>0
        slope_stat.update(L[t]for t in ids if t!=p)
        check_partition(row)
        for br in row['branches']:
            h=br['chart'];F,a=get_shapes(row,br)
            chart=doc['charts'][h]
            assert [[k,a[k]]for k,t in chart['twists']]==chart['twists'] and len(a)==len(chart['twists'])
            assert chart['zero_mass_axes']==list(range(2,len(br['order'])-int(br.get('fused',False))))
            if h not in seen:
                seen[h]=br['order']
                r,q,v=verify(chart,br['order'],F,a)
                stats['linear_letters']+=r;stats['resultants']+=q;stats['nonunit_contents']+=v
                stats['unique_rays']+=len(chart['ray_slopes'])
            else:assert seen[h]==br['order']
            stats['branches']+=1
        pairs[len(row['branches'][0].get('pairs',[]))]+=1
        stats['groups']+=1;stats['traces']+=len(terms);stats['input_rays']+=len(rays)
        if i%100==99:print('verified',i+1,len(seen),round(time.monotonic()-start,2),flush=True);gc_collect()
    assert set(seen)==set(range(len(doc['charts']))) and len(doc['groups'])==630
    out=dict(certificate_sha256=digest(boundfile),charts=len(seen),counts=dict(stats),
        transverse_neutral=dict(slope_stat),number_of_paired_splits=dict(pairs),exact=True)
    print(out);write(results/'v20rhardall_verify.json',out)
from gc import collect as gc_collect
if __name__=='__main__':main()
