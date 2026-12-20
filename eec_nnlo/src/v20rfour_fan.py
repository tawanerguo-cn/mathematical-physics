from v20a3 import *
from collections import Counter,defaultdict
def rays3():
 for i,(e,N,V) in enumerate(directions("RR")):
  L,S=degrees("RR")[i]
  for v,l,s in zip(V,L,S):
   if v[2]==1 and s==3:
    yield i,e,l,tuple(v[:2]),tuple(zip(sorted(set(e)),v[3:]))
def central():
 for i,e,l,rs,v in rays3():
  j=(rs+(0,)).index(min(rs+(0,)))+2
  move=lambda t:(t&~(16|1<<j)) | int(bool(t&(1<<j)))*16 | int(bool(t&16))*(1<<j)
  t=tuple(sorted(move(a)for a in e))
  yield i,j,l,tuple(a for a in t if a<16),tuple(a-16 for a in t if a>16)

from itertools import permutations
def orbits():
 def swap(h,U,p):
  T=(*p,4)
  M=list(range(5))
  M[4],M[h]=h,4
  return tuple(sorted(set(sum(1<<T[M[i]]for i in range(5) if x>>i&1) for x in U)))
 groups=defaultdict(list)
 for i,e,l,rs,v in rays3():
  h=(rs+(0,)).index(min(rs+(0,)))+2
  U=min(swap(h,e,(*p,*q))for p in permutations([0,1])for q in permutations([2,3]))
  groups[U].append((i,h))
 return groups

from v20mfan import info,base,fast_rays
import time
def staged(P,st,mode=13):
    """Order inequalities by newly introduced denominator coordinates.

    Use the seven independent inequalities at zero masses, then one new
    pivot for each mask. Future variables are free except for their pivot.
    """
    from v20dd import dd,supports
    from math import gcd
    parts=supports(P)
    assert len(parts)==4
    n=parts[0].shape[1]
    eye=np.eye(4,dtype=np.int64)
    X=np.vstack([np.c_[p,np.tile(eye[i],(len(p),1))]for i,p in enumerate(parts)])
    g=np.max((X[:,3:n]!=0)*np.arange(3,n),axis=1)
    X=X[np.argsort(g,kind='stable')]
    assert (g==0).sum()==7
    V=dd(X,st,mode)
    R=[tuple(map(int,r[:n]))for r in V if any(r[:n])]
    assert len(R)==len(set(R)) and all(gcd(*u)==1 for u in R)
    return np.array(sorted(R),dtype=np.int64)
def extended(E):
    assert 15 in E
    P=base('RR',E,())
    st=[]
    for model in (13,11,14,12,10):
        try:V=staged(P,st,mode=model);break
        except ArithmeticError:continue
    else:raise ArithmeticError(E)
    B,s,w=info('RR',V,E,(),P)
    R=V[:,3+E.index(15)]+B[:,0]+B[:,1]
    ids=tuple(i for i in range(len(V))if s[i]==3*w[i] and w[i]>0)
    active=[i for i in ids if R[i]]
    assert len(active)==1 and R[active[0]]==-1 and w[active[0]]==1,(active,E)
    i=active[0]
    assert list(V[i])==[1,1,1]+[-int(q<16)for q in E],(E,V[i])
    assert all(0 in V[t,:2]and -1 in V[t,:2]for t in ids if t!=i)
    return dict(e=E,normals=V.tolist(),peak=st[0][-1],ray=i)
def check_base():
    count0=0
    for i,(e,m,V)in enumerate(directions('RR')):
        L,S=degrees('RR')[i];marks=set()
        for v,l,s in zip(V,L,S):
            if v[2]!=1 or s!=3:continue
            count0+=1
            t=(*v[:2],0)
            a=min(t)
            assert t.count(a)==1
            h=t.index(a)+2
            assert sorted(y-a for y in t)==[0,1,1]
            q=tuple(a+z for z in v[3:])
            assert q==tuple(-int(not (j>>h)&1) for j in sorted(set(e)))
            assert any(q) and q not in marks
            marks.add(q)
    assert count0==653

def main():
    check_base()
    save=results/'v20rfour_fan.json'
    d=json.loads(save.read_text(encoding='utf8')) if save.is_file() else {}
    T=time.monotonic()
    todo={tuple(sorted(set(t)|{15})) for t in orbits() if 15 not in t}
    for j,E in enumerate(sorted(todo,key=lambda e:(len(e),e))):
        if str(E)in d:continue
        rec=extended(E);d[str(E)]=rec
        if j%10==0:print(j,E,len(rec['normals']),rec['peak'],round(time.monotonic()-T,1),flush=True)
        if j%4==0:save.write_text(json.dumps(d)+'\n',encoding='utf8')
    assert set(d)==set(map(str,todo))
    save.write_text(json.dumps(d)+'\n',encoding='utf8')
    print('verified',len(todo), sum(len(q['normals'])for q in d.values()))
if __name__=='__main__':main()
