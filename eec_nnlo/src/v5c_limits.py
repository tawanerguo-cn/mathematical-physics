"""Subtracted C kernels on unresolved rays, no angular or invariant cut."""
from v5c_probe import ROOT,build,run,mp,make,json
from itertools import combinations,permutations

def cases():
    out={}
    def add(n,name,g,q,rank=2):
        out[n,name]=g,q,rank
    for i in range(1,5):
        add(4,'S'+str(i),i>=3,False)
    for i,j in combinations(range(1,5),2):
        add(4,f'C{i}{j}',i<=2 and j>=3,False)
    for i in range(1,6):
        add(5,'S'+str(i),i>=3,i==5)
    for i,j in combinations(range(1,6),2):
        add(5,f'C{i}{j}',i<=2 and j>=3,j==5)
        add(5,f'S{i}{j}',i>=3,False,4)
    for i,j,k in combinations(range(1,6),3):
        add(5,f'C{i}{j}{k}',i<=2 and j>=3,(i,j,k)==(2,3,4),4)
    for j,k in permutations((3,4,5),2):
        add(5,f'C1{j}+C2{k}',True,False,4)
        add(5,f'C1{j}+S{k}',True,False,4)
    for i in (1,2):
        for j in (3,4,5):
            add(5,f'C{i}{j}+S{j}',True,j==5,4)
    return out

def ray(n,spec,t):
    groups=[]
    soft=[]
    for tok in spec.split('+'):
        legs=list(map(int,tok[1:]))
        if tok[0]=='C':groups.append(legs)
        else:soft.extend(legs)
    return make(n,groups,soft,t)

def run_all():
    mp.dps=66
    program=build()
    scales=[mp.mpf(10)**(-j) for j in (2,3,4,5,6)]
    results={}
    for (n,spec),(g,q,rank) in cases().items():
        vals=run(program,[ray(n,spec,t) for t in scales])
        rec=dict(g_relative=g,q_relative=q,radial_rank=rank,g=[],q=[])
        if n==4:rec['original_q_scaled']=[]
        for y,t in zip(vals,scales):
            if n==5:
                R,S,T,r,s,h=y
            else:
                R,S,r=y[0],y[1],y[11]
                rec['original_q_scaled'].append(float(y[4]*t**rank))
                T=s=h=mp.zero
            rec['g'].append(float((R-S-T)*(1/R if g else t**rank)))
            rec['q'].append(float((r-s-h)*(1/r if q else t**rank)))
        results[str(n)+spec]=rec
        for channel in 'gq':
            if abs(rec[channel][-1])>1.e-4:
                print(n,spec,channel,rec[channel])
    print('checked',len(results),'paths')
    return dict(scales=list(map(float,scales)),paths=results)
if __name__=='__main__':
    data=run_all()
    (ROOT/'results/v5c_limits.json').write_text(json.dumps(data,indent=1)+'\n')
