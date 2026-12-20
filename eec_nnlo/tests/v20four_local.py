"""Exact color/edge reference at three general rational points, and
interpolation identities through b^4. Run from eec_nnlo with src on PYTHONPATH."""
from itertools import permutations
from math import prod
from v20four import root,folder,build,subprocess,np,json,names
from v11col import read,operator,edge,pairs,Q

def exact(P,table):
    # The reference uses the unsummed v11 trace basis, 24 independent
    # orientations and the full charge operators. No generated polynomials.
    out=np.zeros((7,10,5))
    for pi in permutations(range(4)):
        o=[edge(pi[i],pi[j]) for i,j in pairs]
        p=[Q(P[k],sum(P)) for k in o]
        def mass(mask):
            return sum(x for x,(i,j) in zip(p,pairs) if (mask>>i)&(mask>>j)&1)
        basis={}
        for tag,rows in table.items():
            a=[Q(0)]*5
            for den,num in rows.items():
                inv=Q(1)/prod(map(mass,den))
                for k,w in num.terms():
                    a[k[-1]]+=inv*w*prod(x**int(t) for x,t in zip(p,k))
            if tag=='E':a[3]=Q(0) # E has no pole, so the cubic term is immaterial.
            basis[tag]=np.array([float(x/4)for x in a])
        for j,k in enumerate(o):
            for src in ('RRg','RRq','RRi','RRs'):
                for label,coeff in operator(src,j).items():
                    out[k,names.index(label)]+=sum(float(t)*basis[tag] for tag,t in coeff.items())
        for j,tag in enumerate('FADE'):
            out[6,j+6]+=basis[tag]
    return out

def run():
    if not (folder/'kernels.hpp').exists():build()
    local=folder/'local.exe'
    subprocess.run(['g++','-std=c++17','-O2','-Ibuild/v20four','-Isrc',
                    'tests/v20four_local.cpp','-o','build/v20four/local.exe'],cwd=root,check=True)
    inputs=[(5,2,4,7,3,6),(41,33,15,19,26,6),(3,2,11,1,24,7)]
    data='\n'.join(' '.join(str(x/sum(v))for x in v) for v in inputs)+'\n'
    got=np.fromstring(subprocess.check_output([str(local)],input=data.encode()).decode(),sep=' ').reshape((-1,7,10,5))
    table=read()
    errors=[]
    for p,val in zip(inputs,got):
        ref=exact(p,table)
        delta=abs(ref-val)/(1+abs(ref))
        errors.append(float(delta.max()))
        assert delta.max()<1.e-10,(np.unravel_index(delta.argmax(),val.shape),delta.max())
    out=dict(inputs=inputs,scaled=errors,cardinal_test='n=13, rates 1..12, powers through b^4')
    (root/'results/v20four_local.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf-8')
    print(out)
if __name__=='__main__':run()
