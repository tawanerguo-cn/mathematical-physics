"""External and independent spinor checks for the Abelian 24 ordered five-body graphs."""
from abel5 import *
from abrr_tree import spin,bar,basis,sl,dot,eta,gamma,event,inv,e
from pure5_bg import gram
from amplitude_antenna import read_member
from itertools import product
import ast,hashlib,numpy as np

@lru_cache(None)
def antenna():
    # Same version and convention as the BG check. Independent restricted arithmetic reader.
    source=read_member('src/Zqq/treeZQ.f')
    sha=hashlib.sha256(source).hexdigest()
    assert sha=='6565207bb1591bf0067d130a8102a2d116e0dbe749ff99fa5b4394c123015b0c'
    lines=source.decode().splitlines()
    assert 'function A345q' in lines[6171]
    expr=[]
    for line in lines[6173:]:
        if line.strip()=='return':break
        if len(line)<7:continue
        if line[5]==' ':expr.append(line[6:].strip())
        else:expr[-1]+=line[6:].strip()
    text='\n'.join(expr).replace('0d0','0.')
    code=ast.parse(text)
    assert all(isinstance(n,(ast.Module,ast.Assign,ast.Name,ast.Load,ast.Store,ast.Constant,ast.BinOp,ast.UnaryOp,ast.Add,ast.Sub,ast.Mult,ast.Div,ast.USub,ast.UAdd,ast.Pow)) for n in ast.walk(code))
    return compile(code,'treeZQ.f:A345q','exec')
def reference(s):
    p={f'y{i}{j}':v for (i,j),v in zip(combinations(range(1,6),2),s)}
    exec(antenna(),{'__builtins__':{}},p)
    return p['A345q']

def spinor(p,ward=True):
    a,b=p[:2]
    vec=[-sum(p),*p[2:]]
    slots=[e[1:],*[basis(k) for k in p[2:]]]
    rows=[]
    for order in permutations(range(len(vec))):
        mom=a.copy();props=[]
        for j in order[:-1]:
            mom=mom+vec[j]
            props.append(sl(mom)/dot(mom,mom))
        rows.append((order,props))
    def norm(choices):
        val=0
        for eps in product(*choices):
            V=[sl(t) for t in eps]
            amp=0
            for order,props in rows:
                mat=bar(a)@V[order[0]]
                for i,prop in zip(order[1:],props):mat=mat@prop@V[i]
                amp+=mat@spin(b)
            val+=np.linalg.norm(amp)**2
        return val
    full=norm(slots)
    err=[]
    if ward:
        for i,w in enumerate(vec):
            basis0=slots.copy()
            basis0[i]=[w/w[0]]
            err.append(float(np.sqrt(norm(basis0)/full)))
    return full,err

def cliff(p,D):
    # All 300 pairs in the Feynman metric, embedded 4-momenta, D-dimensional Lorentz sums.
    from abrr_tree import tau
    G=gamma.copy()
    for _ in range((D-4)//2):
        h=np.linalg.multi_dot(list(G))
        h=h/np.sqrt((h@h)[0,0])
        G=np.array([np.kron(t,np.eye(2)) for t in G]+[1j*np.kron(h,t) for t in tau[:2]])
    n=2**((D-4)//2)
    met=np.array([-1]+[1]*(D-1))
    A,B=np.kron(bar(p[0]),np.eye(n)),np.kron(spin(p[1]),np.eye(n))
    vec=[-sum(p),*p[2:]]
    perms=list(permutations(range(4)));terms=[]
    for order in perms:
        mom=p[0].copy();props=[]
        for j in order[:-1]:
            mom=mom+vec[j]
            props.append(np.kron(sl(mom)/dot(mom,mom),np.eye(n)))
        terms.append((order,props))
    W=np.zeros((24,24))
    L=np.array(list(product(range(D),repeat=4)))
    for u in np.array_split(L,max(1,len(L)//128)):
        mat=[]
        for order,props in terms:
            H=A@G[u[:,order[0]]]
            for i,v in zip(order[1:],props):
                H=H@v@G[u[:,i]]
            mat.append((H@B).reshape(len(u),-1))
        arr=np.array(mat)
        m=np.prod(met[u],axis=1)
        W+=((arr*m[None,:,None]).reshape(24,-1)@arr.reshape(24,-1).conj().T).real/n
    return W

def soft():
    from singlet_born import sample
    from singlet_eik import recoiled
    p=sample(309)
    R=spinor(p,False)[0]
    vals=[]
    for x in [1e-2,1e-4,1e-6,1e-8]:
        q=recoiled(p,x,np.array([2.,3.,6.])/7)
        s=inv(q);eik=4*s[0]/(s[3]*s[6])
        ratio=compute(s)/(eik*R)
        vals.append([x,float(ratio)])
    assert abs(vals[-1][1]-1)<2e-6
    print('soft ratios',vals,flush=True)
    return vals

def collinear():
    from singlet_born import sample
    reduced=sample(139)
    A,B,C,D=reduced
    T=np.cross(A[1:],B[1:]);T=np.r_[0,T/np.linalg.norm(T)]
    H=spinor(reduced,False)[0]
    S=2*dot(A,B)
    rows=[]
    for z in [.37,.72]:
        for y in [1e-2,1e-4,1e-6,1e-8]:
            k=T*np.sqrt(z*(1-z)*S*y)
            p=np.array([z*A+y*(1-z)*B+k,(1-y)*B,C,D,(1-z)*A+y*z*B-k])
            assert max(abs(dot(p,p)))<1e-14
            ref=2/(y*S)*(1+z*z)/(1-z)*H
            ratio=compute(inv(p))/ref
            rows.append([z,y,float(ratio)])
        assert abs(rows[-1][-1]-1)<1e-3
    print('collinear ratios',rows)
    return rows

def run():
    rng=np.random.default_rng(237891)
    out={};rows=[];cl=[]
    for i in range(8):
        p=event(rng)
        while min(inv(p))<.012:p=event(rng)
        s=inv(p)
        y=compute(s)
        spin,ward=spinor(p)
        bg=gram(p,ward=False)[0].sum()
        v=reference(s)
        err=[float(abs(k/y-1)) for k in [spin,bg,8*v]]
        perm=max(abs(compute(inv(p[[1,0,*u]]))/y-1) for u in permutations([2,3,4]))
        print(i,'Ward',max(ward),'Clifford,BG,8*A345q',err,'perm',perm,flush=True)
        assert max(ward+err+[perm])<2e-10
        rows.append(dict(p=p.tolist(),spinor=float(spin),trace=float(y),BG=float(bg),A345q=float(v),rel=err,perm=float(perm),ward=ward))
        if not i:
            for D in [4,6,8]:
                val=compute(s,D,pairs=True)
                H=cliff(p,D)
                diff=max(abs(H[a,b]-x) for (a,b),x in val.items())/np.max(abs(H))
                print(D,'Clifford 300 pairs',diff,flush=True)
                assert diff<1e-10
                cl.append(dict(D=D,max_norm=float(diff),ref_norm=float(np.max(abs(H)))))
    out.update(cliff=cl,points=rows,soft=soft(),collinear=collinear())
    (ROOT/'results/abel5_check.json').write_text(json.dumps(out,indent=1)+'\n')
if __name__=='__main__':run()
