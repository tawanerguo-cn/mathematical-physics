"""Fixed-letter GPL representation of the three-parton finite qqg antenna."""
from collections import defaultdict
from functools import lru_cache
from itertools import permutations, product
from math import lcm
import csv, json, time
import numpy as np
from amplitude_qqg import ROOT,LD,reduction,terms_for,pointF,prefactors
from amplitude_gpl import FACT,partial_factory
CD=np.clongdouble
CHANNELS='SABCDEF'
PERM=list(permutations(range(3)))
U0=1/np.sqrt(LD(3))
KERNELS=np.array([0,1,-1,1j,-1j],dtype=CD)
def convert_csv():
    data=json.loads((ROOT/'results'/'amplitude_qqg_angles.json').read_text())
    N=LD(3)
    nf=LD(5)
    weights=(N-1/N)*np.array([N*N,1,1/N**2,nf*N,nf/N,nf**2])
    with (ROOT/'results'/'amplitude_qqg_color.csv').open('w') as f:
        wr=csv.writer(f)
        wr.writerow(['z','CF3_stripped','CF2CA_stripped','CFCA2_stripped','CF2Tnf_stripped','CFCATnf_stripped','CFTnf2_stripped',
                     'A_colored','B_colored','C_colored','D_colored','E_colored','F_colored','NS_antenna_colored','S_qqg_colored'])
        for z,D in data['points'].items():
            S,A,B,C,D,E,F=[LD(D[k]['series']) for k in CHANNELS]
            casimir=[8*C,-4*B-8*C,2*(A+B+C),-8*E,4*(D+E),8*F]
            colored=weights*np.array([A,B,C,D,E,F])
            CF=(N-1/N)/2
            t=nf/2
            check=np.dot(casimir,[CF**3,CF*CF*N,CF*N*N,CF*CF*t,CF*N*t,CF*t*t])
            assert abs(check-sum(colored))<LD('1e-14')*(1+abs(check))
            wr.writerow([z,*casimir,*colored,sum(colored),S*40/99])
def exact_projection(channel):
    """Check that dlog(1+w) never contributes to the projection, over Z."""
    states,idx,mat=reduction(channel)
    d=len(states)
    C=np.zeros((7,d,d),np.int64)
    for k,i,j,c in mat:C[k,i,j]+=c
    den=lcm(*(f.denominator for e,hg,f,a,b in terms_for(channel)))
    D=defaultdict(lambda:np.zeros(d,np.int64))
    for e,hg,f,a,b in terms_for(channel):D[e,a,b][idx[hg]]+=int(f*den)
    V=np.array(list(D.values()))
    sizes=[]
    for i in range(4):
        assert int(abs(V).max(initial=0))*int(abs(C).max())*d < 2**62
        assert not np.any(V@C[6])
        sizes.append(len(V))
        W=np.concatenate([V@A for A in C[:6]])
        V=np.unique(W[W.any(axis=1)],axis=0)
    return dict(dimension=d,entries=len(mat),denominator=den,rows=sizes,
                omitted_dlog='1+w',violations=0)
def fixed_residues():
    import sympy as s
    u=s.Symbol('u')
    T=(1+u**2)/2
    r=T**2/u**2
    q=(1-u**2)/(2*u)
    # For GPL of the original t integration, include its upper endpoint.
    args=(0,1,r,1+s.I*q,1-s.I*q,T)
    letters=(0,1,-1,s.I,-s.I)
    M=np.zeros((6,6,5),int)
    for i in range(6):
        for j in range(i):
            f=s.cancel(args[i]-args[j])
            for a,p in zip((1,-1),f.as_numer_denom()):
                for g,n in s.factor_list(p,extension=s.I)[1]:
                    root=s.solve(g,u)
                    assert len(root)==1 and root[0] in letters
                    M[i,j,letters.index(root[0])]+=n*a
            M[j,i]=M[i,j]
    return M
@lru_cache(None)
def moving_words():
    words=[()]+[w+(j,) for n in range(5) for w in product(range(5),repeat=n) for j in range(1,5)]
    idx={w:i for i,w in enumerate(words)}
    M=fixed_residues()
    entries=defaultdict(int)
    for i,w in enumerate(words):
        for j,b in enumerate(w):
            a=w[j-1] if j else 5
            c=w[j+1] if j+1<len(w) else 0
            coeff=M[a,b]-M[b,c]
            for k in np.nonzero(coeff)[0]:
                tail=w[:j]+w[j+1:]
                entries[i,idx[tail],k]+=int(coeff[k])
    rows=[(i,j,k,v) for (i,j,k),v in entries.items() if v]
    return words,idx,np.array(rows,dtype=int)
def advance(values,start,end,poles,rows,nmax=76):
    # Series solution of a strictly triangular dlog system with constant residues.
    i,j,p,c=rows.T
    t=start
    while t!=end:
        radius=min(abs(t-poles))
        dt=np.sign(end-t)*min(abs(end-t),radius/2)
        ratios=dt/(poles[p]-t)
        acc=np.zeros_like(ratios)
        cur=values.copy()
        if t+dt==t:raise ArithmeticError('precision')
        for n in range(1,nmax+1):
            acc=(acc+cur[j])*ratios
            cur.fill(0)
            np.add.at(cur,i,-c*acc/n)
            values+=cur
        t+=dt
    return values
def poles_at(u):
    T=(1+u*u)/2
    q=(1-u*u)/(2*u)
    return np.array([0,1,T**2/u**2,1+1j*q,1-1j*q],dtype=CD)
@lru_cache(None)
def gp_base(nmax):
    words,idx,_=moving_words()
    p=poles_at(U0)
    initial=np.zeros(len(words),dtype=CD)
    initial[0]=1
    rows=np.array([(i,idx[w[1:]],w[0],1) for i,w in enumerate(words) if w],dtype=int)
    i,j,k,c=rows.T
    # Regular power series at t=0. No word has a trailing zero.
    h=LD('.5')
    nonzero=k!=0
    ratios=h/p[k[nonzero]]
    acc=np.zeros_like(ratios)
    vec=initial.copy()
    sub=[np.where((k==0)&(i>=5**(level-1))&(i<5**level))[0] for level in range(2,6)]
    for n in range(1,nmax+1):
        acc=(acc+vec[j[nonzero]])*ratios
        vec.fill(0)
        vec[i[nonzero]]=-acc/n
        for ls in sub:vec[i[ls]]=vec[j[ls]]/n
        initial+=vec
    return advance(initial,h,(1+U0**2)/2,p,rows,nmax)
@lru_cache(None)
def t_gpl(u,nmax=76):
    return advance(gp_base(nmax).copy(),U0,u,KERNELS,moving_words()[2],nmax)
@lru_cache(None)
def Fbase(channel,nmax):
    return pointF(LD(1)/3,LD(1)/3,nmax,channel=channel).astype(CD)
@lru_cache(None)
def connection(perm,channel):
    states,idx,mat=reduction(channel)
    # Basis letters in terms of x,y,w and 1-x,1-y,1-w
    q=perm+tuple(k+3 for k in perm)
    d=defaultdict(int)
    for k,i,j,c in mat:
        if k==6:continue
        for b,s in enumerate(FACT[q[k]]):
            if s:d[i,j,b]+=s*c
    A=np.array([(i,j,b,v) for (i,j,b),v in d.items() if v],int)
    d=defaultdict(int)
    uv=[[2,0,0,0,0],[0,1,1,0,0],[0,1,1,0,0],[0,1,1,0,0],[0,0,0,1,1],[0,0,0,1,1]]
    for k,i,j,c in mat:
        if k==6:continue
        for b,s in enumerate(uv[q[k]]):
            if s:d[i,j,b]+=s*c
    B=np.array([(i,j,b,v) for (i,j,b),v in d.items() if v],int)
    return A,B
def solve_IBP(u,perm,channel,partial):
    """At P(0)=0 compute P(T) and Q in R=P'+PA+sum Q/(t-p)."""
    p=poles_at(u)
    r=p[2]
    T=(1+u**2)/2
    fac=(1,1-r,-1,-1,r,1)
    powers,co=prefactors(LD,channel)
    A,B=connection(perm,channel)
    d=co.shape[1]
    # Distribute the source over the ordered powers.
    R=[defaultdict(int) for _ in range(d)]
    order=perm+tuple(i+3 for i in perm)
    for row,pow6 in enumerate(powers):
        exp=[0]*6
        for k,v in enumerate(pow6):exp[order[k]]=v
        e=tuple(b+sum(q*f[k] for q,f in zip(exp,FACT)) for k,b in enumerate((2,2,-3,0,0)))
        assert e[0]>=0
        factor=r**3/8
        for x,k in zip(fac,exp):factor*=x**k
        for key,c in partial(e).items():
            for j in np.flatnonzero(co[row]):R[j][key]+=co[row,j]*c*factor
    PT=np.zeros(d,dtype=CD)
    Q=np.zeros((5,d),dtype=CD)
    adj=defaultdict(list)
    for i,j,b,c in A:adj[i].append((j,b,c))
    for i in reversed(range(d)):
        P=defaultdict(int)
        for (a,n),v in R[i].items():
            if n==-1:Q[a,i]+=v
            elif v:
                h=v/(n+1)
                P[a,n+1]+=h
                if a>0:P[-1,0]-=h*(-p[a])**(n+1)
        for (a,n),v in P.items():
            PT[i]+=v*(T-(p[a] if a>=0 else 0))**n
            for j,b,c in adj[i]:
                e=[0]*5
                e[b]-=1
                e[max(a,0)]+=n
                for key,q in partial(tuple(e)).items():R[j][key]-=q*v*c
    assert np.max(abs(Q[0]))<LD('1e-12')*(1+np.max(abs(Q)))
    Q[0]=0
    return PT,Q
def evaluate(z,channel='S',nmax=76,coefficients=None):
    z=LD(z)
    assert 0<z<1
    u=np.sqrt(z)/(1+np.sqrt(1-z))
    gp=t_gpl(u,nmax)
    partial=partial_factory(poles_at(u))
    total=CD(0)
    for perm in PERM:
        A,B=connection(perm,channel)
        F=advance(Fbase(channel,nmax).copy(),U0,u,KERNELS,B,nmax)
        PT,Q=solve_IBP(u,perm,channel,partial) if coefficients is None else coefficients(u,perm,channel)
        total+=contract(A,F,PT,Q,gp)
    return total
def contract(A,F,PT,Q,gp):
    total=PT@F
    V=F[None,:]
    i,j,b,c=A.T
    for n in range(1,6):
        block=gp[5**(n-1):5**n].reshape(-1,4)
        total+=(-1)**(n-1)*np.sum(block*(V@Q[1:].T))
        if n==5:break
        nxt=np.zeros((len(F),len(V),5),dtype=CD)
        np.add.at(nxt,(i,slice(None),b),c[:,None]*V[:,j].T)
        V=nxt.reshape(len(F),-1).T
    return total
def ggg_angle(z,nmax=76,coefficients=None):
    import amplitude_gpl as g
    import mpmath as mp
    z=LD(z)
    assert 0<z<1
    u=np.sqrt(z)/(1+np.sqrt(1-z))
    gp=t_gpl(u,nmax)
    A=np.array(g.A,dtype=int)
    with mp.workdps(40):
        zm=mp.mpf(str(z))
        T=1/(1+mp.sqrt(1-zm))
        def convert(v):return LD(str(mp.re(v)))+1j*LD(str(mp.im(v)))
        if coefficients is not None:
            PT,Q=coefficients(u,PERM[0],'ggg')
        else:
            p,P,Q=g.rational_ode(zm)
            def pval(t):
                return [sum(c*(t-(p[a] if a>=0 else 0))**n for (a,n),c in row.items()) for row in P]
            # The rational source is regular after summing its numerator monomials.
            # Check residual pole coefficients, then use the Laurent constant term.
            assert all(abs(c)<mp.mpf('1e-28') for row in P for (a,n),c in row.items() if a==0 and n<0)
            P0=[sum(c*(-p[a])**n for (a,n),c in row.items() if a>0) for row in P]
            for i,j,k,c in A:Q[k][j]+=P0[i]*int(c)
            assert max(map(abs,Q[0]))<mp.mpf('1e-28')
            PT=np.array([convert(a-b) for a,b in zip(pval(T),P0)],dtype=CD)
            Q=np.array([[convert(q) for q in row] for row in Q],dtype=CD)
        # Same basis of logarithms and boxes, now restricted to u0.
        t=mp.mpf(1)/3
        L=mp.log(t)
        D=2*mp.polylog(2,1-t)+L**2-mp.zeta(2)
        F0=np.array([convert(mp.fprod(([L]*3+[D]*3)[k] for k in mon)) for mon in g.BASIS])
    uv=[[2,0,0,0,0],[0,1,1,0,0],[0,1,1,0,0],[0,1,1,0,0],[0,0,0,1,1],[0,0,0,1,1]]
    mat=defaultdict(int)
    for i,mon in enumerate(g.BASIS):
        for k,q in enumerate(mon):
            tail=mon[:k]+mon[k+1:]
            if q<3:
                for b,c in enumerate(uv[q]):mat[i,g.BASIS.index(tail),b]+=c
            else:
                a,h=q-3,(q-2)%3
                for v,w in ((a,h),(h,a)):
                    j=g.BASIS.index(tuple(sorted(tail+(v,))))
                    for b in range(5):mat[i,j,b]+=uv[w][b]-uv[v+3][b]
    B=np.array([(i,j,b,c) for (i,j,b),c in mat.items() if c],dtype=int)
    F=advance(F0,U0,u,KERNELS,B,nmax)
    return contract(A,F,PT,Q,gp)

def save_comparison():
    convert_csv()
    start=time.perf_counter()
    stats={k:exact_projection(k) for k in CHANNELS}
    print(stats,flush=True)
    qq=json.loads((ROOT/'results'/'amplitude_qqg_angles.json').read_text())['points']
    gg=json.loads((ROOT/'results'/'amplitude_ggg.json').read_text())
    words,_,rows=moving_words()
    data={'u':'sqrt(z)/(1+sqrt(1-z))','base':'1/sqrt(3)','alphabet':['0','1','-1','i','-i'],
          'dlog_projection':stats,'word_count':len(words),'connection_entries':len(rows),
          'difference_residues':fixed_residues().tolist(),'points':{}}
    for z,D in qq.items():
        out={}
        for c in [*CHANNELS,'ggg']:
            if c=='ggg':
                v=ggg_angle(z)
                ref=LD(next(row['ggg_stripped'] for row in gg if LD(row['z'])==LD(z)))
            else:
                v=evaluate(z,c)
                ref=LD(D[c]['series'])
            out[c]={'re':str(v.real),'abs_im':str(abs(v.imag)),'gap_to_stable':str(abs(ref-v))}
        print(z,{c:r['gap_to_stable'] for c,r in out.items()},time.perf_counter()-start,flush=True)
        data['points'][z]=out
        (ROOT/'results'/'amplitude_angle.json').write_text(json.dumps(data,indent=2)+'\n')
if __name__=='__main__':
    save_comparison()
