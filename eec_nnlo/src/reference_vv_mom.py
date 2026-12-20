"""Direct dimensionless moments of the finite three-parton antenna.
Use a sorted-invariant parameterization of the Dalitz triangle.
"""
import argparse,csv,json
from pathlib import Path
import itertools
import numpy as np
from reference_vv import LD,ThreeBody,ROOT,OUT

def mesh(n,end,tail):
    result=[]
    x,w=np.polynomial.legendre.leggauss(n)
    for v,wt in zip((1+x.astype(LD))/2,w.astype(LD)/2):
        t=np.exp(-end*v)
        result.append((t,t*wt*end))
    x,w=np.polynomial.laguerre.laggauss(tail)
    top=np.exp(-LD(end))
    for v,wt in zip(x.astype(LD),w.astype(LD)):
        result.append((top*np.exp(-v),top*wt))
    return result

def moments(amp,n,end=7,tail=4,*,singlet=False):
    """Colour-stripped coefficients, finite VV only, no technical cuts."""
    result=np.zeros(3 if singlet else (5,7),dtype=LD)
    g=mesh(n,end,tail)
    for a,wa in g:
        for b,wb in g:
            big=1/(1+a+a*b)
            middle=a*big
            small=b*middle
            inv=np.array([big,middle,small])
            xi=np.array([middle+small,big+small,big+middle])
            z=inv*xi/np.prod(xi)
            # z_i opposite leg i. w_i = s_jk(1-z_jk).
            weights=np.prod(inv)*xi/np.prod(xi)
            J=np.array([sum(weights*z**k) for k in range(5)])
            assert abs(J[0]-2*np.prod(inv)/np.prod(xi))<1e-16
            amp_sum=np.zeros(7,dtype=LD)
            # Both q,qbar orderings at identical measurement. Sum over
            # the six invariant sectors, so each ordering occurs twice.
            for y,w in itertools.permutations(inv,2):
                amp_sum+=amp(y,w).sum(axis=0)
            if singlet:
                result-=np.array([1,1-np.dot(xi,xi)/4,J[0]/2])*amp_sum[6]*(a*big**3*wa*wb/4)
            else:
                result+=np.outer(J,amp_sum)*(a*big**3*wa*wb/4)
    if not singlet: result[:,6]*=-1
    return result

def restricted_mesh(n,epsilon,end=7,tail=4):
    """Log-coordinate nodes for x in [epsilon,1]."""
    if epsilon==0:
        return mesh(n,end,tail)
    x,w=np.polynomial.legendre.leggauss(n)
    R=-np.log(epsilon)
    cuts=np.linspace(LD(0),R,int(np.ceil(R/6))+1)
    nodes=[]
    for a,b in zip(cuts,cuts[1:]):
        for v,wt in zip((1+x.astype(LD))/2,w.astype(LD)/2):
            t=np.exp(-a-(b-a)*v)
            nodes.append((t,t*wt*(b-a)))
    return nodes

def cut_moments(amp,n,y0):
    """Apply exactly y23>=y0 as in the EERAD3 phase3ee generator.
    Sector j is the rank of y23 in the descending invariant list.
    """
    result=np.zeros((5,7),dtype=LD)
    for j in range(3):
        bmin=2*y0/(1-y0) if j==2 else 0
        for b,wb in restricted_mesh(n,bmin):
            amin=[0,y0/(1-y0*(1+b)),y0/(b*(1-y0)-y0)][j]
            for a,wa in restricted_mesh(n,amin):
                big=1/(1+a+a*b)
                middle=a*big
                small=b*middle
                inv=np.array([big,middle,small])
                assert inv[j]>=y0
                xi=np.array([middle+small,big+small,big+middle])
                z=inv*xi/np.prod(xi)
                J=np.array([sum((np.prod(inv)*xi/np.prod(xi))*z**k) for k in range(5)])
                amp_sum=np.zeros(7,dtype=LD)
                for l in range(3):
                    if l==j: continue
                    for y,w in ((inv[l],inv[j]),(inv[j],inv[l])):
                        amp_sum+=amp(y,w).sum(axis=0)
                result+=np.outer(J,amp_sum)*(a*big**3*wa*wb/8)
    result[:,6]*=-1
    return result

def aggregate(mom):
    n=LD(3)
    f=LD(5)
    color=(n-1/n)*np.array([n*n,1,1/n**2,n*f,f/n,f**2])
    out=mom[:,:6]@color
    return np.column_stack([mom,out,8*mom[:,5]])

def run(directory):
    default=ThreeBody(directory/'vv_orig.so')
    real=ThreeBody(directory/'vv_real8.so')
    sing=[]
    target=json.loads((OUT/'amplitude_qqg_dalitz.json').read_text())
    jms=LD(target['reference_jms'])
    for n,end,tail in [(16,6,4),(20,7,4),(24,8,4)]:
        incl,opn,weighted=moments(real,n,end,tail,singlet=True)
        sing.append([n,end,tail,incl,opn,incl-opn,weighted,jms,incl-jms])
    assert abs(sing[-1][-1])<1e-7
    print('singlet k=0, residual to inclusive JMS',sing[-1][-1])
    with (OUT/'reference_vv_singlet.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['n','end','tail','inclusive','open','delta0','z_times_1mz','JMS','gap_JMS'])
        w.writerows(sing)
    rows=[]
    for name,amp,n,end,tail in [('orig',default,24,7,4),('r8',real,16,7,4),
                           ('r8',real,20,7,4),('r8',real,24,7,4),('r8',real,24,8,4)]:
        m=aggregate(moments(amp,n,end,tail))
        for k,x in enumerate(m):
            rows.append([name,n,end,tail,0,k,*x])
        print(name,n,end,tail,'k0',m[0],flush=True)
    for n in (14,20):
        m=aggregate(cut_moments(default,n,LD('1e-6')))
        print('orig',n,'cut 1e-6','k0',m[0],flush=True)
        for k,x in enumerate(m):rows.append(['orig',n,7,4,1e-6,k,*x])
    with (OUT/'reference_vv_moments.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['precision','n','end','tail','y0','k',*list('ABCDEFS'),'VV_NS_SU3_nf5','VV_Cff'])
        w.writerows(rows)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('so_dir',type=Path,nargs='?',default=ROOT/'refs'/'reference')
    run(p.parse_args().so_dir.resolve())
