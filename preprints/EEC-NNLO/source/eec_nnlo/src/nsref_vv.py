"""EERAD3 finite three-parton integrals with the explicit p3generic cut.
Inputs: unmodified vv_orig.so and reference_vv_moments.csv. The last
bin uses moment closure. All bins store the INTEGRAL, not the average.
"""
import argparse,csv
from pathlib import Path
from functools import lru_cache
import numpy as np
from reference_vv import ThreeBody,LD,OUT,ROOT
from nsref import colors,read_vv_moments

@lru_cache(None)
def gauss(n):
    x,w=np.polynomial.legendre.leggauss(n)
    return (x.astype(LD)+1)/2,w.astype(LD)/2

def mesh(a,b,n):
    v,w=gauss(n)
    return zip(a+(b-a)*v,(b-a)*w)

def panels(z,y0,rmax):
    """Cut any ordering with second qg invariant below y0."""
    T=1/(1+np.sqrt(1-z))
    high=min(LD(rmax), np.log(T*min(z,1-z)*LD('1.e14')))
    assert high>0
    edges=[LD(x) for x in (0,.25,1,4,8,13.5,18) if x<high]+[high]
    roots=[1-y0,y0/(1-z+z*y0)]
    disc=(1+y0)**2-4*y0/z
    if disc>0:
        roots.append(2*y0/z/(1+y0+np.sqrt(disc)))
    for t in roots:
        r=np.log(T/t)
        if 0<r<high:
            edges.append(r)
    return T,sorted(set(edges))

def selected(z,amp,n,y0,rmax):
    """A..F in (N-1/N) normalization, before 2z(1-z) factor."""
    T,edges=panels(z,y0,rmax)
    result=np.zeros(6,dtype=LD)
    for a,b in zip(edges,edges[1:]):
        for r,wr in mesh(a,b,n):
            t=T*np.exp(-r)
            D=1-z*t
            v=(1-t)/D
            inv=[z*t*v,(1-z)*t/D,1-t]
            jac=t**2*v**2/(2*D)
            weight=wr*t*jac/8
            for i,j in [(0,1),(1,2),(2,0)]:
                y,w=inv[i],inv[j]
                # G(y,w)+G(w,y), for each allowed assignment of y23.
                multiplicity=int(y>=y0)+int(w>=y0)
                if multiplicity:
                    result+=(amp(y,w)+amp(w,y)).sum(axis=0)[:6]*(weight*multiplicity)
    return result

def zmesh(i,n,y0):
    if i>0:
        yield from mesh(LD(i)/50,LD(i+1)/50,n)
        return
    # z=4y0/(1+y0)^2 is where max_t(s_ij)=y0. Split that kink.
    star=4*y0/(1+y0)**2
    yield from mesh(LD(0),star,n)
    for x,w in mesh(np.sqrt(star),np.sqrt(LD(1)/50),2*n):
        yield x*x,w*2*x

def integrate(amp,nz,nr,rmax,y0=LD('1e-6')):
    parts=np.zeros((50,6),dtype=LD)
    for i in range(49):
        for z,w in zmesh(i,nz,y0):
            parts[i]+=selected(z,amp,nr,y0,rmax)*2*z*(1-z)*w
        if i%10==0:
            print('nz,nr,bin',nz,nr,i,parts[i],flush=True)
    parts*=colors()
    parts[-1]=read_vv_moments(20 if nr>6 else 14)[0]-parts.sum(axis=0)
    return parts

def run(directory):
    amp=ThreeBody(directory/'vv_orig.so')
    with (OUT/'nsref_vv.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['nz','nr','rmax','z_lo','z_hi',*'ABCDEF'])
        for nz,nr,rmax in [(4,6,18),(7,10,21)]:
            vals=integrate(amp,nz,nr,rmax)
            for i,row in enumerate(vals):
                writer.writerow([nz,nr,rmax,i/50,(i+1)/50,*row])

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory',nargs='?',type=Path,default=ROOT/'refs'/'reference')
    run(p.parse_args().directory.resolve())
