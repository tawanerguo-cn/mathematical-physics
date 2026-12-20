"""Validation of finite vector singlet 2×0 interference in the qqbar g channel."""
import mpmath as mp
import numpy as np
import json, time, argparse
from pathlib import Path
from itertools import permutations
from amplitude_qqg import ROOT, stripped, G20, pointF, reduction, LD, g20
mp.mp.dps=44
def save(name,rows):
    path=ROOT/'results'/f'amplitude_qqg_{name}.json'
    path.write_text(json.dumps(rows,indent=2,ensure_ascii=False)+'\n')
def nodes(n):
    x,w=mp.gauss_quadrature(n,'legendre')
    return [(LD(str((t+1)/2)),LD(str(s/2))) for t,s in zip(x,w)]
def moment(n,k=3,nmax=68):
    sample=[]
    for t,s in nodes(n):
        h=t**k+(1-t)**k
        z=t**k/h
        jac=k*(t*(1-t))**(k-1)/h**2
        c=stripped(z,nmax=nmax,unsafe_endpoint=True)*jac*s
        sample.append(np.array([c,c*z*2,c*z*(1-z)]))
    return list(map(str,np.sum(sample,axis=0)))
def reference():
    p=mp.pi
    return -mp.mpf(15)/4+p**4/360-p**2*mp.zeta(3)/3-2*p**2/9+mp.zeta(3)/6+25*mp.zeta(5)/3
def moments():
    st=time.perf_counter()
    out={'warning':'LD endpoint stress test only. Do not use the 2z or contact numbers: cancellation failures at large k. See amplitude_qqg_dalitz.json instead.','stripped':'κ = (Nc-1/Nc)(Nc-4/Nc) Nγ','reference_jms_2z':str(reference()),'Jacobian':'z=t^k/(t^k+(1-t)^k)','samples':[]}
    for n,k,nmax in [(18,3,68),(32,3,72),(52,3,78),(56,4,82)]:
        total,z2,zz=moment(n,k,nmax)
        row={'n':n,'k':k,'nmax':nmax,'open':total,'2z':z2,'z(1-z)':zz,
             'delta_jms':str(mp.mpf(z2)-reference()),'inferred_delta0':str(reference()-mp.mpf(total))}
        print(row,time.perf_counter()-st,flush=True)
        out['samples'].append(row)
        save('moments_stress',out)

def dalitz(n,k=3,nmax=75):
    nodes2=nodes(n)
    def h(t):return t**k/(t**k+(1-t)**k)
    def j(t):return k*(t*(1-t))**(k-1)/(t**k+(1-t)**k)**2
    data=[]
    for a,p in nodes2:
        y=h(a)
        for b,q in nodes2:
            w=(1-y)*h(b)
            x=(1-y)*(1-h(b))
            wt=-p*q*j(a)*j(b)*(1-y)/8
            v=G20(y,w,nmax=nmax)+G20(w,y,nmax=nmax)
            self_weight=sum((1-e)**2 for e in [x,y,w])/4
            zz=x*y*w/((1-x)*(1-y)*(1-w))
            data.append(np.array([wt*v,wt*v*self_weight,wt*v*zz]))
    return list(map(str,np.sum(data,axis=0)))
def dalitz_moments():
    st=time.perf_counter()
    out={'reference_jms':str(reference()),'formula':'h(t)=t^k/(t^k+(1-t)^k), y=h(a), w=(1-y) h(b)','samples':[]}
    for n,k in [(18,3),(28,3),(42,3)]:
        tot,self_weight,zz=dalitz(n,k)
        row={'nodes_each':n,'k':k,'inclusive':tot,'delta0':self_weight,'z(1-z)':zz,'gap_JMS':str(mp.mpf(tot)-reference())}
        out['samples'].append(row)
        save('dalitz',out)
        print(row,time.perf_counter()-st,flush=True)

CHANNELS='SABCDEF'
POINTS=['0.01','0.05','0.1','0.25','0.5','0.75','0.9','0.95','0.99']
def ang_raw():
    ans={'normalization':{'S':'κ','A':'(Nc−1/Nc) Nc²','B':'(Nc−1/Nc)','C':'(Nc−1/Nc)/Nc²','D':'(Nc−1/Nc) Nc nf','E':'(Nc−1/Nc) nf/Nc','F':'(Nc−1/Nc) nf²'},
         'scheme':'EERAD3 finite 3-parton NNLO antenna, Born-normalized, a=αs/(2π)','orders':[56,92],'points':{}}
    start=time.perf_counter()
    for z in POINTS:
        out={}
        for ch in CHANNELS:
            lo=stripped(z,nmax=56,channel=ch)
            hi=stripped(z,nmax=92,channel=ch)
            out[ch]={'series':str(hi),'gap_56_92':str(abs(hi-lo))}
        print(z,out,time.perf_counter()-start,flush=True)
        ans['points'][z]=out
        save('angles',ans)

def point_all(y,w,nmax=72):
    from amplitude_qqg import prefactors
    arg=[y,w,1-y-w,1-y,1-w,y+w]
    full=pointF(y,w,nmax=nmax,channel='*')
    idx=reduction('*')[1]
    def evaluate(ch):
        p,co=prefactors(LD,ch)
        def factor(e):
            v=LD(1)
            for x,k in zip(arg,e):
                if k:v*=x**k
            return v
        v=full[[idx[k] for k in reduction(ch)[0]]]
        return -np.array([factor(e) for e in p])@co@v
    return np.array([evaluate(ch) for ch in CHANNELS])
def integral_all(z,n,nmax=72):
    z=LD(z)
    T=1/(1+np.sqrt(1-z))
    rows=[]
    for u,s in nodes(n):
        t=T*u**3
        dt=3*T*u**2
        b=1-z*t
        x,y,w=z*t*(1-t)/b,(1-z)*t/b,1-t
        val=sum(point_all(a,b_,nmax) for a,b_ in permutations((x,y,w),2))
        rows.append(val*s*dt*t*t*(1-t)**2/(8*b**3))
    return np.sum(rows,axis=0)
def ang_direct():
    start=time.perf_counter()
    ans={'map':'t=T u³','quadrature':'Gauss Legendre','samples':{}}
    data=json.loads((ROOT/'results'/'amplitude_qqg_angles.json').read_text())
    for z in POINTS:
        hi=integral_all(z,42)
        out={ch:{'GL42':str(v),'gap_to_series':str(abs(v-LD(data['points'][z][ch]['series'])))} for ch,v in zip(CHANNELS,hi)}
        print(z,out,time.perf_counter()-start,flush=True)
        ans['samples'][z]=out
        save('projection',ans)

def ang_mp():
    ans={}
    for z in ['0.5','0.99','0.01']:
        mp.mp.dps=40
        value=stripped(z,nmax=96,f=mp.mpf)
        LDvalue=stripped(z,nmax=96)
        ans[z]={'40dps':str(value),'diff_LD':str(abs(value-mp.mpf(str(LDvalue))))}
        print(z,ans[z],flush=True)
        save('mp',ans)
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('actions',nargs='+',choices=['angles','dalitz','direct','mp','moments'])
    args=parser.parse_args()
    for action in args.actions:
        {'angles':ang_raw,'dalitz':dalitz_moments,'direct':ang_direct,'mp':ang_mp,'moments':moments}[action]()
if __name__=='__main__':main()
