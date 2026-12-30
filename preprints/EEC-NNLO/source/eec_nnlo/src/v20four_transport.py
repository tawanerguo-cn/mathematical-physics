"""Numerical evaluation of the finite weight-four GPL formula.
Noncommutative substitution into convergent local series, including both
regularized endpoints. No phase-space or numerical energy quadrature."""
from v20four_anchor import anchor,R,Jet,ctx,jsonload,root
from v20four_hermite import parse,poly,her,Q
from flint import acb as C,acb_series as S,acb_poly as P
from math import prod
import json,time,sys

def as_poly(L):return P([C(t) for t in L])
def psum(s):return sum(s.coeffs(),C(0))
def end_primitive(rows,start):
    # rows[p] is the p-th log coefficient of x F'(x)
    G=[[]for i in range(len(rows)+1)]
    coeff=[p.coeffs()+[C(0)]*(ctx.cap-len(p)) for p in rows]
    for j in range(ctx.cap):
        u=C(0)
        for p in range(len(rows)-1,-1,-1):
            if not j:G[p+1].append(coeff[p][0]/(p+1))
            else:
                u=(coeff[p][j]-(p+1)*u)/j;G[p].append(u)
        if not j:G[0].append(C(0))
    G[0][0]=start-sum(G[0][1:],C(0))
    return [S(g)for g in G]

class Evolution:
    def __init__(self,table,h):
        self.N=len(table['matrix'])
        self.order=sorted(range(self.N),key=lambda i:len(table['states'][i][0])+2*len(table['states'][i][1])+len(table['states'][i][2]))
        self.mat=table['matrix']
        self.denom={s:as_poly(poly(parse(s).num,Q(h['z'])).coeffs()) for s in h['powers']}
        self.structure=h['powers']
        self.poles=[complex(v)for f in self.denom.values() for v in f.complex_roots()]
        self.rates=[(i,self.N+4*c+j,as_poly(s)) for c,color in enumerate(h['rows'])for i,j,p,s in color if s]
        self.edge=[(i,self.N+4*c+j,as_poly(p)) for c,color in enumerate(h['rows'])for i,j,p,s in color if p]
    def segment(self,start,a,d,final=False):
        var=P([a,d])
        X=S([0,1])
        chains={}
        inv=S([1]);Ln=S([1])
        shift=0;eshift=0
        for name,F in self.denom.items():
            f=F(var)
            Q0=f.coeffs()
            count=self.structure[name]
            if final and ((name=='k' and a==0) or (name=='k - 1' and a==1)):
                assert Q0[0].contains(0)
                shift+=1;eshift+=count-1
                Q0=Q0[1:]
                chains[name]=S([1])
            else:
                chains[name]=S(f.derivative().coeffs())/S(Q0)
                if final:chains[name]*=X
            U=S(Q0).inv()
            inv*=U
            if final:Ln*=U**(count-1)
        if final:assert shift==1 and eshift==4
        inv*=d
        phi={}
        for i in self.order:
            vals=[S([])]
            for r,label,c in self.mat[i]:
                for j,f in enumerate(phi[r]):
                    if j==len(vals):vals.append(S([]))
                    vals[j]+=c*chains[label]*f
            if final and self.mat[i]:phi[i]=end_primitive(vals,start[i])
            elif final:phi[i]=[S([start[i]])]
            else:phi[i]=[vals[0].integral()+start[i]]
        agg={i:[S([])] for i in range(self.N,self.N+16)}
        for i,n,F in self.rates:
            coeff=S(F(var).coeffs())
            for j,v in enumerate(phi[i]):
                if j==len(agg[n]):agg[n].append(S([]))
                agg[n][j]+=coeff*v
        if not final:
            out=[psum(phi[i][0])for i in range(self.N)]
            out.extend(start[i]+psum((inv*v[0]).integral())for i,v in agg.items())
            return out
        vals=[end_primitive([inv*y for y in V],start[i])[0][0] for i,V in agg.items()]
        # Constant coefficient of the rational boundary row times phi;
        # log x has been regularized at zero in the same coordinate.
        for i,n,F in self.edge:
            f=F(var).coeffs()[:eshift+1]
            y=phi[i][0]
            v=sum((u*y[j]*Ln[eshift-j-l] for l,u in enumerate(f) for j in range(eshift-l+1)),C(0))
            vals[n-self.N]+=v
        return vals

    def go(self,values,n,side,sign=1,point=.5):
        center=point+0j
        r=min(abs(side-u) for u in self.poles if abs(side-u)>1.e-17)
        if r<=0:raise ArithmeticError('coincident pole: use a limiting angle')
        dist=min(.125 if side==0 else .07,.34*r)
        target=side+(1-2*side)*dist+1j*min(.015,.2*dist)*sign
        ans=values
        i=0
        for goal in [center+.25j*sign,target]:
            while abs(center-goal)>1.e-14:
                radius=min(abs(center-q)for q in self.poles)
                delta=goal-center
                new=center+delta*min(1.,.53*radius/abs(delta))
                ans=self.segment(ans,C(center),C(new)-C(center))
                center=new;i+=1
        print('segments',i,'side',side,flush=True)
        return self.segment(ans,side,C(center)-side,True)

def test(n,dps,sign=1,num=1,den=2):
    if not 0<num<den or sign not in (-1,1):raise ValueError('open angle and path sign')
    ctx.dps=dps;ctx.cap=n
    data=jsonload('k')
    angle=Q(num,den)
    h=jsonload('hermite') if angle==Q(1,2)else her(data,angle)
    engine=Evolution(data,h)
    start=time.monotonic()
    z=R(num)/den
    point=.5
    if float(z)>.60:point=1.12/(1+float((1-z).sqrt()))-.12
    if min(abs(point-t)for t in engine.poles)<1.e-4:point+=.001*(1-point)
    values=[C(q) for q in anchor(data,R(point),z,4*n)]+[C(0)]*16
    print('anchor',time.monotonic()-start,flush=True)
    a=engine.go(values,n,0,sign,point)
    print('first',time.monotonic()-start,flush=True)
    b=engine.go(values,n,1,sign,point)
    ctx.cap=4
    eps=Jet([0,1])
    pref=(-2*R.const_euler()*eps).exp()/(1+eps)/(2+2*eps).gamma()
    U=[v-w for v,w in zip(b,a)]
    assert all(u.is_finite() for u in U)
    jets=[Jet([q.real for q in U[i:i+4]])*pref for i in range(0,16,4)]
    jets+=[jets[0]+jets[3],jets[1]-jets[3]/2]
    out=dict(n=n,dps=dps,sign=sign,z=str(angle),point=point,colors=['G_F','G_A','D_q','E_0','FF','FA'],powers=[-2,-1,0,1],
        max_imag=max(float(abs(u.imag).upper()) for u in U),raw=[[j[k].str(32)for k in range(4)]for j in jets])
    print('done',time.monotonic()-start,out,flush=True)
    return out
def run(n,dps,sign=1,num=1,den=2):
    out=test(n,dps,sign,num,den)
    tag=''if 2*num==den else f'{num}_{den}_'
    (root/f'results/v20four_transport_{tag}{n}.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':run(*map(int,sys.argv[1:]))
