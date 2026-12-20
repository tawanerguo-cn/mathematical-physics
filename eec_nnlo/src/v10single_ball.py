"""Rigorous enclosures for the simple pole and finite correlated term of the v9 triple extension."""
from v10single_pair import verify_ap,read,root,json,log,x,y,e,I
from flint import arb,ctx,arb_mat,fmpq
from functools import lru_cache
import sys
def grid(n):
    # normalized Chebyshev moments with weights log^p x on [0,1]
    pi=[1];pj=[-1,2];mom=[[],[],[]]
    for j in range(n):
        for k,f in enumerate((1,-1,2)):
            mom[k].append(sum(fmpq(f*c,(i+1)**(k+1)) for i,c in enumerate(pi)))
        pl=[0]*(len(pj)+1)
        for i,c in enumerate(pj):pl[i]-=2*c;pl[i+1]+=4*c
        for i,c in enumerate(pi):pl[i]-=c
        pi,pj=pj,pl
    D=[arb(j*2+1)/(2*n) for j in range(n)]
    F=arb_mat([[1]+[2*(q*k).cos_pi() for k in range(1,n)] for q in D])
    t=[(1+q.cos_pi())/2 for q in D]
    w=(F*arb_mat(mom).transpose()).transpose().tolist()
    for i,row in enumerate(w):
        r=[a/(b*n)for a,b in zip(row,t)]
        w[i]=r+[-sum(r)]
    return t+[arb(0)],w
def coeffs(n,aps):
    P=arb.pi()**2/6
    table=json.loads((root/'results/v9ordered.json').read_text())
    t,w=grid(n)
    i,j,k=w
    # Integration weights including the two axis differences
    def dot(a,b):return [r*s for r in a for s in b]
    W=dot(i,i);U=dot(i,j);T=dot(j,i);V=dot(i,k);J=dot(j,j)
    F1=[2*(a-b)+c for a,b,c in zip(T,W,U)]
    F2=[a+b for a,b in zip(F1,U)]
    F0=[2*(a-b)+3*c/2 for a,b,c in zip(J,U,V)]
    del T,V,J
    # factor denominators before numerical evaluation
    Y=arb_mat([[r**l for l in range(13)]for r in t]);YT=Y.transpose()
    @lru_cache(None)
    def den(i,j,k,l):
        return [((1+r)**i*(1+s)**j*(1+r*s)**k*(1+r+r*s)**l) for r in t for s in t]
    def evalpair(pair):
        p,q=map(read,pair)
        assert sum(abs(w)*fmpq(9,8)**int(z[5]+z[6]) for z,w in p.terms())<3000000
        prod,fa=q.factor();assert prod==1
        ix=[1+x,1+y,1+x*y,1+x+x*y,1+e]
        a=[0]*5
        for d,j0 in fa:a[ix.index(d)]=int(j0)
        assert max(a)<=4 and a[-1]<=1
        dn=den(*a[:4])
        data=[arb_mat(13,13) for _ in range(3)]
        for z,f in p.terms():
            assert max(z[5:7])<=12 and sum(z)==z[5]+z[6]+z[10]
            if z[10]<3:data[int(z[10])][int(z[5]),int(z[6])]=arb(f)
        out=[]
        for M in data:
            val=[z/g for z,g in zip((Y*M*YT).entries(),dn)]
            if a[-1] and out:val=[a-b for a,b in zip(val,out[-1])]
            out.append(val)
        return out
    L=[];A=[];B=[];C=[]
    for r in t:
        for s in t:
            D=1+r+r*s;L.append(D.log())
            for dest,v in [(A,s*D/((1+s)*(1+r*s))),(B,s/((1+s)*(1+r))),(C,r*r*s/((1+r)*(1+r*s)))]:
                l=(1-v).log();dest.append((l,v.polylog(2)+l*l/2))
    log('angular',n)
    out={}
    for key,row in table.items():
        z0,z1,z2,z3,z4=[evalpair(pair) for pair in row+[aps[key]]]
        v0=arb(0);v1=arb(0)
        for j,r in enumerate(L):
            # A and B with the AP projection subtracted
            b0=z0[0][j];b1=z0[1][j]-2*r*b0
            b2=z0[2][j]-2*r*z0[1][j]+(2*r*r+P)*b0
            a1=z3[1][j]-z4[1][j]+b0*A[j][0]
            a2=z3[2][j]-z4[2][j]+z0[1][j]*A[j][0]-b0*A[j][1]
            for y0,y1 in [(B,z1),(C,z2)]:
                a1+=y1[1][j]+y1[0][j]*y0[j][0]
                a2+=y1[2][j]+y1[1][j]*y0[j][0]+y1[0][j]*y0[j][1]
            a2-=3*r*a1+9*r*r*b0/2
            a1+=3*r*b0
            v0+=W[j]*(a1+b1)+U[j]*b0
            v1+=W[j]*(a2+b2)+F1[j]*a1+F2[j]*b1+F0[j]*b0
        err=arb(0,arb(10)**22/arb(2)**n)
        val=[-3*v0+err,3*v1+err]
        log(key,val)
        out[key]=list(map(str,val))
    return out
if __name__=='__main__':
    ctx.prec=188
    n=int(sys.argv[1]) if len(sys.argv)>1 else 164
    vals=coeffs(n,verify_ap())
    if n==164:
        (root/'results/v10single_ball.json').write_text(json.dumps(dict(n=n,prec=ctx.prec,powers=[-1,0],residual=vals),indent=1)+'\n')
