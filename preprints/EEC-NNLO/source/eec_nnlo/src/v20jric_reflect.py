"""Second chart on the physical i1 terms. Reflect the 01 pair whenever
this introduces no inverse q in the new chart; sum both orientations."""
from v20jric_exact import *
import v20jric_extra as alternate

def reflect(c,E):
    out=defaultdict(R);m=n=0
    for det in range(3):
        for pw,nu,eta,A,val in fullterms(c,E,1,det):
            n+=1;nu=tuple(map(int,nu))
            p,q,f,x,y,r,v,w,d,g=map(int,pw)
            if f>=0 and v>=0:
                pw=(p,f,q,y,x,r,w,v,d,g)
                h=(1,0,2)[det];m+=1
            else:h=det
            for j,t,a,z in alternate.charts(pw,h):
                p,q,f,x,y,r,v,d,g=a
                x0,y0,r0=x+int(j!=2),y+int(j!=1),r+int(j!=0)
                power=(1+q+f+r0-2*g+t,1+p+x0+y0+v-2*g+d,-g,r0-g,-2-r0-x0-y0-v+2*g-d)
                out[j,power,x0,y0,v,f,q,g,nu,eta,A]+=val*z
    return {k:v for k,v in out.items()if v},m,n

def run(c='FFA',E=(3,6,7)):
    tau=time.time()
    D,m,n=reflect(c,E)
    print('reflected',m,n,len(D),flush=True)
    V=[[]for _ in range(8)]
    for j in range(3):
        R0=Fast(j);T=alternate.materialize(D,j)
        L=grouped(2,R0,grouped(1,R0,first(R0,T),False),False)
        K=kernel6(j)
        for (p,i,g),w in L.items():
            gamma=reg(g)
            for k,z in enumerate(w.coeffs()):
                if not z:continue
                assert k>=1
                for l in range(8-k):
                    V[k+l].append(s.Rational(str(z))*sum(gamma[q]*K[l-q][i]for q in range(l+1)))
        R0.clear()
        print(j,round(time.time()-tau,3),flush=True)
    Y=[s.expand(s.Add(*items))for items in V]
    raw=json.loads((results/'v20jric_answer.json').read_text(encoding='utf8'))
    row=next(x for x in raw['terms']if x['color']==c and x['E']==list(E))
    Z=[s.sympify(row['A3_RV_b'][str(k)])for k in range(-6,2)]
    delta=[s.expand(x-y)for x,y in zip(Y,Z)]
    print('delta',delta)
    assert not any(delta)
    obj=dict(color=c,E=E,raw=n,reflected=m,alternative_A3_RV_b=list(map(str,Y)),delta=list(map(str,delta)))
    (results/'v20jric_reflection.json').write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
