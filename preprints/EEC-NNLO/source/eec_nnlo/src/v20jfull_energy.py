"""Remove J=5 from the genuine four-cycle by the projective energy IBP."""
from v20jfull_face import *
def derive(U):
    cycle=[];left=[];right=[]
    for j,X,D,q,idx in U:
        z=X[0]+X[2]+3
        assert z in (2,3)
        assert D[0]==D[3]==D[4]==-1
        b=Rat([0,1])
        c=Rat([0]*j+[q])/(z+4*b)
        for m,v in enumerate((c*(5+8*b)).coeffs()):
            if v and m<=9:cycle.append((m,X,D,v,idx))
        for i,T,sgn in [(0,left,1),(3,right,-1)]:
            x=list(X);d=list(D)
            for a in ang[i]:x[a]+=1
            d[i]+=1
            for m,v in enumerate(c.coeffs()):
                if v and m<=9:T.append((m,tuple(x),tuple(d),sgn*v,idx))
    def reduced(L):
        B=defaultdict(Q)
        for j,x,d,q,i in L:B[j,x,d]+=q
        return [(j,x,d,q,i)for (j,x,d),q in B.items()if q]
    return {((15,),(0,3,4),()):reduced(cycle),((15,15),(3,4),(5,)):reduced(left),((15,15),(0,4),(5,)):reduced(right)}
def getall(c=0):
    ctx.cap=15
    return derive(cases(c)[((15,),(0,3,4),(5,))])
def project(D,E):
    x,y,r,s,u,v,t,a,d,c,e,w=ring().gens()
    T=1+t;V=1+v;one=ring().constant(1)
    return transform(D,E,{0:(x*v,V),2:(x,V),3:(one,T),10:(t,T)},[],[(x,1),(V,-2),(T,-2)],(0,1,5,6,11))
def forest0(k,U,show=False):
    units=treeparts(k,0,U)[1]
    if k[1]==(3,4):
        units=[(*project(D,E),(5,11,6,0,1))for D,E,p in units]
    return dict(method='forest',order=[p for D,E,p in units],b=total(checked(D,E,p,show)for D,E,p in units))
def job(show=False):
    path=results/'v20jfull_energy.json'
    wr=json.loads(path.read_text())if path.exists()else {}
    st=time.monotonic()
    for k,U in sorted(getall().items(),key=lambda a:len(a[0][1])):
        name=str(k)
        if name in wr:continue
        print('job',k,len(U),round(time.monotonic()-st,1),flush=True)
        if len(k[1])==2:w=forest0(k,U,show)
        else:w=compute(k,0,show,extra=U,extra_S=1)
        wr[name]=w
        path.write_text(json.dumps(wr,indent=1)+'\n',encoding='utf8')
        gc.collect()
    return total(v['b']for v in wr.values())
if __name__=='__main__':print(job(True))
