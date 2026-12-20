"""Finite part of r^rho/a^(-rho) at a=infinity in the harmonic chart."""
from v20rfamix_ang import raw,b,one,zero0,clean,target,defaultdict
import v20endFAres as R
import v20endFAword as W
import v20endFApoleexact as E

def face(color,part=1,indices=None):
    T=defaultdict(zero0)
    def push(n,v,log=1,X=0,P=0,y=0,h=0,M=0):
        if not v:return
        a=list(n)
        a[0]+=X;a[1]+=P;a[2]+=y;a[8]+=h;a[18]+=M
        T[log,tuple(a)]+=v
    for case in (1,3):
        swap=int(case==3)
        for (g,u),v in raw(case,color).items():
            d=sum(u[j]for j in (3,4,10,16,17))
            if d < -1:continue
            assert d<=0
            a=list(u)
            a[1]+=swap*a[16]
            a[2]+=swap*a[16]
            a[8]+=a[10]
            a[18]+=a[17]
            for j in (3,4,10,16,17):a[j]=0
            if d==-1:
                push(a,v)
                continue
            push(a,v*(u[4]+u[16]+u[17]+2*b))
            push(a,v*(u[10]-2*b),h=-1)
            push(a,v*u[16],X=1,P=-swap,y=-swap)
            push(a,v*(u[17]+2*b),X=1,M=-1)
            if g:push(a,v*(2*b)/(1+b),X=1,P=1-2*swap,y=1-2*swap,M=-1)
            push(a,-b*v,0,h=-1)
    return clean(T)

def evaluate(color):
    R.results=W.results=E.results=target
    R.face=face
    ans=R.evaluate(color)
    path=target/f'v20endFApoleexact_781_1_{color}.json'
    if not any(ans):
        import json
        path.write_text(json.dumps(dict(color=color,powers=list(range(-7,2)),b=['0']*9))+'\n',encoding='utf8')
    return ans
if __name__=='__main__':
    import sys
    for c in map(int,sys.argv[1:]):evaluate(c)
