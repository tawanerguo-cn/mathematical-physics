"""Rank-lowering mirror terms of the RR internal double gap."""
from v20rfseven_guard import install
if __name__=='__main__':install(885)
from v20backdual_four import *
from v20backgap12_mirror import reflected_families
def mirror(k,want=(*TAGS,'A7_C1')):
    for fs,rows in reflected_families(k).items():
        tag=gauss.tag(fs)
        if tag not in want:continue
        if tag=='A7_C1':
            m=gauss.H(fs)
            num,f,u,v,B=m.expand(rows)
            d=defaultdict(P)
            for col,p in num.items():
                for (i,j,x,n),q in p.terms():
                    z=d[col,int(i)+1-B[1],int(j)+1-B[3],int(x)]
                    z[int(n)]+=q
            h=(tag,f,B,u,v,d)
        else:h=array(k,tag,fs,rows)
        yield h
def main():
    for k in (3,2):
        for h in mirror(k):
            if h[0]=='A7_C1':t=one(h,1,1)
            else:t=contract(h)
            print(k,h[0],len(t),formula(t)['0'],flush=True)
            write(f'm_{k}',h[0],t)
if __name__=='__main__':main()
