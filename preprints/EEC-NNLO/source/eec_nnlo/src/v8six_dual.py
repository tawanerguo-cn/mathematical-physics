from v8six_quad import *
def schwinger(ij,N,power=1,proj=False):
    chunks=[];tags=[]
    _,n,v,_=graph(ij)
    for ax,mode,T in dual(ij):
        p=max(degree(d)-degree(num)for _,num,d in T)
        mask=sum(1<<i for i in ax)+16*mode
        full=tuple(i for i in range(2)if mode&(1<<i) or mode==4)+ax
        for M in (projective(ax,mode)if proj else fan(ax,3 if mode==3 else True)):
            b,d=dualchart(ij,ax,M,T,mode)
            depth=int(sum(b<=0))+p+[0,1,1,2,1][mode]
            if depth<0:continue
            assert depth<=8
            c=[f'{len(b)} {mask} {n} {v} {len(T)} {depth} {p}',coeffs(ij,full,N,depth,p,True)]
            for a,x,y in zip(M.T,b,d):
                c.append(' '.join(map(str,(*a*power,x*power,y*power))))
                c.append(weights(N,x*power,y*power,depth))
            chunks.append('\n'.join(c))
            tags.append(ax)
    return chunks,tags,power
if __name__=='__main__':
    ij=tuple(map(int,sys.argv[1]));z=sys.argv[2]
    for N in map(int,sys.argv[3:]):
        t=time.monotonic()
        a=evaluate(ij,N,z,pre=schwinger(ij,N),evaluator="fast")
        print(ij,N,z,list(map(float,a)),round(time.monotonic()-t,2),flush=True)
