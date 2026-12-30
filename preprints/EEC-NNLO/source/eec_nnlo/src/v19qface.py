"""Extract all uncompressed triple projections, fourth first derivatives, fifth second coefficients."""
from v17face import *
import inspect
def fall2(a,b,i):
    u,v,w=1,0,0
    for j in range(i):u,v,w=u*(a-j),v*(a-j)+u*b,w*(a-j)+v*b
    return u,v,w
def face_code():
    s=inspect.getsource(face).replace("def face(","def qface(").replace("order=4","order=3").replace("in (0,1)]","in (0,1,2)]").replace("<=order+1","<=order+2")
    s=s.replace("a,b=1,0","a,b,r=1,0,0").replace("u,v=fall(q,t,times[j]);a,b=a*u,b*u+a*v","u,v,w2=fall2(q,t,times[j]);a,b,r=a*u,b*u+a*v,r*u+b*v+a*w2").replace("if not a and (not b or h==order):continue","if not any((a,b,r)[:h-order+1]):continue")
    s=s.replace("for c,(x,y) in wt.items():","for c,(x,y,z2) in wt.items():").replace("u=x*a if h==order else x*b+y*a","u=(x*a,x*b+y*a,x*r+y*b+z2*a)[h-order]").replace("if h==order+1 and x*a:counts['check'+c][times]+=poly*(val*x*a)","if h>=order+1 and x*a:counts['lead'+c][times]+=poly*(val*x*a)").replace("assert not c.startswith('check')","assert h<5 or not c.startswith('lead')")
    return s
exec(face_code())
def work(e):
    P=polys(e)
    return e,[qface(e,data[e],ids,L,trace[e],P) for ids,L in jobs[e]]
def run():
    global data,jobs,trace
    data={tuple(d['masks']):d for d in json.load(open(root/'results/v16all.json'))}
    jobs={tuple(e):S for e,_,S in json.load(open(root/'results/v17third.json'))if S}
    trace=traces2(jobs,('RRg','RRi','RRs'),True)
    start=time.time();out=[]
    with Pool(2) as pool:
        for i,(e,L) in enumerate(pool.imap(work,sorted(jobs))):
            if i%40==0:print(i,len(jobs),time.time()-start,flush=True)
            out.append([e,L])
    print(Counter((len(ids),len(free),tuple(M))for e,L in out for ids,free,M in L))
    with gzip.open(root/'build/v19qface.json.gz','wt')as f:json.dump(out,f)
if __name__=='__main__':run()
