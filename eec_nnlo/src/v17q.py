from v17face import *
def work(e):
    P=polys(e)
    return e,[face(e,data[e],ids,L,trace[e],P,3) for ids,L in jobs[e]]
def run():
    global data,jobs,trace
    data={tuple(d['masks']):d for d in json.load(open(root/'results/v16all.json'))}
    jobs={tuple(e):S for e,_,S in json.load(open(root/'results/v17third.json'))if S}
    # Even the b^2 terms cannot multiply a fifth pole.
    high={e for e,g in jobs.items() if any(len(ids)>=5 for ids,L in g)}
    assert not any(e in high for c,w,E,N in rrblocks('RRq') for e,p in trans(tuple(E)))
    trace=traces2(jobs,('RRq',))
    for e in list(jobs):
        bank={''.join(map(str,m)) for T in trace[e].values()for m in T}
        jobs[e]=[(ids,L)for ids,m in jobs[e]if (L:=sorted(bank.intersection(m)))]
        if not jobs[e]:del jobs[e]
    print(Counter(len(i)for S in jobs.values()for i,m in S),flush=True)
    start=time.time();out=[]
    with Pool(4) as pool:
        for i,(e,L) in enumerate(pool.imap(work,sorted(jobs))):
            if i%10==0:print(i,len(jobs),time.time()-start,flush=True)
            out.append([e,L])
    print(Counter((len(ids),len(free),tuple(M))for e,L in out for ids,free,M in L))
    with gzip.open(root/'results/v17q.json.gz','wt')as f:json.dump(out,f)
if __name__=='__main__':run()
