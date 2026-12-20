from v19qcut import *
def check():
    total=json.load(open(root/'results/v19qcut.json'))
    assert len(total)==251
    D={tuple(d['masks']):d for d in json.load(open(root/'results/v16all.json'))}
    for e,ids,free,p,F in total[::31]:
        assert correction(D[tuple(e)],tuple(e),ids,free,None)==[p,F]
    number=0
    for e,d,R,L in readall(True):
        for ids,free,M in L:
            if len(ids)!=3:continue
            rest,W,q=dimension(d,R,ids,free)
            for c,(N,D) in M.items():
                u=degrees(N,D,W)
                if min(u)>0:continue
                parts=list(regular(d,R,ids,free,c,M))
                # Check vanishing in every active radial direction at exact rational transverse point.
                for j in np.where(u==0)[0]:
                    vec=W[j];acc=Q(0)
                    for P,F in parts:
                        def loc(p):
                            r=min(sum(i*k for i,k in zip(m,vec))for m in supp(p))
                            q=initial(p,vec)
                            return r,q(*[Q(i+1,i+3)for i in range(len(free)+1)])
                        a,v=loc(P)
                        for f,k in F:
                            b,w=loc(f);a-=k*b;v/=w**k
                        assert a>=0
                        if not a:acc+=v
                    assert not acc
                number+=1
                if number==5:
                    print('v19q corrected 4-face logs and exact 3-face counterterms OK')
                    return
    raise AssertionError
if __name__=='__main__':check()
