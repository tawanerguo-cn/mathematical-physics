"""Join exact crossed-mass rows, including all three external structures."""
from collections import Counter
import hashlib,json,sys
import sympy as s
from v20rftwin import inputs,results,label

colors=['FFF','FFA','FAA','FFf','FAf','Fff','S']
def summary(N):
    powers=list(range(-5,1));audit=[];counts=Counter()
    for I,J,T in inputs(N):
        stats=Counter(t[0] for t in T)
        key=str((I.count(15),J))
        counts.update({(len(set(J)),c,key):v for c,v in stats.items()})
        code=json.dumps([I,J,T],separators=(',',':')).encode()
        audit.append(dict(I=I,J=J,count=len(T),by_color=stats,sha256=hashlib.sha256(code).hexdigest()))
    B={c:[s.S.Zero]*6 for c in range(7)}
    nw=n0=0
    for c in B:
        for mode in range(3):
            stats={k:v for (j,d,k),v in counts.items() if (j,d)==(mode,c)}
            if not stats:continue
            T=json.loads((results/f'{label(N,mode,c)}.json').read_text(encoding='utf-8'))
            assert T['N']==N and T['mode']==mode and T['c']==c
            assert T['counts']==stats,(mode,c,stats,T['counts'])
            assert T['powers']==list(range(-4-int(mode>0),1))
            assert len(T['powers'])==len(T['b'])
            if mode==2:
                assert not T['endpoint_residual']
                nw+=T['words'];n0+=T['endpoint_terms']
            for j,v in zip(T['powers'],T['b']):
                B[c][j+5]+=s.sympify(v)
        B[c]=[s.expand(a)for a in B[c]]
        assert not B[c][0] and all(not v.free_symbols for v in B[c])
    ans=dict(N=N,scope='RR z^(N-1+3b) crossed masses in K units. Divide by 16 for the spectrum.',
             colors=colors,powers=powers,audit=audit,records=sum(counts.values()),b=B,
             epsilon={c:[(-1)**(j%2)*v for j,v in zip(powers,T)]for c,T in B.items()},
             b_numbers={c:[str(s.N(v,32))for v in T]for c,T in B.items()},
             two_beam_words=nw,endpoint_terms=n0,endpoint_residual=[],
             finite_log_z={c:[s.expand(3**j*T[5-j]/(16*s.factorial(j)))for j in range(5)]for c,T in B.items()})
    (results/f'v20rftwin_{N}.json').write_text(json.dumps(ans,indent=1,default=str)+'\n',encoding='utf-8')
    return ans
def coefficient(c,N=1,*,finite=False):
    """Return exactly the K Laurent polynomial, or [b^0] z^(N-1+3b) K/16.
    The latter remains a partial RR contribution and uses a symbolic z.
    """
    T=json.loads((results/f'v20rftwin_{N}.json').read_text(encoding='utf-8'))
    i=colors.index(c)if isinstance(c,str)else c
    if i not in range(7):raise ValueError(c)
    if finite:
        z=s.Symbol('z',positive=True)
        return z**(N-1)*sum(s.sympify(t)*s.log(z)**j for j,t in enumerate(T['finite_log_z'][str(i)]))
    b=s.Symbol('b')
    return sum(s.sympify(t)*b**j for j,t in zip(T['powers'],T['b'][str(i)]))

if __name__=='__main__':
    T=summary(int(sys.argv[1])if len(sys.argv)>1 else 1)
    print('records',T['records'],'words',T['two_beam_words'],'endpoint',T['endpoint_terms'])
    for c,v in T['b'].items():print(colors[c],v)
