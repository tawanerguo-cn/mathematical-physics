"""Replay archived N=5 terminal jets with exact integer sums and universal moments.

The replay uses only results/, including each batch ledger, without relying on
build/.  On a mixed-colour run, first recover the physical integer rows and
only then multiply by the moments.
"""
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(950)
from v20rpair_basis import parse,act,results,s
from v20input import colors
from collections import defaultdict
import io,json,gzip,hashlib,sys,re
def digest(data):return hashlib.sha256(data).hexdigest()
def read(c):
    path=results/f'v20rpair_terminal5_{c}.json.gz'
    return json.loads(gzip.decompress(path.read_bytes()))
class Reader:
    def __init__(self,header,rows):
        self.header=header
        self.rows=rows
    def open(self,*args,**kwargs):
        raw=[self.header]
        raw.extend(' '.join(map(str,(*p,*row)))for p,row in self.rows.items()if any(row))
        return io.StringIO('\n'.join(raw)+'\n')
def audit(c,basis):
    direction=[(r['id'],r['direction'][c])for r in basis if r['direction'][c]] if c<3 and basis else [(c,1)]
    header=None
    W=defaultdict(lambda:[0]*5)
    jobs=[]
    for j,a in direction:
        Y=read(j)
        if j>=10:
            row=next(r for r in basis if r['id']==j)
            assert Y['source']==row['source']
        assert len(Y['jobs'])==len(Y['tables'])
        for (name,h),text in zip(Y['jobs'],Y['tables']):
            # C++ text streams on Windows use CRLF; the JSON text is normalised.
            assert h in (digest(text.encode('ascii')),digest(text.replace('\n','\r\n').encode('ascii')))
            assert name not in jobs
            jobs.append(name)
            S=text.splitlines()
            if header is None:header=S[0]
            assert S[0]==header
            seen=set()
            for x in S[1:]:
                row=tuple(map(int,x.split()))
                assert len(row)==10 and row[:5] not in seen
                seen.add(row[:5])
                v=W[row[:5]]
                for k,z in enumerate(row[5:]):v[k]+=a*z
    data=[]
    for sev,T in enumerate(parse(5,Reader(header,W))):
        u=act(5,T,sev)
        path=results/f'v20rpair_pole5_{c}_{sev}.json'
        tab=json.loads(path.read_text(encoding='utf8'))
        for k in range(-6,-1):assert not s.expand(u.get(k,0)-s.sympify(tab[str(k)]))
        data.append(len(T))
    print(c,'terminal',data,'jobs',len(jobs),'directions',direction,flush=True)
    return dict(jobs=len(jobs),directions=direction,terminal=data,checks=10)
def main(cols):
    b=results/'v20rpair_multi5.json'
    basis=json.loads(b.read_text())['rows'] if b.exists()and not (results/'v20rpair_terminal5_0.json.gz').exists()else []
    D={}
    for c in cols:
        D[colors[c]]=audit(c,basis)
    complete=set(cols)=={0,1,2,3,4,6}
    data=dict(method='integer terminal sums before multiplying common moments',N=5,
              complete=complete,colors=D,checks=sum(t['checks']for t in D.values()))
    name='v20rpair_audit5'+('' if complete else '_partial')+'.json'
    (results/name).write_text(json.dumps(data,indent=2)+'\n',encoding='utf8')
if __name__=='__main__':main(list(map(int,sys.argv[1:])) or [0,1,2,3,4,6])
