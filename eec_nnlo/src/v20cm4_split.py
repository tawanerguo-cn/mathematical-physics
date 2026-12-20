"""Resolve the *same* eight-chart faces by splitting only the tangential axes.
The original normal coordinates and their finite shifts stay fixed.
"""
from v20rfseven_guard import install
if __name__=='__main__':install(925)
from v20cm4_run import *

def to_parent(u,j):
    # (a,b,c,r) before splitting. r=q/b in s=0 and r=q otherwise.
    a,b,c,r,phi=u
    if j==0:a,c=a*r,c*r
    if j==1:r=r*c;a=a*r
    if j==2:r=r*a;c=c*r
    if j==3:a=a*c;r=r*a
    if j==4:c=c*a;r=r*c
    return a,b,c,r,phi

def integrated(parent,n,m,p):
    s,_,f=parent
    result={}
    for j in range(5):
        key=(s,j,f)
        _,_,_,x,y,_=chart(key)
        for kind,ok in [('X',x is not None),('Y',y is not None),('O',x is not None and y is not None)]:
            if not ok:continue
            U,W=grid(key,n,m,[p]*4,kind)
            V=to_parent(U,j)
            tot=np.zeros(6)
            for start in range(0,len(W),16384):
                sl=slice(start,start+16384)
                tot+=W[sl]@face(parent,[v[sl]for v in V],kind)
            result[f'{j}{kind}']=tot.tolist()
    return dict(key=parent,parts=result,total=sum(map(np.array,result.values()),np.zeros(6)).tolist())
def run_all():
    contours=json.loads((DEST/'v20cm4_poles.json').read_text(encoding='utf8'))['contours']
    out=[]
    for rec in contours:
        n,m=rec['orders']
        tic=time.perf_counter()
        cells=[dict(key=(0,-1,j),total=rec['cells'][j][-1])for j in range(2)]
        for s in range(3):
            for f in range(2):
                cells.append(integrated((s,5,f),n,m,rec['p']))
        row=dict(orders=rec['orders'],p=rec['p'],cells=cells,total=np.sum([q['total']for q in cells],axis=0).tolist(),
                 seconds=time.perf_counter()-tic)
        print(n,row['seconds'],row['total'],flush=True)
        out.append(row)
        save(DEST/'v20cm4_split.json',out)
if __name__=='__main__':run_all()

