"""Ordinary box descendants of the primary pentagons. Contributions use b = -epsilon."""
from v20rvjet_bfast import *
from v20rvjet_bsum import contract
import v20jpent_full as jp
def easy(c,E):return all(not jp.primitive(c,E,j)[1]for j in range(3))
def pentagons(c,E,j):
    flip=13 in E
    rev=not flip and 11 not in E
    det=(1,2,0)[j] if flip else j if rev else 2-j
    for A,nu,(p,q,f,x,y,r,U,V,W,g),a in jp.fullbox(c,E,det):
        if rev:
            assert V==W==0
            yield A,nu[::-1],(f,q,p,r,y,x,U,-g),a
            continue
        assert U>=0
        if flip:
            p,q=q,p;y,r=r,y;V,W=W,V
        assert V==0
        for k in range(U+1):
            yield A,nu,(p,q,f,x,y+k,r+U-k,W,-g),a*comb(U,k)
def word(c,E):return 'bpent'+c+'_'.join(map(str,E))+('q' if 13 in E else 'p')
def pfile(c,E):return results/('v20rvjet_'+word(c,E)+'.json')
def run(which):
    t=time.time()
    L=[(c,E)for c,E in jp.families()if which=='all' or (which=='easy')==easy(c,E)]
    for flip in (0,1):
        for j in range(3):
            op=FastBox(j,flip)
            for c,E in L:
                if (13 in E)!=flip:continue
                tag=word(c,E)
                if path(tag,j).exists():continue
                D=initial(pentagons(c,E,j),flip)
                T=spread(D,j)
                print('pent',tag,j,summary(T),time.time()-t,flush=True)
                if T:process(op,T,tag,j)
                else:stash(tag,j,{})
            op.clear()
def results_for(which):
    for c,E in jp.families():
        if which!='all'and (which=='easy')!=easy(c,E):continue
        tag=word(c,E)
        if not all(path(tag,j).exists()for j in range(3)):continue
        values=merge(*(contract(tag,j,int(13 in E))for j in range(3)))
        print(c,E,values,flush=True)
        pfile(c,E).write_text(json.dumps(values,indent=2,default=str)+'\n',encoding='utf8')
if __name__=='__main__':
    choose=sys.argv[1]if len(sys.argv)>1 else 'easy'
    if 'sum'not in sys.argv:run(choose)
    results_for(choose)

