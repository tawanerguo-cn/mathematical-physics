"""Exact Krylov projection of the terminal GPL connection at fixed z.
Rows with all b-powers share a single rational reduced basis. The basis
contains every Hermite output and is closed under the dlog matrices."""
from v20fourw_transport import *
from flint import fmpq_mat as Mat
from collections import defaultdict

def reduce(table,h,verbose=False):
    st=time.time()
    degree=[len(l)+2*len(d)+len(w)for l,d,w in table['states']]
    outputs=defaultdict(list)
    for c,row in enumerate(h['rows']):
        for i,j,t,p in row:outputs[i].append((4*c+j,t,p))
    # Row span of every A(k), R(k), and their successive derivatives.
    proj=[];down={};piv={};rows=[]
    for r in range(3,-1,-1):
        # Form the matrix of output rows and incoming dlog rows. Collapse
        # proportional columns first to reduce the size of exact elimination.
        incoming=defaultdict(list)
        for label,vec in down.items():
            for i,w in vec.items():
                if w:incoming[i].append((label,w))
        heads={};factors={};IDs={};columns=[]
        for i,dg in enumerate(degree):
            if dg!=r:continue
            a=[]
            for c,t,s in outputs[i]:
                for source,L in enumerate((t,s)):
                    for k,u in enumerate(L):
                        if u!='0':a.append(((c,source,k),Q(u)))
            a.extend(incoming[i])
            if not a:continue
            m=a[0][1]
            sign=tuple((IDs.setdefault(j,len(IDs)),v/m)for j,v in a)
            if sign not in heads:
                heads[sign]=(len(columns),m)
                columns.append((i,a))
            col,n=heads[sign]
            factors[i]=(col,m/n)
        M=Mat(len(IDs),len(columns))
        for i,(_,a)in enumerate(columns):
            for j,v in a:M[IDs[j],i]=v
        E,rank=M.rref()
        size=len(proj)
        idx=0
        for j in range(rank):
            while E[j,idx]==0:idx+=1
            assert E[j,idx]==1
            piv[columns[idx][0]]=size+j
            idx+=1
        new=[]
        for j in range(rank):
            row=[(i,E[j,u]*m)for i,(u,m)in factors.items()if E[j,u]]
            new.append(row)
        if verbose:print('rank',r,M.nrows(),M.ncols(),rank,'elapsed',time.time()-st,flush=True)
        for (i,f),vec in down.items():
            rows[i].extend([piv[k],f,c]for k,c in vec.items()if c and k in piv)
        down=defaultdict(Counter)
        for row in new:
            i=len(proj);proj.append(row);rows.append([])
            for y,t in row:
                for k,f,c in table['matrix'][y]:down[i,f][k]+=t*c
    result=dict(table)
    result['matrix']=rows
    result['states']=[table['states'][i]for i in piv]
    out=dict(h)
    out['rows']=[[[piv[i],j,v,w]for i,j,v,w in row if i in piv]for row in h['rows']]
    if verbose:print('compressed',len(proj),sum(map(len,rows)),sum(map(len,out['rows'])),time.time()-st,flush=True)
    return result,out,proj

if __name__=='__main__':
    d=specialize(read(),Q(1,2))
    h=read('hermite')
    reduce(d,h,True)
