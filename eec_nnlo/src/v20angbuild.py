"""Compile unfitted RR and colour-inserted four-body jets."""
from pathlib import Path
import subprocess
import numpy as np
import v19forest as r
root=Path(__file__).resolve().parents[1]
folder=root/'build'/'v20ang'
import os
lib=folder/('angular.dll' if os.name=='nt' else 'angular.so')
def header():
    P,M,E,G,A,B,H,K,C=r.compile_trace()
    coef={}
    for a,u,v,w in zip(A,B,H,K):
        col,q=C[a]
        if q>2:continue
        t=coef.setdefault((v,u),np.zeros(18))
        t[3*r.cols.index(col)+q]+=w*(-1)**q
    data=dict(perm5=P,den5=E,mon5=G,pair5=np.array(list(coef)),wt5=np.array(list(coef.values())))
    P,n,d,A,Z,F=r.four()
    data['order4']=P;data['mix4']=Z
    tab={}
    for term,ms,w in zip(n,d,F.T):
        q=term[-1]
        if q>2:continue
        num=tuple(t for i,count in enumerate(term[:6]) for t in [i]*count)
        assert len(num)<=3
        key=tuple(ms)+num+(6,)*(3-len(num))
        tab.setdefault(key,np.zeros(21))[q::3]+=w*(-1)**q
    data['code4']=np.array(list(tab))
    data['wt4']=np.array(list(tab.values()))
    k,j=np.nonzero(data['wt4'])
    data['mixidx']=np.array([k,j]).T
    data['mixval']=data.pop('wt4')[k,j]
    def formatarr(k,v):
        typ='double' if v.dtype.kind=='f' else 'int'
        f=(lambda t:str(int(t)) if t==int(t) else str(float(t)))
        return 'static constexpr '+typ+' '+k+''.join(f'[{i}]'for i in v.shape)+'={\n'+',\n'.join(','.join(map(f,row)) for row in v.reshape(-1,v.shape[-1]))+'};\n'
    return ''.join(formatarr(k,v)for k,v in data.items())
def build():
    folder.mkdir(exist_ok=True,parents=True)
    (folder/'exact.h').write_text(header(),encoding='utf-8')
    subprocess.run(['g++','-std=c++17','-march=native','-O3','-fno-math-errno','-shared',('-static' if os.name=='nt' else '-fPIC'),'-Ibuild/v20ang','src/v20angbulk.cpp','-o',str(lib)],cwd=root,check=True)
if __name__=='__main__':build()

