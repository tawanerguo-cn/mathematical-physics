"""Ordinary MZV charts for the radial/angular 13,15 slices."""
from v20rfguard import guard
if __name__=='__main__':guard(835)
import json
from v20w13 import kernels,results,emit
from v20wglobal import source,paths,cleanup

def cases():
    data=json.loads((results/'v20w13.json').read_text(encoding='utf8'))
    for (typ,m,ang),p in data['paths']:
        yield (typ,m,tuple(ang)),p

def solve(u,p):
    d=len(p['axes'])
    axes=tuple(range(d))
    if all(len(g)==1 for row in p['layers']for g in row['letters']):
        return dict(chart=p['chart'],path=''.join('abcde'[j]for j in p['axes']))
    seen=set()
    for chart,K,_ in kernels(u):
        F=source(K,axes,None)
        if F in seen:continue
        seen.add(F)
        z=paths(F,d,target=(0,1,0))
        if z:
            assert not any(z['score'])
            return dict(chart=chart,**z)

def main():
    L=[]
    for u,p in cases():
        z=solve(u,p)
        print(u,z and (z['chart'],z['path']),flush=True)
        L.append((u,z))
        cleanup()
    print('missing',[u for u,z in L if not z],flush=True)
    emit(results/'v20w13_paths.json',L)
if __name__=='__main__':main()
