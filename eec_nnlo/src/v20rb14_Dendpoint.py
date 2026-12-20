"""Probe a single block of the endpoint continuation, independently of the centre ledger."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(980)
from v20rb14_Dlow import at_h
from v20rb14_Drun import *
from v20rb14_Dleft import lowering
from v20rb14_Douter import block
import sys

def part(code,idx,h,N):
    info,top,E,Y,reg=at_h(code,h,N)
    if idx==14:return projD(info,Y,h,N,False)
    div=mult(2*h+1+info[3],top-info[3])
    for F,G,off in results9(h,reg,N):
        if F.A.nrows()==idx:return F,{q:{k:v/div for k,v in row.items()}for q,row in G.items()},off
    raise KeyError(idx)
def probe(code,idx,n,steps,modes):
    ctx.prec=1100
    h=C('1.043').mid()
    F,G,off=part(code,idx,h,n)
    z=('0.01','0.25','0.5','0.75','0.99','C_parameter')
    for mode in modes:
        st=time.monotonic()
        solve=block if mode=='fast'else lowering(mode!='low1',mode=='low3')
        ans=solve(F,G,off,h,n,z,'1e-16','1e-21',steps)
        print(mode,steps,[(k,t.mid().str(13))for row in ans.values()for k,t in row.items()],round(time.monotonic()-st,2),flush=True)
if __name__=='__main__':
    probe(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),sys.argv[5:])

