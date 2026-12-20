"""Sequential 7/15 replay by disjoint support. Each accepted cell is restartable."""
import os,sys,time
from v20rfseven_guard import install,memory
def command(group,limited=False):
    install()
    if limited:
        while memory()<=6:time.sleep(12)
    from v20rfseven_vector import runset,info,external,archive
    os.environ.setdefault('V20RFSEVEN_BLOCK','1')
    def calc(branch,names,pack=5,columns=None):
        runset((branch,),names,cols=columns,show=True,limit=limited,pack=pack)
    if group in ('desc','S','J'):
        for k in (('S','J')if group=='desc'else(group,)):
            calc(k,None)
    if group=='direct':
        from v20rfseven_leaf import solve
        from v20rfseven_gauge import measure
        solve()
        measure('direct','e12_j13')
        calc('direct',None)
    if group=='native':
        G=info(group)['groups']
        names=sorted(G,key=lambda n:(len(G[n]['p']),G[n]['count']))
        for n in names:
            p,K=tuple(G[n]['p']),tuple(G[n]['K'])
            if external(group,p,K)or(4 in p and len(p)>1):continue
            if n=='e1_j9_13':
                from v20rfseven_lastone import run
                run()
            else:calc(group,(n,))
    if group=='pair':
        from v20rfseven_union import go
        go(('04','24'),limited=limited)
        os.environ.setdefault('V20RFSEVEN_NATIVE','6')
        runset(('native',),('e24_j12',),show=True,limit=limited,mode='source',pack=5)
        for cols in ([4,6],[0,1],[2]):
            go(('j7',),cols,limited=limited)
            runset(('native',),('e24_j3',),cols=cols,show=True,limit=limited,mode='source',pack=5)
    if group=='bare':
        from v20rfseven_bare import projection
        os.environ.setdefault('V20RFSEVEN_NATIVE','6')
        os.environ.setdefault('V20RFSEVEN_FOLD','1')
        os.environ.setdefault('V20RFSEVEN_PIECE','1910000')
        for c in (4,0,1,2):
            if archive('native_bare'+str(c)):continue
            if limited:
                while memory()<=6:time.sleep(12)
            os.environ['V20RFSEVEN_SLICE']='2'if c in (0,2)else'1'
            if c==2:
                # The largest FAA cell has D02=0. Its compact determinant
                # jets leave about half the monomials after the first axis.
                old=os.environ['V20RFSEVEN_PIECE']
                os.environ['V20RFSEVEN_PIECE']=str(min(1550000,int(old)))
                try:projection(c,[4],mode='source')
                finally:os.environ['V20RFSEVEN_PIECE']=old
            projection(c)
    if group not in ('direct','desc','S','J','native','pair','bare'):
        raise ValueError(group)
if __name__=='__main__':command(sys.argv[1],'--limit'in sys.argv)

