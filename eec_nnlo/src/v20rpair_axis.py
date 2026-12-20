"""Generate the integer-form dlog recurrence, avoiding any finite-b inversion."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20rpair_euler import *
from v20rpair_fast import build
from v20rvjet_euler import factor
def write_axis(E,file):
    slots={factor(g)[1]:i for i,g in enumerate(pieces+[a-1]) if i and i!=2}
    slots[()]=0
    print(E.n,len(E.poles),file=file)
    print(*(slots[factor(u)[1]] for u in E.poles),file=file)
    for i in range(len(E.poles)):
        for j in range(len(E.poles)):
            if i==j:print('0 0',file=file);continue
            c,m=E.diff(i,j)
            assert abs(c)==1
            print(slots.get(m,-1),-int(c),file=file)
    op=[];m=len(E.M);simple=[]
    def put(T,L,i,j):
        for u,row in enumerate(L.tolist()):
            for v,x in enumerate(row):
                if x:
                    assert x.q==1,(E.name,i,u,j,v,x)
                    T.append((i,u,j,v,int(x)))
    for i,A in enumerate(E.M+[sum(E.M,Mat(E.n,E.n))]):
        R=eye(E.n)
        for n in range(4):
            for j,B in enumerate(E.M):
                if j!=i and not (i==m and j==0):put(op,R*B,i,j+n*m)
            R=R*A
    for i,F in enumerate(E.Y):put(simple,F*(2520 if E.name=="X" else 1),i,0)
    for row in [op,simple]:
        print(len(row),file=file)
        for p in row:print(*p,file=file)
def make():
    with (build/'v20rpair_axis.txt').open('w',encoding='ascii')as file:
        for sev in range(2):
            G=chain(sev)
            for e in G:write_axis(e,file)
if __name__=='__main__':make()
