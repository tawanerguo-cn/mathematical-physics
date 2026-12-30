"""Retained 012,023,0123 denominators from J7. Split by the angular pole."""
from v20endFAJ7red import read,results,groups
from v20endFAred import red1
from v20endFAtransport import integrate

def table():
    plain=[]
    edge=[]
    for c in (0,1,2):
        for (I,p,J),V in read(c).items():
            if I!=(7,13,15):continue
            assert (J==(7,))==(1 not in p and 4 not in p)
            for j,X,D,z,_ in V:
                if not J:
                    assert D[3]==0 and min(D[1],D[4])==-1 and max(D[1],D[4])==0
                    assert X[3]>=-1
                (plain if J else edge).append((c,j,X,D,int(z.p),int(z.q)))
    groups()[761]=[7,13,15],[7],plain
    groups()[762]=[7,13,15],[],edge
def run():
    table()
    for c in (0,1,2):
        red1(761,c,False)
        integrate(761,c)
if __name__=='__main__':run()
