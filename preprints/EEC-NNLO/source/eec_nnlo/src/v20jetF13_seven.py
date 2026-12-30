"""Independent FFf evaluation for (7,15^(n-1)), disjoint poles crossing 01."""
from v20jetF13 import *
import v20jetF13_red as red
import v20jetF13_shared as shared

def source():
    for I,J,P in series():
        if I not in ([7,15],[7,15,15]):continue
        for c,l,X,D,p,q in P:
            if c!=3 or sum(a<0 for a in D)<2:continue
            X,D=oriented((7,),tuple(X),tuple(D))
            assert J in ([],[5]) and D[0]<0 and D[3]<0
            yield (len(I),tuple(J)),len(J),l,X,D,Q(p,q)

def run():
    red.save(source,'_seven',True)
    shared.solve('_seven',True)
if __name__=='__main__':run()
