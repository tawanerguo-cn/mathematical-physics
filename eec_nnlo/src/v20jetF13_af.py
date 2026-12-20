"""FAf subset with direct Jacobi coordinates. See v20jetF13_partition.json."""
from v20jetF13_partition import rows
import v20jetF13_orth as O
import v20jetF13_red as R
import v20jetF13_shared as G
from v20jetF13 import ctx

def source():
    for category,I,p,J,k,X,D,v in rows():
        if category not in ('orth','shared'):continue
        extra=int(5 in J or 12 in J)
        assert sum(X)==2*len(I)+len(J)-5
        yield (len(I),J),extra,k,X,D,v

scope=('FAf, K3q;4. Exclusively owner=uvmaster in v20jetF13_partition.json. '
       'I=[],J=total is the sum of this subset. Other FAf rows are excluded.')

def run():
    R.save(source,'_af')
    G.solve('_af')
    ctx.cap=12
    O.save(source,'_af',2466,scope)

if __name__=='__main__':run()
