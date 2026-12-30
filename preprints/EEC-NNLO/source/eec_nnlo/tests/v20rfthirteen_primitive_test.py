"""Verify the transfer primitive before q integration, without an angular reduction."""
from v20rfthirteen_primitive import pref
from v20rfthirteen_tri import b,zero

def check():
    # If L=1-q and V=vy q then (1-U)^r=(L+V-t)^r/V^r.
    # At the lower endpoint expand (L+V)^(r-j) by the power V^k.
    # The resulting signed binomial sum must equal the rising-factorial beta.
    from math import comb
    count=0
    for m in range(7):
        for r in range(7):
            for k in range(r+1):
                direct=sum((b*(-1)**j*comb(r,j)*comb(r-j,k)/(m+1+j+2*b)
                            for j in range(r-k+1)),zero())
                assert not (direct-pref(m,r,k))
                count+=1
    print('exact transfer primitive weights',count)

if __name__=='__main__':check()
