"""Uncut matter and Faddeev-Popov loops on the off-shell g -> gg current."""
from v4g_tree import *
from abel5 import pair

def closed():
    # X and Y denote the open quark line and the 3g end of the self energy.
    X,Y=-5,-6
    L=E[-1];k,r=E[2],E[3]
    LP=K((2,3,4))
    def current(tag,color,c,lines,ext,loop):
        for h,w,f,d in insert(((2,3),),((1,X,(),()),)):
            yield tag,color,c*h,w,lines,tuple(sorted(ext+tuple(mask(m[:4]) for m in d))),loop
    for sign,lines in pair((X,LP,A,K((3,4)),B,L)):
        yield from current('quark','FAf',4*sign,lines,(12,),(0,8,12))
    for lines in [((X,L),(A,LP),(B,K((3,4)))),((X,LP),(A,K((3,4))),(B,L))]:
        yield from current('ghost','FAA',Fraction(1,2),lines,(12,),(0,8,12))
    for v,Z,end in three(A,k,B,r):
        for sign,lines in pair((X,LP,Y,L)):
            yield from current('quark','FAf',-4*sign*v,lines+((Y,Z),end),(12,12),(0,12))
        yield from current('ghost','FAA',-v,((X,L),(Y,LP),(Y,Z),end),(12,12),(0,12))
