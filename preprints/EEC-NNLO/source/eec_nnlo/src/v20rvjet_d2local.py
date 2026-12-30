"""Form the Taylor series by an ordered convolution of linear root factors."""
from v20rvjet_fastpush import *
from unittest.mock import patch
import v20jric_local as local
class Local(local.Taylor):
    def run(self,T):
        # The Y table is already over a,h, with no auxiliary C coordinate.
        # The convolution columns are in the basis 1+a,1+h,1+a+hc in
        # local.mixY. Use the unshifted coordinates instead.
        with patch.multiple(local,a=a-1,h=h-1,rat=lambda L,aux:rational(L),unpack=lambda D,aux:decode(D)):
            return super().run(T)

