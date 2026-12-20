"""Reproducible contour configuration for the single 02 edge."""
from v20rb7_more import build
from v20rb7_compress import *

if __name__=='__main__':
    import sys
    T=inputs((357,))
    build('357',T,compile2(T),fastedge,sys.argv[1:],settings=((8,'.0033',150),(10,'.0018',188)),
          check=((187,'1e-10','1e-11'),(230,'1e-14','1e-15')),precision=980)
