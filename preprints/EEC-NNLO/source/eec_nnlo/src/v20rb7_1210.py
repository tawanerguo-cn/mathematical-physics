"""The two open-angle shapes with masses 7 and 12 and no extra edge."""
from v20rb7_twelve import *
from v20rb7_more import build
if __name__=='__main__':
    import sys
    T=inputs((10,133))
    build('twelve',T,full12(T),total,sys.argv[1:],settings=((10,'.006',142),(14,'.003',182)),
          check=((160,'1e-11','1e-12'),(209,'1e-15','1e-16')),precision=715)
