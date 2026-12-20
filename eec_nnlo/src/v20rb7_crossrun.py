"""Half-angle checks for shapes 30, 170 and 341."""
from v20rb7_cross import *
if __name__=='__main__':
    import sys
    T=inputs((30,170,341))
    build('cross',T,cross_table(T),cross,sys.argv[1:],settings=((10,'.006',125),(14,'.003',155)),
          check=((160,'1e-11','1e-12'),(198,'1e-15','1e-16')),precision=620)
