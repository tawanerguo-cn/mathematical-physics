"""Half-angle checks for shapes 230 and 234."""
from v20rb7_equal import *
if __name__=='__main__':
    import sys
    T=inputs((230,234))
    build('equal',T,equal_table(T),equal,sys.argv[1:],settings=((8,'.0035',154),(10,'.0018',187)),
          check=((175,'1e-11','1e-12'),(212,'1e-15','1e-16')),precision=675)


