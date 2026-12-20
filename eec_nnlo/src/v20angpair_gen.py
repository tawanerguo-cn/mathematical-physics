from pathlib import Path
from v9cone_b import code
root=Path(__file__).resolve().parents[1]
def generate():
    (root/'src/v20angpair_k.hpp').write_text('// Generated with v20angpair_gen.py. T and sq supplied in enclosing namespace.\n'+code(3)+code(4),encoding='utf8')
if __name__=='__main__':generate()
