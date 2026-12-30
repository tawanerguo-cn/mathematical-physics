"""Retain run hashes and check the independently regenerated C++ input files."""
from v20vvbulk_cube_run import signature
from v20vvbulk_box_run import *
FROZEN={
 'cube22.hpp':'ED664061FC14559B1ED7AE8A09D9820FE556F540C0905C3C337F074F91CFFBB1',
 'cube22.txt':'DA96DDEF521AACDB30A632F74561B4ABD81DABD35A0759BBD043BC3301450AE1',
 'geometry.hpp':'E9451F9AA15028DD662F52000A9F6E3282F3D78E82F318F4D0C93CCB83497C6E',
 'box112.hpp':'87233385D3217FA81E3D0546ED618E7DE72C9DF3C42DDB19275BC2409DEBEC16',
 'box112.txt':'A7CDC31A838BB3556497D6ED6AA89EF1CA318BF7950A79A2766A60D9F243AFBF'}
def check():
    actual={name:hashlib.sha256((folder/name).read_bytes()).hexdigest().upper()for name in FROZEN}
    assert actual==FROZEN
    inputs=[root/'src'/f for f in ('v20vvbulk_box.cpp','v20vvbulk_cube.cpp','v20vvbulk_box.py','v20vvbulk_cube_build.py','v20four.cpp')]
    sig=hashlib.sha256(b''.join(f.read_bytes()for f in [*inputs,rawpath(kind)])).hexdigest()
    result=dict(frozen_headers_and_charts=FROZEN,bytewise_regenerated=True,current_triangle=signature(),
                current_box=sig,reason='After selecting the fan via an explicit callback, all generated tables and headers were byte-identical.')
    (root/'results/v20vvbulk_provenance.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
if __name__=='__main__':check()
