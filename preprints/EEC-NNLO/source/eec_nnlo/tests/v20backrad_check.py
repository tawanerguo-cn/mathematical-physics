"""Physical permutations, independent four-leg extraction, and two-loop moment checks."""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
from v20backrad_two import results,run,json
from v20backrad_uv import verify
from v20backrad_sum import data
from v20backrad_deriv import correction
def check():
    direct=run()
    assert direct==run(True)
    assert direct==json.loads((results/'v20backrad_two.json').read_text())
    assert data()==json.loads((results/'v20backrad.json').read_text())
    assert correction()==json.loads((results/'v20backrad_deriv.json').read_text())
    uv=verify()
    assert json.loads((results/'v20backrad_uv.json').read_text())==uv
    print('All seven colors agree after detector interchange, and all 24 UV coordinates agree.')
if __name__=='__main__':check()

