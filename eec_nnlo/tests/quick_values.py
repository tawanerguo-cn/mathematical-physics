from pathlib import Path
import csv
import mpmath as m
import eec,nlo,lo
R=Path(__file__).resolve().parents[1]/'results'
m.mp.dps=45
for t in csv.DictReader((R/'nf2.csv').open()):
    z=t['z']
    a,b,c=eec.leading_nf(z,23)['total']
    assert abs(a-lo.stripped(z))<m.mpf('1e-21')
    assert abs(b-nlo.nf(z))<m.mpf('1e-21')
    assert abs(c-m.mpf(t['Cff']))<m.mpf('1e-21')
try:eec.C('0.5')
except NotImplementedError:pass
else:raise AssertionError
v=eec.C('.5',part='nf2')
assert abs(v-m.mpf('556.2389939855280723825234'))<m.mpf('1e-20')
print('all nine nf2 samples and missing-channel guard passed')
