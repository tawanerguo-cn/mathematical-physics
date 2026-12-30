"""Inclusive analytic pole check, *not* a pointwise EEC cancellation proof."""
import re
import json
import io
import tarfile
import hashlib
import urllib.request
from pathlib import Path
import sympy as s

BASE=Path(__file__).resolve().parents[1]
HASHES={
 'two':'23d0f420d0c12332843e27cd2689175768b4d9c7d4b400cd84e9d0ea66c8cff6',
 'three':'0cea60e1f6d944088c185c6987110d91546608d69d50b5fb9d9162c1b59f25aa',
 'four':'fe7a4be831ca3e0c779af504a41c80c185a6d00c073b9a889c56e80d829d03bd',
 'five':'d5f3951eeca209962e39478584081ea311b51048beb4e33412b5cf33efd6a981'}
N,NF,NFgamma,e,pi,z3,z5=s.symbols("N NF NFgamma e pi zeta3 zeta5")
R=s.Rational


def ancillary():
    ref=BASE/'refs'/'amplitude2211.08446'
    if (ref/'anc'/'two_particle_FS.inc').is_file():
        return {k:(ref/'anc'/(k+'_particle_FS.inc')).read_bytes() for k in HASHES}
    ar=Path(str(ref)+'.tar.gz')
    raw=ar.read_bytes() if ar.is_file() else urllib.request.urlopen('https://arxiv.org/src/2211.08446v2',timeout=45).read()
    with tarfile.open(fileobj=io.BytesIO(raw)) as tf:
        return {k:tf.extractfile('anc/'+k+'_particle_FS.inc').read() for k in HASHES}


def imported():
    entries={}
    for k,raw in ancillary().items():
        if hashlib.sha256(raw).hexdigest()!=HASHES[k]:
            raise ValueError(f'Unexpected source content for {k}')
        for name,expr in re.findall(r'id\s*\[(N3LO_\w+)\]\s*=\s*([^;]+);',raw.decode()):
            text=''.join(expr.split()).replace('^','**').replace('[','(').replace(']',')')
            local={'N':N,'NF':NF,'NFgamma':NFgamma,'e':e,'pi':pi,'zeta3':z3,'zeta5':z5}
            if set(re.findall('[A-Za-z]+[0-9]*',text))-set(local):
                raise ValueError('Unexpected identifier')
            entries[name]=s.expand(s.sympify(text,locals=local))
    assert len(entries)==11
    return entries


def expected():
    return (N**2*(R(346201,3456)-R(121,144)*pi**2-R(6761,72)*z3+R(55,3)*z5)
            +R(323,64)+R(143,8)*z3-R(55,2)*z5-R(69,128)/N**2
            +NF*N*(-R(62863,1728)+R(11,36)*pi**2+R(1067,36)*z3-R(10,3)*z5)
            +NF/N*(R(29,64)+5*z5-R(19,4)*z3)
            +NF**2*(R(151,54)-pi**2/36-R(19,9)*z3)
            +NFgamma*(N-4/N)*(R(11,24)-z3))


def main():
    terms=imported()
    total=sum(terms.values())
    assert s.expand(total-expected())==0
    stripped={k:{str(n):str(x.coeff(e,n)) for n in range(-6,1)} for k,x in terms.items()}
    zeros={str(n):str(total.coeff(e,n)) for n in range(-6,0)}
    assert set(zeros.values())=={'0'}
    singlet={k:str(s.cancel(x.coeff(NFgamma)/(N-4/N))) for k,x in terms.items()}
    physical=(N-1/N)*total
    numeric=physical.subs({N:3,NF:5,NFgamma:R(1,11),pi:s.pi,z3:s.zeta(3),z5:s.zeta(5)}).evalf(25)
    output={'source':'arXiv:2211.08446v2 anc/*_particle_FS.inc, eq. (4.1)',
            'sha256':HASHES,'observable':'inclusive R only, not at fixed z',
            'stripped_prefactor':'a^3 (N-1/N)','eps_each':stripped,
            'sum_poles':zeros,'finite_sum':str(total),
            'singlet_per_cut_additionally_stripped_of':'NFgamma * (N-4/N)',
            'singlet_per_cut':singlet,'r3_Nc3_nf5_inc_singlet':str(numeric)}
    (BASE/'results'/'amplitude_inclusive_poles.json').write_text(json.dumps(output,indent=2))
    print('All 11 inclusive cuts exact pole sum',zeros)
    print('Singlet per cut, stripped',singlet)
    print('Inclusive R total compared to (4.1), exact difference 0. Nc3 nf5 r3',numeric)

if __name__=='__main__': main()
