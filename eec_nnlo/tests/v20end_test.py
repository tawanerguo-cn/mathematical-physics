"""Offline regressions for the v20 endpoint and collinear-cut calculations."""
import json
from pathlib import Path
import unittest
import sys
import sympy as s
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import v20end as ep
from v20end_match import e,solve,serialized,pairs
from v20end_check import verify as verify_quadrature,COLORS
from v20end_barnes_check import run as contour
from endpoints import CF,CA,F,_read
from distribution import terms as ff

class TestV20End(unittest.TestCase):
    def test_closure_and_projectors(self):
        stored=json.loads((ROOT/'results/v20end.json').read_text(encoding='utf-8'))
        self.assertEqual(stored,ep.serialize())
        for k in ep.BASIS:
            c=ep.terms(k)
            self.assertEqual(s.expand(ep.action(k,[1,-1])-c['total']/2),0)
            self.assertEqual(c['v0'].free_symbols, {ep.W[k]} if k in ep.W else set())
            if k in ep.W:
                self.assertEqual(c['v0'].coeff(ep.W[k]),-s.Rational(1,48))
                self.assertEqual(ep.from_regular_integral(k,c['mu0']),ep.W[k])
        self.assertEqual(ep.terms('S')['back'],[0]*6)
        self.assertEqual(ep.terms('S')['small'],[0]*3)
        with self.assertRaises(ValueError):ep.terms('S',remainder=0)
        with self.assertRaises(KeyError):ep.terms('NA')
        self.assertEqual(ep.terms('ff'),ep.terms('Fff'))

    def test_scale(self):
        L=s.Symbol('L')
        for norm in (False,True):
            result=ep.terms('Fff',scale_log=L,normalized_total=norm)
            for key,val in ff(L,norm).items():
                self.assertEqual(result[key],val)
        for k in ep.BASIS:
            row=ep.terms(k,scale_log=L,normalized_total=True)
            self.assertEqual(row['total'],0)
            self.assertEqual(s.expand(ep.action(k,[2,3],scale_log=L,normalized_total=True)),0)
        self.assertEqual(ep.plus_moment(2,1,True),s.Rational(7,4))
        self.assertEqual(ep.plus_moment(2,2),s.Rational(1,4))

    def test_matching(self):
        result=solve()
        self.assertEqual(serialized(result),json.loads((ROOT/'results/v20end_match.json').read_text(encoding='utf-8')))
        actual=json.loads((ROOT/'results/v20end_barnes.json').read_text(encoding='utf-8'))
        for n in (2,3):
            t=_read(actual[str(n)]['K'])
            req=result['K'+str(n)+'_total_required'][0].expand().coeff(CF).coeff(F,n-1)
            self.assertEqual(s.expand(t-req-e**(4-n)*t.coeff(e,4-n)),0)
        self.assertEqual(ep.proj(ep.evaluated_remainder(),'Fff'),result['Uff_inferred'][0])
        j3=s.expand(result['J3_known_local'][0]-ep.evaluated_remainder()/3)
        self.assertEqual(ep.proj(j3,'Fff'),_read(actual['Jq3_ff_direct']))
        ps=_read(actual['3']['PS_before_bubble'])
        iso=_read(actual['FFf']['PS_isotropic'])
        delta=s.expand((iso-ps)*_read(actual['FFf']['secondary_longitudinal']))
        self.assertEqual(-delta.coeff(e,1)/24,s.Rational(39,64))
        self.assertTrue(all(delta.coeff(e,k)==0 for k in (-1,0)))
        self.assertEqual(s.expand(_read(actual['FFf']['PS_real'])+_read(actual['FFf']['PS_virtual'])
                                  -_read(actual['FFf']['PS_real_virtual'])),0)
        # Compare the held-out FFf pole after removing the calculated SS virtual.
        self.assertEqual(_read(actual['FFf']['SS_virtual']).coeff(e,-3),-s.Rational(28,15))

    def test_pair(self):
        a=pairs()
        self.assertEqual(s.expand(a['nnlo_pair']-a['two_tree']-a['one_one']),0)
        self.assertEqual(a['nnlo_pair'].coeff(e,-4),6*CF*CA**2)
        self.assertEqual(a['nnlo_pair'].coeff(F,2),0)
        self.assertEqual(a['one_one_CDR_minus_4D'].coeff(e,-3),-CF*CA**2/3)
        # Five separate projections span the five nonzero-color polynomials.
        self.assertEqual(s.Matrix([[v.subs({CF:x,CA:y,F:z}) for v in list(ep.BASIS.values())[:5]]
                                   for x,y,z in COLORS]).rank(),5)
        verify_quadrature()

    def test_barnes(self):
        contour()

if __name__=='__main__':
    unittest.main()
