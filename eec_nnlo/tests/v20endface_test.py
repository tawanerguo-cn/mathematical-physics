"""Tests specific to shifted Mellin poles and the new physical cuts."""
import unittest
from pathlib import Path
import json
from mpmath import mp
import numpy as np
import sympy as s
from flint import ctx
from endpoints import _read,CF,F,small
from v20end import BASIS,proj
from v20endface import read,tree_e2,residues,e,known,v0
from v20endface_contact import serialize,table,matching,endpoints,R
from v20endface_gluon import calculate as abelian
from v20endface_nonab import hyper
from v20endface_ss import calculate as ss
from v20endface_ss_check import quadrature,logs

class TestMellinFace(unittest.TestCase):
    def test_physical_pole_identities(self):
        tab=read('results/v20endface.json')['colors']
        for key in BASIS:
            row=tab[key]
            def v(n,k):return _read(row['A'+str(n)][str(k)])
            for j in range(3):
                for k in range(-2,-j+1):
                    lhs=sum(v(n,k)*n**j/s.factorial(j) for n in (1,2,3))
                    rhs=proj(small(3)[j],key) if k==-j else 0
                    self.assertEqual(s.expand(lhs-rhs),0,(key,j,k))
            for k in range(-3,0):
                self.assertEqual(s.expand(_read(row['self'][str(k)])+
                                          sum(v(n,k+1)/n for n in (1,2,3))),0)
            for n in (2,3):
                for k in range(-4,2):
                    self.assertEqual(s.expand(_read(row['A'+str(n)].get(str(k),'0'))
                              -_read(row['A'+str(n)+'_VV'][str(k)])
                              -_read(row['A'+str(n)+'_noVV'][str(k)])),0)

    def test_k2_epsilon2(self):
        A=tree_e2()
        self.assertEqual(s.expand(A[1].coeff(CF).coeff(F)
                     -abelian()['K2g_CF_F_three'].coeff(e,2)),0)
        old=read('results/v20endface_nonab.json')
        k2=read('results/v20k2.json')['g']
        for c in ('Af','AA'):
            for result in old[c]['levels'][-2:]:
                for j,v in enumerate(result['K'],-2):
                    self.assertLess(abs(float(_read(k2[c][str(j)]))-v),5.e-10)

    def test_angular_expansion(self):
        with mp.workdps(55):
            for u in ['1e-5','0.3','1.2','5','200']:
                z=mp.mpf(u)
                func=lambda eps:mp.hyp2f1(-2*eps,-eps,1-eps,-z)
                t=mp.taylor(func,0,3)
                r=np.asarray([.5/(.5+float(z))])
                a,b=hyper(np.asarray([.5]),r,1-r)
                for v,w in zip((a,b),t[2:]):
                    self.assertLess(abs(v[0]-float(w)),1.e-11*(1+abs(float(w))))

    def test_secondary_ss(self):
        fresh=ss()
        data=read('results/v20endface_ss.json')
        for k,v in fresh.items():self.assertEqual(s.expand(v-_read(data[k])),0)
        self.assertEqual(logs(),(-s.Rational(2231,14400),s.Rational(49,480)))
        with ctx.workdps(92):numeric=quadrature(30)
        for i,row in enumerate(numeric):
            for j,val in enumerate(row):
                self.assertLess(abs(val-float(fresh['finite'+str(i)].coeff(e,j))),5.e-10)

    def test_contact_with_two_input_conventions(self):
        self.assertEqual(serialize()['colors'],table())
        X=s.Symbol('X')
        for key in BASIS:
            res=residues(key)
            v=matching(key)
            self.assertEqual(s.expand(v0(key,res[2][1],res[3][1])-v['V0']),0)
            self.assertEqual(s.expand(endpoints(key)['v0']-v['V0']),0)
            if key in R:
                exact=_read(table()[key]['K3_e1_evaluated'])
                m=matching(key,full_cut=X)
                self.assertEqual(m,matching(key,remainder=X-exact))
                self.assertEqual(s.expand(m['V0']+X/48-_read(table()[key]['V0_before_X'])),0)
                self.assertEqual(s.expand(m['J3q']+X/3-_read(table()[key]['J3q_before_X'])),0)
                self.assertEqual(m['K3_three_four_e1'],X)
                self.assertEqual(v['W'].diff(R[key]),1)
            else:
                self.assertFalse(v['V0'].free_symbols)
                with self.assertRaises(ValueError):matching(key,full_cut=0)
        with self.assertRaises(ValueError):matching('FFF',remainder=1,full_cut=1)

if __name__=='__main__':unittest.main()
