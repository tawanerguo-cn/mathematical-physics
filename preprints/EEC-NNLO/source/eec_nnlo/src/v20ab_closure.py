"""Assembly formula and numerical targets for the real Mellin series.

The numbers labeled reference are from angular quadrature. They do not
claim to be sums of the real chart expansions. The series is in rrmoment.
"""
from v20ab_hcomplete import read,by,ctx,arb,P,json
def known(z):
    row=by('hcomplete',z)
    tr=by('transfer',z)
    s=by('softall',z)
    c=by('coll',z)
    off=next(r for r in read('v20ab_offset') if float(r['z'])==z)
    delta=arb(off['values'][-1])
    b4=arb(s['laurent'][0])+arb(c['laurent'][0])
    b4+=arb(0,arb(c['tail']).upper())
    w=arb(str(z))
    L=(w/(1-w)).log()
    zeta2=arb.pi()**2/6
    contact=-b4*(arb(3).zeta()+L*zeta2)
    soft_col=arb(tr['soft_col_finite'])
    local=delta+contact+soft_col
    C=row['base']+row['H_sum']+float(local)
    rest=tr['poly_rest']
    poles=[2*rest[2],-rest[1],rest[0]-float(b4*zeta2)]
    reference=row['R_after_transfers']+row['RR_SS']-float(local)
    crosscheck=row['R']+row['RR_SS']-float(local)
    assert abs(reference+C-row['FFf_after_transfers'])<1.e-9
    assert abs(crosscheck+C-row['FFf'])<1.e-9
    return dict(z=z,four_B=b4.str(25),delta_M=delta.str(26),spherical_contact=contact.str(26),
       soft_col=soft_col.str(26),local_sum=local.str(24),v3_base=row['base'],all_H=row['H_sum'],
       known_except_real_series=C,expected_poles_minus3_to_minus1=poles,
       real_series_reference_from_quadrature=reference,real_series_other_quadrature=crosscheck,
       FFf_reassembled=reference+C,FFf_other=crosscheck+C)

def combine(z,coefficients):
    """Use with v20ab_rrmoment.partial_sum. The finite result is approximate
    because the extra inputs currently use truncated H values at nine angles."""
    k=known(float(z))
    return arb(k['known_except_real_series'])+coefficients[0]
if __name__=='__main__':
    with ctx.workdps(65):
        rows=[known(r['z']) for r in read('v20ab_hcomplete')]
        for r in rows:print(r['z'],r['known_except_real_series'],r['real_series_reference_from_quadrature'],r['FFf_reassembled'])
        (P/'v20ab_closure.json').write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n',encoding='utf-8')
