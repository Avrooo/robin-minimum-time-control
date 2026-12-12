"""Check file integrity and archived scalar results; not an independent PDE proof."""
import csv
from fractions import Fraction
import hashlib
from pathlib import Path
from mpmath import mp

ROOT=Path(__file__).resolve().parent
mp.dps=60

def load(name):
    with (ROOT/'results'/name).open(newline='') as f: return list(csv.DictReader(f))

def main():
    for line in (ROOT/'SHA256SUMS').read_text().splitlines():
        digest, rel=line.split('  ',1)
        assert hashlib.sha256((ROOT/rel).read_bytes()).hexdigest()==digest, rel
    grid=load('AMO07_grid_results.csv'); sqp=load('AMO07_sqp_results.csv'); margin=load('AMO08_margin_results.csv')
    assert len(grid)==24 and len(sqp)==18 and len(margin)==12
    assert all(r['success']=='True' for r in sqp)
    assert max(float(r['max_path_diff']) for r in sqp)<1e-10
    assert sum(float(r['min_q_active'])>0 for r in margin)==11
    b1=17/(9*(mp.pi/2)**2); b2=mp.mpf('0.5')
    for R in (1.,3.):
        r=load(f'AMO09_certificate_R{R}_eps0.02.csv')[0]
        rows=load(f'AMO09_schedule_R{R}_eps0.02.csv')
        ts=[Fraction(int(x['time_numerator']),int(x['time_denominator'])) for x in rows]
        ds=[Fraction(int(x['fraction_numerator']),int(x['fraction_denominator'])) for x in rows]
        assert ts==[Fraction(j,2000) for j in range(len(ts))]
        assert ds[0]==0 and ds[-1]==1 and all(a<=b for a,b in zip(ds,ds[1:]))
        slope=max((b-a)/(t-s) for a,b,s,t in zip(ds,ds[1:],ts,ts[1:]))
        rate=(b1-b2)*slope.numerator/slope.denominator
        assert rate<=R and rate<=mp.mpf(r['max_rate'])+mp.mpf('1e-14')
        assert abs(mp.mpf(r['T'])-mp.mpf(ts[-1].numerator)/ts[-1].denominator)<mp.mpf('1e-14')
        Eu=mp.mpf(r['flux_residual_u'])/b2
        Ep=(mp.mpf(r['flux_residual_p'])+mp.mpf(r['max_rate'])*mp.mpf(r['error_u']))/b2
        assert Eu<=mp.mpf(r['error_u'])+mp.mpf('1e-14')
        assert Ep<=mp.mpf(r['error_p'])+mp.mpf('1e-14')
        positive=mp.mpf(r['min_approx_p'])-mp.mpf(r['error_p'])
        assert positive>0 and abs(positive-mp.mpf(r['certified_lower_p']))<mp.mpf('1e-14')
        assert r['certified']=='True'
        print(f'R={R:g}: exact knots valid, rate={mp.nstr(rate,16)}, archived scalar margin={mp.nstr(positive,12)}')
    mu=mp.pi/2
    hold=lambda t: (2*mp.exp(-mu**2*t)-mp.exp(-9*mu**2*t)/9)/mu**2-b2
    assert hold(mp.mpf('0.195328'))>0 and hold(mp.mpf('0.195330'))<0
    print('R=1 gap relative to rate lower bound (%):',mp.nstr((mp.mpf('.2675')/(b1-b2)-1)*100,12))
    print('PASS: file hashes, row counts, rational schedules, scalar certificate arithmetic. PDE enclosure itself not independently verified by this check.')
if __name__=='__main__':main()
