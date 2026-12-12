"""Re-run the original certifier on archived rational knots, not a regenerated candidate."""
import argparse
import csv
from pathlib import Path
from fractions import Fraction
import numpy as np
import AMO09_continuum_certificate as cert

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--R',type=float,choices=[1.,3.],required=True)
    a=p.parse_args(); R=a.R; folder=Path(__file__).resolve().parent
    filename=folder/f'AMO09_schedule_R{R}_eps0.02.csv'
    with filename.open(newline='') as f: rows=list(csv.DictReader(f))
    ts=[Fraction(int(r['time_numerator']),int(r['time_denominator'])) for r in rows]
    d=[Fraction(int(r['fraction_numerator']),int(r['fraction_denominator'])) for r in rows]
    assert ts==[Fraction(j,2000) for j in range(len(ts))]
    assert d[0]==0 and d[-1]==1 and all(x<=y for x,y in zip(d,d[1:]))
    # The original interval method uses a fixed denominator of 10^12.
    assert all((x*cert.S).denominator==1 for x in d)
    knots=np.asarray([int(x*cert.S) for x in d],dtype=np.int64)
    wait=next(j for j,x in enumerate(knots[1:]) if x>0)
    # Replace candidate generation only; the numerical interval method is unchanged.
    cert.schedule=lambda eps,n=200,R=3.: (knots.copy(),wait)
    result=cert.certify(.02,2048,32,R)
    out=folder/f'recomputed_certificate_R{R}_eps0.02.csv'
    with out.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=result); w.writeheader(); w.writerow(result)
    if not result['certified']:
        raise SystemExit('Certificate failed: inspect recomputed bounds.')
if __name__=='__main__':
    main()
