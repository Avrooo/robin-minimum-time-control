"""Run original V2 scripts in an isolated output directory."""
import argparse
import datetime
import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('task', choices=['smoke','greedy','margin','certificate','figures','all'])
    p.add_argument('--rate', choices=['1','3','both'], default='both')
    p.add_argument('--output', type=Path, help='New output directory (must not already exist)')
    args = p.parse_args()
    dest = (args.output or ROOT/'runs'/f'{args.task}-{datetime.datetime.now().strftime("%Y%m%d-%H%M%S-%f")}').resolve()
    dest.mkdir(parents=True, exist_ok=False)
    work = dest/'work'; work.mkdir()
    for path in (ROOT/'code').glob('*.py'):
        shutil.copy2(path, work/path.name)
    for path in (ROOT/'results').glob('*.csv'):
        shutil.copy2(path, work/path.name)
    env = os.environ.copy()
    env.update(OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MPLBACKEND='Agg')
    def run(*argv):
        print('Running:', *argv, flush=True)
        subprocess.run([sys.executable,*argv],cwd=work,env=env,check=True)
    if args.task=='smoke':
        run('-c', 'from AMO07_discrete_global import enumerate_small; a,b,c=enumerate_small(); assert (a,b)==(210,84); print(a,b,c)')
    if args.task in ('greedy','all'):
        run('AMO07_discrete_global.py')
    if args.task in ('margin','all'):
        run('AMO08_margin_test.py')
    if args.task in ('certificate','all'):
        for rate in (['1','3'] if args.rate=='both' else [args.rate]):
            run('verify_exact_schedule.py','--R',rate)
    if args.task in ('figures','all'):
        run('generate_figures.py')
    print(f'Outputs: {dest}')
if __name__=='__main__':
    main()
