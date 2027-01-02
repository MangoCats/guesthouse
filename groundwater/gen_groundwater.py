"""Ground water simulation: everything, in about two minutes.

python groundwater/gen_groundwater.py             all steps, from the files in cache/ (downloads what is missing)
python groundwater/gen_groundwater.py --refresh   fetch the rain records again first: do this after adding readings in data.py
python groundwater/gen_groundwater.py --report    only the charts and the report
"""
import pathlib
import subprocess
import sys

HERE = pathlib.Path(__file__).resolve().parent


def main(args):
    if '--refresh' in args:
        for p in [*(HERE / 'cache').glob('*.csv.gz'), *(HERE / 'cache').glob('US*.npz')]:
            p.unlink()
    for step in ['report.py'] if '--report' in args else ['wells.py', 'check.py', 'run.py', 'report.py']:
        print('==', step, flush=True)
        subprocess.run([sys.executable, str(HERE / step)], check=True, cwd=HERE)


if __name__ == '__main__':
    main(sys.argv[1:])
