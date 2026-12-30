"""Exercise the actual V2 signals.py CLI with ideal synthetic traces only.
Usage: python test_band.py path/to/signals.py (requires NumPy and SciPy).
"""
from pathlib import Path
import math,subprocess,sys,tempfile,csv
script=Path(sys.argv[1]).resolve(strict=True)
with Path(__file__).with_name('scenarios.csv').open() as f:
    z=next(r for r in csv.DictReader(f) if r['Ur']=='11' and r['St']=='0.2' and r['steps']=='120')
f0=float(z['f_fixed_linear_Hz'])
f1=float(z['f_body_Hz'])
with tempfile.TemporaryDirectory() as td:
    a=Path(td)/'fixed.csv'
    b=Path(td)/'free.csv'
    with a.open('w',newline='') as A,b.open('w',newline='') as B:
        p=csv.writer(A);q=csv.writer(B)
        p.writerow(['t_s','wake']); q.writerow(['t_s','wake','y_mm'])
        for i in range(6000):
            t=i/60
            p.writerow([t,math.cos(2*math.pi*f0*t)])
            q.writerow([t,math.cos(2*math.pi*f1*t+.5),.85*math.cos(2*math.pi*f1*t)])
    for opts in [[],['--band','0.35','2.0']]:
        res=subprocess.run([sys.executable,'-B',str(script),str(a),str(b),'--u-delta','.02135']+opts,
                           capture_output=True,text=True,cwd=td)
        print(opts or 'default',res.returncode,(res.stdout or res.stderr.splitlines()[-1]).strip())
        if opts:
            assert res.returncode==0 and 'shift_candidate' in res.stdout
        else:
            assert res.returncode!=0 and 'peak at band edge' in res.stderr
