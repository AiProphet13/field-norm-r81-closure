"""run_folders.py EXE FGDIR OUTDIR WORKERS KIND [ARGS...]
Runs EXE once in every orbit folder FGDIR/oN (cwd = the folder), at most WORKERS at a time. Pure computation.
KIND=face : stdout+stderr -> FGDIR/oN/face.log      (the face stage; OUTDIR unused)
KIND=lift : stdout -> OUTDIR/oN.stdout.txt, stderr -> OUTDIR/oN.stderr.txt   (lift81q2 with ARGS)
Prints 'oN rc seconds' per folder; exit code 0 only if every rc is 0. A folder whose program fails (assert, crash) is NO CLAIM:
the consumers (assemble.py, the lift parser) fail loudly on a missing verdict line."""
import os, sys, subprocess, time, concurrent.futures
from pathlib import Path

# absolute paths BEFORE any child is started with another cwd
exe, fg, outdir = os.path.abspath(sys.argv[1]), Path(os.path.abspath(sys.argv[2])), Path(os.path.abspath(sys.argv[3]))
workers, kind = int(sys.argv[4]), sys.argv[5]
extra = sys.argv[6:]
folders = sorted((p for p in fg.glob('o*') if p.is_dir()), key=lambda p: int(p.name[1:]))
outdir.mkdir(parents=True, exist_ok=True)


def run(f):
    t = time.time()
    if kind == 'face':
        with open(f / 'face.log', 'wb') as o:
            r = subprocess.run([exe] + extra, cwd=f, stdout=o, stderr=subprocess.STDOUT)
    else:
        with open(outdir / (f.name + '.stdout.txt'), 'wb') as o, open(outdir / (f.name + '.stderr.txt'), 'wb') as e:
            r = subprocess.run([exe] + extra, cwd=f, stdout=o, stderr=e)
    return f.name, r.returncode, round(time.time() - t, 2)


bad = 0
t0 = time.time()
with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
    for name, rc, sec in pool.map(run, folders):
        if rc != 0: bad += 1
        print(name, rc, sec, flush=True)
print('DONE folders=%d failed=%d wall=%.1f' % (len(folders), bad, time.time() - t0))
sys.exit(1 if bad else 0)
