#!/usr/bin/env python
"""replay_all.py OUTDIR [--stages 0,1,2,3,4,5,6] [--runner CAPRUN.PY] [--stored PROJECT_DIR] [--workers 2] [--ctl-n 64]

Clean-room replay of the q2 closure of the norm problem N(X)=X^40 on F81 (lab).  Needs Python 3.12 + numpy + g++ (MSYS2 / MinGW, static).
Everything is recomputed from the raw inputs in replay/inputs (truth table + banks of model_input.json) and the sources in replay/src;
nothing is read from any worker folder.  Writes only under OUTDIR (use a new, empty folder).  --stored points at the original project
folder and is used ONLY to compare results (read only); without it every comparison is NOT_CHECKED.

Stages  0 verify sha256 + stage scripts + build 6 C++ programs
        1 tightness: 89 targets (72 bank x slice + 17 controls), tight_a (3 runs) + tight_b (independent, 2 runs) -> tight_slices.json
        2 independent pipeline: prep -> cls -> faceprep -> face -> assemble => variants.csv
        3 lift81q2 on every real orbit folder => lift81_all.csv (real rows)
        4 dependent-branch check: dep_audit.py, finalize.py, check_truth.py, dep_slices.py, dep_cover.py
        5 final ledger: step12.py, build_ledger.py, audit_ledger.py --selftest
        6 planted controls: run_controls.py (default seed 1000), the 64 indep controls (prepctl seed 20261222) through cls/face/lift81q2,
          lift81_all.csv with ctl rows, step3_controls.py
Heavy commands go through the capped runner when --runner is given (caprun.py CWD MEM_GIB TIME_S LABEL OUTDIR -- CMD...), else plain subprocess.
"""
import sys, os, json, csv, hashlib, shutil, subprocess, time, re, concurrent.futures
from pathlib import Path
from collections import Counter, defaultdict

# =====================================================================================================================
# CONFIG : the only block with paths / tool names.
# =====================================================================================================================
HERE = Path(__file__).resolve().parent
CONFIG = dict(
    INPUTS=HERE / 'inputs', SRC=HERE / 'src', SCRIPTS=HERE / 'scripts', RUN_FOLDERS=HERE / 'run_folders.py', MANIFEST=HERE / 'MANIFEST.sha256',
    PY=sys.executable, GXX='g++', GXX_FLAGS=['-O2', '-std=c++17', '-static', '-include', 'cassert'],
    WORKERS=2, RUNNER=None, MEM_GIB=6, TIME_S=1800, STORED=None,
    CTL_N=64, CTL_SEED=20261222,          # prepctl.py arguments that made the stored 64 controls (found by prefix match of ctl_meta.json)
    CTRL_ARGS=['4', '1000', '4'],          # run_controls.py PER_VARIANT SEED0 NMUT (the stored invocation)
)
# Literal path strings inside the ORIGINAL scripts; replay_all.py replaces them in the STAGED copies only (originals stay byte for byte).
ORIG_SCRATCH = 'C:/LAB/SCRATCH'
ORIG_PROJ = 'C:/LAB/CLOSURE'
# stored results (relative to --stored) used for comparison only
STORED_FILES = dict(
    targets='work/tight/targets.txt', tight='shared/tight_slices.json', cls='work/indep/evidence/cls_out_real.txt',
    variants='work/indep/out/variants.csv', cases='shared/indep_cases.json', lift='work/run81/lift81_all.csv', lift_recs='work/run81/lift81_records.csv',
    ctl_tv='work/run81/ctl_truth_variants.csv', ctl_meta='work/indep/evidence/ctl_meta.json', ctl_cls='work/indep/evidence/cls_out_ctl.txt',
    dep_raw='work/depaudit/dep_audit_raw.json', depaudit='shared/depaudit.json', dep_slices='work/arch/dep_slices_result.json',
    dep_cover='work/arch/dep_cover_result.json', ledger='shared/final_ledger.json', audit='work/ledger/out/audit_report.json',
    teeth='work/ledger/out/teeth_results.json', step12='work/ledger/out/step12_report.json', branches='work/ledger/out/branches.json',
    step3='work/ledger/out/step3_controls.json', recmap='work/ledger/out/record_map.csv', ctrl_stdout='ctrl_full.stdout.txt')
# =====================================================================================================================

W = None          # OUTDIR (set in main)
RES = []          # (stage, check, status, detail)
TIMES = {}


def log(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    with open(W / 'replay.log', 'a', encoding='utf8') as f: f.write(time.strftime('%F %T ') + s + '\n')


def rec(stage, check, status, detail=''):
    RES.append((stage, check, status, str(detail)))
    log('[%s] %s: %s %s' % (stage, check, status, detail))


def sha256(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def P(x): return str(x).replace('\\', '/')
def jload(p): return json.loads(Path(p).read_text(encoding='utf8'))
def stored(key):
    s = CONFIG['STORED']
    if s is None: return None
    p = Path(s) / STORED_FILES[key]
    return p if p.exists() else None


def run(cmd, cwd, label, outdir, mem=None, secs=None):
    """Run one command (heavy ones through the capped runner). stdout/stderr -> outdir/label.stdout.txt / .stderr.txt. Returns dict."""
    outdir = Path(outdir); outdir.mkdir(parents=True, exist_ok=True)
    mem = mem or CONFIG['MEM_GIB']; secs = secs or CONFIG['TIME_S']
    t = time.time()
    if CONFIG['RUNNER']:
        r = subprocess.run([CONFIG['PY'], '-B', '-X', 'utf8', CONFIG['RUNNER'], P(cwd), str(mem), str(secs), label, P(outdir), '--'] + [P(c) for c in cmd],
                           capture_output=True, text=True, encoding='utf8', errors='replace')
        try: js = json.loads(r.stdout.split('\n')[0])
        except Exception: js = dict(rc=-999, wall_s=round(time.time() - t, 1), peak_gib=None, timed_out=None)
        out = dict(rc=js.get('rc'), wall=js.get('wall_s'), peak=js.get('peak_gib'), timed_out=js.get('timed_out'))
    else:
        with open(outdir / (label + '.stdout.txt'), 'wb') as o, open(outdir / (label + '.stderr.txt'), 'wb') as e:
            r = subprocess.run([str(c) for c in cmd], cwd=str(cwd), stdout=o, stderr=e)
        out = dict(rc=r.returncode, wall=round(time.time() - t, 1), peak=None, timed_out=False)
    out['stdout'] = outdir / (label + '.stdout.txt')
    log('RUN %s rc=%s wall=%ss peak=%s :: %s' % (label, out['rc'], out['wall'], out['peak'], ' '.join(P(c) for c in cmd)[:200]))
    return out


def py(script, args, label, cwd=None, outdir=None):
    return run([CONFIG['PY'], '-I', '-B', '-X', 'utf8', script] + list(args), cwd or Path(script).parent, label, outdir or (W / 'logs'))


def need_ok(r, what):
    if r['rc'] != 0:
        rec(what, 'run', 'DIFF', 'rc=%s (NO CLAIM from this run)' % r['rc'])
        raise SystemExit('stage failed: ' + what)


def timed(name):
    def deco(fn):
        def inner(*a, **k):
            t = time.time()
            try: return fn(*a, **k)
            finally:
                TIMES[name] = round(time.time() - t, 1); log('STAGE %s wall %.1f s' % (name, TIMES[name]))
        return inner
    return deco


def jobs(fns, workers):
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        return list(pool.map(lambda f: f(), fns))


def stage_script(rel):
    """copy scripts/<d>/<f> to OUT/proj/work/<d>/<f> with the path constants replaced."""
    src = CONFIG['SCRIPTS'] / rel
    dst = W / 'proj' / 'work' / rel
    dst.parent.mkdir(parents=True, exist_ok=True)
    t = src.read_text(encoding='utf8')
    for a, b in ((ORIG_SCRATCH + '/q2paste/q3_work/model_input.json', P(W / 'inputs' / 'model_input.json')),
                 (ORIG_SCRATCH + '/q2paste/q3_work', P(W / 'inputs')),
                 (ORIG_SCRATCH + '/q2build2/ledger', P(W / 'scr' / 'ledger')),
                 (ORIG_SCRATCH + '/q2build/indep', P(W / 'scr' / 'indep')),
                 (ORIG_PROJ, P(W / 'proj'))):
        t = t.replace(a, b)
    left = [l for l in t.split('\n') if ('C:/LAB' in l and P(W) not in l)]
    dst.write_text(t, encoding='utf8', newline='\n')
    return left


def cmp_json(a, b): return json.dumps(a, sort_keys=True) == json.dumps(b, sort_keys=True)


def diff_keys(a, b):
    if isinstance(a, dict) and isinstance(b, dict):
        return sorted(k for k in set(a) | set(b) if not (k in a and k in b and cmp_json(a[k], b[k])))
    return ['<top level>']


# ------------------------------------------------------------------ stage 0
@timed('0 setup+build')
def stage0():
    bad = 0
    for l in CONFIG['MANIFEST'].read_text().split('\n'):
        if not l.strip(): continue
        h, p = l.split('  ', 1)
        f = HERE / p
        if p in ('replay_all.py', 'run_folders.py'): continue   # the driver itself may be edited; listed for the record
        if not f.exists() or sha256(f) != h: bad += 1; log('MANIFEST MISMATCH', p)
    rec('0', 'sha256 of inputs/src/scripts vs MANIFEST', 'PASS' if bad == 0 else 'DIFF', 'mismatches=%d' % bad)
    (W / 'inputs').mkdir(parents=True, exist_ok=True)
    for f in CONFIG['INPUTS'].iterdir(): shutil.copyfile(f, W / 'inputs' / f.name)
    mi = jload(W / 'inputs' / 'model_input.json')
    q4 = [int(x) for x in (W / 'inputs' / '_q4_input.txt').read_text().split('\n')[0].split()]
    rec('0', 'truth table: model_input.json truth == first line of _q4_input.txt (81 values)', 'PASS' if q4 == mi['truth'] and len(q4) == 81 else 'DIFF', 'banks q2=%d' % sum(1 for b in mi['banks'] if b['q'] == 2))
    left_all = []
    for d in sorted(p.name for p in CONFIG['SCRIPTS'].iterdir() if p.is_dir()):
        for f in sorted((CONFIG['SCRIPTS'] / d).glob('*.py')): left_all += stage_script(d + '/' + f.name)
    rec('0', 'staged scripts have no remaining absolute original path', 'PASS' if not left_all else 'NOTE', '%d lines (docstrings/comments) e.g. %s' % (len(left_all), left_all[:1]))
    (W / 'bin').mkdir(exist_ok=True)
    names = ['tight_a', 'tight_b', 'cls', 'q2_reuse_face', 'lift81q2', 'q3_terminal_binary']

    def build(n):
        r = run([CONFIG['GXX']] + CONFIG['GXX_FLAGS'] + ['-o', W / 'bin' / (n + '.exe'), CONFIG['SRC'] / (n + '.cpp')], W, 'build_' + n, W / 'logs')
        return n, r['rc']
    out = jobs([lambda n=n: build(n) for n in names], CONFIG['WORKERS'])
    rec('0', 'g++ -O2 -std=c++17 -static -include cassert (6 programs)', 'PASS' if all(rc == 0 for _, rc in out) else 'DIFF', dict(out))
    for sub in ('shared', 'logs'): (W / 'proj' / sub).mkdir(parents=True, exist_ok=True)
    (W / 'results').mkdir(exist_ok=True)


# ------------------------------------------------------------------ stage 1
@timed('1 tightness')
def stage1():
    T = W / 'proj' / 'work' / 'tight'
    need_ok(py(T / 'gen_targets.py', [T / 'targets.txt'], 'gen_targets', T), '1 gen_targets')
    tg = (T / 'targets.txt').read_text().split('\n')
    s = stored('targets')
    rec('1', 'targets.txt (89 lines: 72 bank x slice + 17 controls) byte-equal to stored', 'NOT_CHECKED' if s is None else ('PASS' if (T / 'targets.txt').read_bytes() == s.read_bytes() else 'DIFF'), 'lines=%d' % len([x for x in tg if x]))
    R = T / 'results'
    A, B = W / 'bin' / 'tight_a.exe', W / 'bin' / 'tight_b.exe'

    def ja(label, lo, hi): return lambda: run([A, 'targets.txt', str(lo), str(hi)], T, label, R)
    def jb(label, lo, hi): return lambda: run([B, 'targets.txt'] + [str(i) for i in range(lo, hi)], T, label, R)
    out = jobs([jb('b1', 0, 45), jb('b2', 45, 89), ja('a_lo', 0, 45), ja('a_hi', 45, 72), ja('a_ctrl', 72, 89)], CONFIG['WORKERS'])
    rec('1', 'tight_a x3 + tight_b x2 return codes', 'PASS' if all(o['rc'] == 0 for o in out) else 'DIFF', [(o['rc'], o['wall']) for o in out])
    (R / 'b_all.txt').write_text((R / 'b1.stdout.txt').read_text() + (R / 'b2.stdout.txt').read_text(), newline='\n')
    need_ok(py(T / 'make_json.py', [R, R / 'b_all.txt', W / 'proj' / 'shared' / 'tight_slices.json'], 'make_json', T), '1 make_json')
    mine = jload(W / 'proj' / 'shared' / 'tight_slices.json')
    rec('1', 'tight_b agrees with tight_a on all cells (cross_check_B "verified")', 'PASS' if mine['verified'] and len(mine['cross_check_B']) == 89 else 'DIFF', 'verified=%s n_B=%d' % (mine['verified'], len(mine['cross_check_B'])))
    rec('1', 'total_tight = 68 of 72, every bank has >=2 tight slices', 'PASS' if mine['total_tight'] == 68 and mine['every_bank_has_two_tight'] else 'DIFF', 'total_tight=%s' % mine['total_tight'])
    s = stored('tight')
    if s is None: rec('1', 'tight_slices.json vs stored', 'NOT_CHECKED'); return
    old = jload(s)
    keys = ['cost5_table_A', 'banks', 'controls_A', 'total_tight', 'every_bank_has_two_tight', 'node_counts_A', 'slice_convention']
    dk = [k for k in keys if not cmp_json(mine.get(k), old.get(k))]
    rec('1', 'tight_slices.json: cost5 table (72 cells), per-bank tight slices, 17 controls == stored', 'PASS' if not dk else 'DIFF', 'differing keys=%s' % dk)
    sub = all(k in mine['cross_check_B'] and mine['cross_check_B'][k] == v for k, v in old['cross_check_B'].items())
    rec('1', 'tight_b results of the stored 12 targets reproduced (mine has all 89)', 'PASS' if sub else 'DIFF')


# ------------------------------------------------------------------ pipeline helper (real and ctl share it)
def cls_stage(D, tag):
    """cls.exe on D/cls_in.txt in two halves (two processes); writes D/cls_out.txt and D/ids/oN.ids"""
    (D / 'ids').mkdir(exist_ok=True)
    L = (D / 'cls_in.txt').read_text().split('\n')
    K = int(L[0]); body = [l for l in L[1:] if l.strip()]
    assert len(body) == K
    h = (K + 1) // 2
    for i, part in enumerate((body[:h], body[h:])):
        (D / ('cls_in.%d' % i)).write_text('%d\n' % len(part) + '\n'.join(part) + '\n', newline='\n')
    out = jobs([lambda i=i: run([W / 'bin' / 'cls.exe', D / ('cls_in.%d' % i), D / 'ids'], D, 'cls_%s_%d' % (tag, i), D / 'logs') for i in (0, 1)], CONFIG['WORKERS'])
    for o in out: need_ok(o, '2 cls ' + tag)
    txt = ''.join((D / 'logs' / ('cls_%s_%d.stdout.txt' % (tag, i))).read_text() for i in (0, 1))
    (D / 'cls_out.txt').write_text(txt, newline='\n')
    n = len([l for l in txt.split('\n') if l.strip()])
    assert n == K, (n, K)
    return Counter(re.search(r'class=(\d)', l).group(1) for l in txt.split('\n') if l.strip())


def face_stage(D, tag):
    need_ok(py(W / 'proj' / 'work' / 'indep' / 'faceprep.py', [D], 'faceprep_' + tag, D, D / 'logs'), '2 faceprep ' + tag)
    need_ok(run([CONFIG['PY'], '-B', '-X', 'utf8', CONFIG['RUN_FOLDERS'], W / 'bin' / 'q2_reuse_face.exe', D / 'fg', D / 'logs', str(CONFIG['WORKERS']), 'face'],
                D, 'face_' + tag, D / 'logs'), '2 face ' + tag)


# ------------------------------------------------------------------ stage 2
@timed('2 independent pipeline')
def stage2():
    I = W / 'proj' / 'work' / 'indep'; D = W / 'scr' / 'indep' / 'real'; D.mkdir(parents=True, exist_ok=True)
    need_ok(py(I / 'prep.py', [D, 'all'], 'prep_real', D, D / 'logs'), '2 prep')
    c = cls_stage(D, 'real')
    rec('2', 'cls: 536 orbits, class 3 = 76, class 4 = 460', 'PASS' if (c['3'], c['4'], sum(c.values())) == (76, 460, 536) else 'DIFF', dict(c))
    s = stored('cls')
    if s: rec('2', 'cls_out.txt == stored cls_out_real.txt', 'PASS' if (D / 'cls_out.txt').read_text().split() == s.read_text().split() else 'DIFF')
    face_stage(D, 'real')
    (W / 'proj' / 'work' / 'indep' / 'out').mkdir(exist_ok=True)
    need_ok(py(I / 'assemble.py', [D, I / 'out'], 'assemble', I, D / 'logs'), '2 assemble')
    rows = list(csv.DictReader(open(I / 'out' / 'variants.csv', newline='')))
    cnt = Counter(r['status'] for r in rows)
    rec('2', 'variants.csv rows 7776; EXCL_H36 4812 / H36_HIT 1896 / NONTIGHT 1068', 'PASS' if (len(rows), cnt['EXCL_H36'], cnt['H36_HIT'], cnt['NONTIGHT']) == (7776, 4812, 1896, 1068) and sum(cnt.values()) == 7776 else 'DIFF', dict(cnt))
    h = hashlib.sha256('\n'.join('%s %s' % (r['rec'], r['status']) for r in sorted(rows, key=lambda r: int(r['rec']))).encode()).hexdigest()
    (W / 'results' / 'variants_rec_status.sha256').write_text(h + '\n')
    s = stored('variants')
    if s is None: rec('2', 'variants.csv vs stored', 'NOT_CHECKED', 'hash(sorted rec,status)=' + h[:16]); return
    old = list(csv.DictReader(open(s, newline='')))
    ho = hashlib.sha256('\n'.join('%s %s' % (r['rec'], r['status']) for r in sorted(old, key=lambda r: int(r['rec']))).encode()).hexdigest()
    rec('2', 'hash of the sorted (rec,status) list == stored', 'PASS' if h == ho else 'DIFF', h[:16] + ' vs ' + ho[:16])
    rec('2', 'variants.csv whole file byte-equal to stored', 'PASS' if (I / 'out' / 'variants.csv').read_bytes() == s.read_bytes() else 'DIFF', 'sha %s vs %s' % (sha256(I / 'out' / 'variants.csv')[:12], sha256(s)[:12]))
    sc = stored('cases')
    if sc:
        a, b = jload(W / 'proj' / 'shared' / 'indep_cases.json'), jload(sc)
        rec('2', 'indep_cases.json: counts + all 288x8 case verdicts == stored', 'PASS' if cmp_json(a['counts'], b['counts']) and cmp_json(a['cases'], b['cases']) else 'DIFF', a['counts'])


# ------------------------------------------------------------------ stage 3 (and the ctl part of stage 6)
def parse_lift(setname, D, outd):
    """same columns as the stored lift81_all.csv: set,orbit,rec,name,status36,vi,status81,sec. Returns rows, problems, recinfo"""
    rows = []; problems = []; info = {}
    for fd in sorted((D / 'fg').glob('o*'), key=lambda p: int(p.name[1:])):
        o = fd.name
        gl = (fd / 'q3_pilot_group.txt').read_text().split('\n'); n = int(gl[0]); names = [l.split()[0] for l in gl[1:1 + n]]
        f = outd / (o + '.stdout.txt'); txt = f.read_text(errors='replace') if f.exists() else ''
        if 'SUMMARY81' not in txt: problems.append((setname, o, 'no SUMMARY81'))
        case = {}; var = defaultdict(dict); verd = {}
        for l in txt.split('\n'):
            p = l.split()
            if not p: continue
            if p[0] == 'CASE81':
                kv = dict(x.split('=') for x in p[2:] if '=' in x); case[p[1]] = (int(kv['surv36']), float(kv['sec36']))
            elif p[0] == 'VAR81':
                kv = dict(x.split('=') for x in p[2:] if '=' in x and not x.startswith('=>'))
                var[p[1]][int(kv['c1']) + 3 * int(kv['c2'])] = (p[-1], float(kv['sec']))
            elif p[0] == 'VERDICT81':
                kv = dict(x.split('=') for x in p[3:] if '=' in x)
                verd[p[1]] = (p[2], int(kv['hits']), float(kv['total_sec']), int(kv.get('variants_run', -1)))
        for nm in names:
            rn = int(nm[1:]); c = case.get(nm)
            complete = c is not None and nm in verd and len(var[nm]) == 9 and verd[nm][3] == 9
            if not complete: problems.append((setname, o, nm, 'incomplete (NO CLAIM)'))
            st36 = 'NO_CLAIM' if c is None else ('EXCLUDED_36' if c[0] == 0 else 'H36_HIT')
            for vi in range(9):
                s81, sec = var[nm].get(vi, ('NO_CLAIM', 0.0))
                if not complete: s81 = 'NO_CLAIM'
                rows.append((setname, o, rn, nm, st36, vi, s81, sec))
            info[rn] = dict(orbit=o, st36=st36, surv36=None if c is None else c[0], sec36=None if c is None else c[1], total=verd.get(nm, (None, None, None))[2], verdict=verd.get(nm, (None,))[0])
    return rows, problems, info


def write_lift(path, rows):
    with open(path, 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['set', 'orbit', 'rec', 'name', 'status36', 'vi', 'status81', 'sec'])
        for r in rows: w.writerow(r)


def lift_stage(setname, D):
    outd = W / 'scr' / 'run81' / 'out' / setname
    need_ok(run([CONFIG['PY'], '-B', '-X', 'utf8', CONFIG['RUN_FOLDERS'], W / 'bin' / 'lift81q2.exe', D / 'fg', outd, str(CONFIG['WORKERS']), 'lift'],
                D, 'lift_' + setname, D / 'logs'), '3 lift81q2 ' + setname)
    return parse_lift(setname, D, outd)


@timed('3 lift81q2 real')
def stage3():
    D = W / 'scr' / 'indep' / 'real'
    rows, problems, info = lift_stage('real', D)
    (W / 'proj' / 'work' / 'run81').mkdir(parents=True, exist_ok=True)
    write_lift(W / 'proj' / 'work' / 'run81' / 'lift81_all.csv', rows)
    c36 = Counter(d['st36'] for d in info.values()); c81 = Counter(r[6] for r in rows)
    ok = (len(info), c36['H36_HIT'], c36['EXCLUDED_36'], len(rows), c81['EXCLUDED_81'], c81['HIT_81'], len(problems)) == (6708, 1896, 4812, 60372, 17064, 0, 0)
    rec('3', 'lift81q2: 6,708 records (4,812 dead at H36 + 1,896 H36_HIT), 1,896 x 9 = 17,064 EXCLUDED_81, 0 HIT_81, 0 NO_CLAIM', 'PASS' if ok else 'DIFF', 'recs=%d %s rows=%d %s problems=%d' % (len(info), dict(c36), len(rows), dict(c81), len(problems)))
    s = stored('lift')
    if s is None: rec('3', 'lift81_all.csv real rows vs stored', 'NOT_CHECKED'); return
    old = sorted((r['orbit'], int(r['rec']), r['name'], r['status36'], int(r['vi']), r['status81']) for r in csv.DictReader(open(s, newline='')) if r['set'] == 'real')
    mine = sorted((r[1], r[2], r[3], r[4], r[5], r[6]) for r in rows)
    rec('3', 'lift81_all.csv real rows (all columns but seconds, sorted) == stored', 'PASS' if old == mine else 'DIFF', 'n=%d vs %d' % (len(mine), len(old)))
    # every H36_HIT record of variants.csv is a lift record that reached 81 (crosscheck with stage 2)
    vr = {int(r['rec']): r['status'] for r in csv.DictReader(open(W / 'proj' / 'work' / 'indep' / 'out' / 'variants.csv', newline=''))}
    mism = [rn for rn, d in info.items() if not ((vr[rn] == 'EXCL_H36' and d['st36'] == 'EXCLUDED_36') or (vr[rn] == 'H36_HIT' and d['st36'] == 'H36_HIT'))]
    rec('3', 'stage-2 status of every lift record == lift81q2 own H36 pass (EXCL_H36 dies, H36_HIT reaches 81)', 'PASS' if not mism else 'DIFF', 'mismatches=%d' % len(mism))
    ten = ['q2-0-10|102211', 'q2-0-10|102222', 'q2-0-30|010111', 'q2-0-30|010122', 'q2-0-30|102211', 'q2-0-30|102222', 'q2-0-30|112011', 'q2-0-30|112022', 'q2-0-30|122111', 'q2-0-30|122122']
    (W / 'results' / 'ten_branches.txt').write_text('\n'.join(ten) + '\n')


# ------------------------------------------------------------------ stage 4
@timed('4 dependent branches')
def stage4():
    DA = W / 'proj' / 'work' / 'depaudit'; AR = W / 'proj' / 'work' / 'arch'
    need_ok(py(DA / 'dep_audit.py', [W / 'results' / 'dep_audit_raw.json', W / 'results' / 'dep_targets.txt'], 'dep_audit', DA), '4 dep_audit')
    need_ok(py(DA / 'check_truth.py', [], 'check_truth', DA), '4 check_truth')
    ct = ' / '.join((W / 'logs' / 'check_truth.stdout.txt').read_text().strip().split('\n'))
    rec('4', 'check_truth.py: truth[] == x^40 in F3[t]/(t^4+t-1), 0 mismatches of 81', 'PASS' if 'mismatches 0 of 81' in ct else 'DIFF', ct[:120])
    tg = (W / 'results' / 'dep_targets.txt').read_text().split('\n')[:72]; mt = (W / 'proj' / 'work' / 'tight' / 'targets.txt').read_text().split('\n')[:72]
    rec('4', 'dep_audit own 72 targets == tight targets.txt rows 1-72', 'PASS' if tg == mt else 'DIFF')
    s = stored('dep_raw')
    if s: rec('4', 'dep_audit_raw.json (16 spaces per bank, redundancy table) == stored', 'PASS' if cmp_json(jload(W / 'results' / 'dep_audit_raw.json'), jload(s)) else 'DIFF')
    R = W / 'proj' / 'work' / 'tight' / 'results'
    need_ok(py(DA / 'finalize.py', [W / 'results' / 'dep_audit_raw.json', W / 'results' / 'depaudit.json', R / 'b1.stdout.txt', R / 'b2.stdout.txt'], 'depaudit_finalize', DA), '4 finalize')
    s = stored('depaudit')
    if s:
        a, b = jload(W / 'results' / 'depaudit.json'), jload(s)
        b.pop('comparison_with_arch_and_dep', None)   # added to the stored file afterwards by compare_dep.py (cross-check against the other worker's code), not made by finalize.py
        dk = diff_keys(a, b)
        rec('4', 'depaudit.json (tight_b all-72 + dep cover, from MY stage-1 outputs) == stored, except the key comparison_with_arch_and_dep (added later by compare_dep.py)', 'PASS' if not dk else 'DIFF', 'differing keys=%s' % dk)
    need_ok(py(AR / 'dep_slices.py', [], 'dep_slices', AR), '4 dep_slices')
    (W / 'proj' / 'work' / 'arch').mkdir(exist_ok=True)
    need_ok(py(AR / 'dep_cover.py', [], 'dep_cover', AR), '4 dep_cover')
    cov = jload(AR / 'dep_cover_result.json')
    rec('4', 'dep_cover: every one of the 15 non-plain dependent branches of all 8 banks has a tight slice where g3 is affine', 'PASS' if cov['all_banks_all_15_covered'] else 'DIFF', 'covered=%s' % cov['all_banks_all_15_covered'])
    for key, f in (('dep_slices', 'dep_slices_result.json'), ('dep_cover', 'dep_cover_result.json')):
        s = stored(key)
        if s: rec('4', f + ' == stored', 'PASS' if cmp_json(jload(AR / f), jload(s)) else 'DIFF')


# ------------------------------------------------------------------ stage 5
@timed('5 ledger')
def stage5():
    L = W / 'proj' / 'work' / 'ledger'; (L / 'out').mkdir(exist_ok=True)
    need_ok(py(L / 'step12.py', [], 'step12', L), '5 step12')
    s12 = jload(L / 'out' / 'step12_report.json')
    rec('5', 'step12: 340 branches per bank (36 plain indep + 1 plain dep + 288 indep non-plain + 15 dep non-plain), matches arch', 'PASS' if all(v['matches_arch'] for v in s12.values() if isinstance(v, dict) and 'matches_arch' in v) else 'DIFF')
    need_ok(py(L / 'build_ledger.py', [], 'build_ledger', L), '5 build_ledger')
    led = jload(W / 'proj' / 'shared' / 'final_ledger.json')
    s = stored('ledger')
    if s:
        old = jload(s)
        ev_a, ev_b = led['meta'].pop('evidence', {}), old['meta'].pop('evidence', {})   # evidence = absolute file paths of the two machines' folders
        dk = diff_keys(led, old)
        rec('5', 'final_ledger.json (built from MY variants.csv, lift81_all.csv, tight_slices.json) == stored (meta.evidence holds the absolute paths of each run, same keys)', 'PASS' if not dk and sorted(ev_a) == sorted(ev_b) else 'DIFF', 'differing keys=%s' % dk)
    need_ok(py(L / 'audit_ledger.py', ['--selftest'], 'audit_ledger', L), '5 audit_ledger')
    a = jload(L / 'out' / 'audit_report.json')
    tot = a.get('totals')
    rec('5', 'audit_ledger.py --selftest: all_closed, 0 uncovered (8 of 8 banks CLOSED), derived certificates == ledger', 'PASS' if a.get('all_closed') and not a.get('uncovered_ledger') and not a.get('uncovered_derived') and not a.get('problems') else 'DIFF', 'totals=%s' % json.dumps(tot)[:200])
    s = stored('audit')
    if s: rec('5', 'audit_report.json == stored (55,300 certificates)', 'PASS' if cmp_json(a, jload(s)) else 'DIFF', 'differing keys=%s' % diff_keys(a, jload(s)))
    s = stored('teeth')
    if s:
        t = jload(L / 'out' / 'teeth_results.json'); dk = diff_keys(t, jload(s))
        rec('5', 'teeth_results.json (8 planted-fault tests of the auditor) == stored', 'PASS' if not dk else 'DIFF', 'differing keys=%s' % dk)
    for key, f in (('step12', 'step12_report.json'), ('branches', 'branches.json')):
        s = stored(key)
        if s: rec('5', f + ' == stored', 'PASS' if cmp_json(jload(L / 'out' / f), jload(s)) else 'DIFF')
    s = stored('recmap')
    if s: rec('5', 'record_map.csv byte-equal to stored', 'PASS' if (L / 'out' / 'record_map.csv').read_bytes() == s.read_bytes() else 'DIFF')
    n = sum(1 for b in led.get('banks', {}).values() if b.get('verdict') == 'CLOSED') if isinstance(led.get('banks'), dict) else None
    rec('5', 'ledger bank verdicts CLOSED (expect 8)', 'PASS' if n == 8 else 'NOTE', 'n_closed=%s keys=%s' % (n, list(led.keys())[:8]))


# ------------------------------------------------------------------ stage 6
@timed('6 controls')
def stage6():
    # (a) lift81 planted circuits, stored invocation
    C = W / 'scr' / 'lift81ctrl'; C.mkdir(parents=True, exist_ok=True)
    r = run([CONFIG['PY'], '-B', '-X', 'utf8', W / 'proj' / 'work' / 'lift81' / 'run_controls.py', C, W / 'bin' / 'q3_terminal_binary.exe', W / 'bin' / 'lift81q2.exe'] + CONFIG['CTRL_ARGS'], C, 'run_controls', W / 'logs')
    need_ok(r, '6 run_controls')
    txt = r['stdout'].read_text(errors='replace'); last = [l for l in txt.split('\n') if l.startswith('CONTROLS')]
    m = re.match(r'CONTROLS valid (\d+) invalid (\d+) own variant HIT (\d+) case verdict HIT (\d+) mutants (\d+) mutants excluded (\d+)', last[-1]) if last else None
    got = tuple(int(x) for x in m.groups()) if m else None
    rec('6', 'run_controls.py (seed 1000, 4 per variant, 4 mutants): 36 valid, 27 rejected, 36/36 own variant HIT_81, 144/144 mutants EXCLUDED_81', 'PASS' if got == (36, 27, 36, 36, 144, 144) else 'DIFF', got)
    s = stored('ctrl_stdout')
    if s is None and CONFIG['STORED']:
        pass
    # (b) the 64 indep controls (prepctl seed found by prefix match), same pipeline as the real records
    D = W / 'scr' / 'indep' / 'ctl'; D.mkdir(parents=True, exist_ok=True); I = W / 'proj' / 'work' / 'indep'
    need_ok(py(I / 'prepctl.py', [D, str(CONFIG['CTL_N']), str(CONFIG['CTL_SEED'])], 'prepctl', D, D / 'logs'), '6 prepctl')
    sm = stored('ctl_meta')
    if sm:
        a, b = jload(D / 'ctl_meta.json'), jload(sm)
        rec('6', 'prepctl.py seed %s: 64 planted controls (bank, c1, c2, labels, record lists) == stored ctl_meta.json' % CONFIG['CTL_SEED'], 'PASS' if cmp_json(a, b) else 'DIFF')
    c = cls_stage(D, 'ctl')
    sc = stored('ctl_cls')
    rec('6', 'cls on the control orbits: class counts%s' % (' == stored cls_out_ctl.txt' if sc else ''), ('PASS' if (D / 'cls_out.txt').read_text().split() == sc.read_text().split() else 'DIFF') if sc else 'NOTE', dict(c))
    face_stage(D, 'ctl')
    r = py(I / 'evalctl.py', [D], 'evalctl', D, D / 'logs'); need_ok(r, '6 evalctl')
    ev = r['stdout'].read_text().strip().split('\n')
    ex = jload(D / 'ctl_result.json')
    rec('6', 'indep controls: 64 x 27 records, 0 excluded at S24/H36 (a planted circuit is never excluded)', 'PASS' if not ex['excluded'] and sum(ex['counts'].values()) == 1728 else 'DIFF', ex['counts'])
    rows, problems, info = lift_stage('ctl', D)
    c81 = Counter(r_[6] for r_ in rows if r_[4] == 'H36_HIT'); nh = Counter()
    byrec = defaultdict(list)
    for r_ in rows: byrec[r_[2]].append(r_)
    for rn, rs in byrec.items():
        if rs[0][4] == 'H36_HIT': nh[sum(1 for x in rs if x[6] == 'HIT_81')] += 1
    rec('6', 'lift81q2 on control records: every H36_HIT control record has exactly ONE HIT_81 variant (no false exclusion, no multi-hit), 1,174 records', 'PASS' if dict(nh) == {1: 1174} and not problems else 'DIFF', 'n_hit dist=%s problems=%d' % (dict(nh), len(problems)))
    # merged lift81_all.csv (real + ctl) as the stored one, and ctl_truth_variants.csv
    real = []
    with open(W / 'proj' / 'work' / 'run81' / 'lift81_all.csv', newline='') as f:
        for r_ in csv.DictReader(f): real.append((r_['set'], r_['orbit'], int(r_['rec']), r_['name'], r_['status36'], int(r_['vi']), r_['status81'], float(r_['sec'])))
    write_lift(W / 'proj' / 'work' / 'run81' / 'lift81_all.csv', real + rows)
    import numpy as np
    z = np.load(D / 'records.npz'); recs = [x.split() for x in z['recs']]; meta = jload(D / 'ctl_meta.json'); rec2ctl = {ri: m['ctl'] for m in meta for ri in m['records']}
    hits = defaultdict(list)
    for r_ in rows:
        if r_[6] == 'HIT_81': hits[r_[2]].append(r_[5])
    out = []
    for rn in sorted(info):
        if info[rn]['st36'] != 'H36_HIT': continue
        p = recs[rn]; k = rec2ctl[rn]; hv = hits.get(rn, [])
        out.append((k, p[1], '%s%s' % (p[2], p[3]), p[5], rn, hv[0] if len(hv) == 1 else (' '.join(map(str, hv)) if hv else ''), len(hv)))
    with open(W / 'proj' / 'work' / 'run81' / 'ctl_truth_variants.csv', 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['ctl_id', 'bank', 'slice', 't2', 'rec', 'vi_hit', 'n_hit'])
        for r_ in out: w.writerow(r_)
    s = stored('ctl_tv')
    if s: rec('6', 'ctl_truth_variants.csv (1,174 control records and the variant each hits) byte-equal to stored', 'PASS' if (W / 'proj' / 'work' / 'run81' / 'ctl_truth_variants.csv').read_bytes() == s.read_bytes() else 'DIFF', 'rows=%d' % len(out))
    s = stored('lift')
    if s:
        oldc = sorted((r_['orbit'], int(r_['rec']), r_['name'], r_['status36'], int(r_['vi']), r_['status81']) for r_ in csv.DictReader(open(s, newline='')) if r_['set'] == 'ctl')
        rec('6', 'lift81_all.csv ctl rows (all columns but seconds) == stored', 'PASS' if oldc == sorted((r_[1], r_[2], r_[3], r_[4], r_[5], r_[6]) for r_ in rows) else 'DIFF', 'n=%d vs %d' % (len(rows), len(oldc)))
    # (c) ledger step 3: map (record, variant) -> branch on the controls
    L = W / 'proj' / 'work' / 'ledger'
    r = py(L / 'step3_controls.py', [], 'step3_controls', L); need_ok(r, '6 step3_controls')
    j = jload(L / 'out' / 'step3_controls.json')
    rec('6', 'step3_controls.py: (record, variant) -> branch map gives the planted variant on 1,174 of 1,174 control records, 0 bad frames', 'PASS' if j['records'] == 1174 and j['match'] == 1174 and j['frame_bad'] == 0 and not j['mismatch'] else 'DIFF', {k: j[k] for k in ('records', 'match', 'frame_bad', 'mismatch_n')})
    s = stored('step3')
    if s: rec('6', 'step3_controls.json == stored', 'PASS' if cmp_json(j, jload(s)) else 'DIFF', diff_keys(j, jload(s)))


# ------------------------------------------------------------------ main
def write_result(path):
    L = ['# REPLAY_RESULT (clean-room replay of the q2 closure, lab)', '', 'Run folder: `%s`' % P(W), 'Stored results compared: %s' % (P(CONFIG['STORED']) if CONFIG['STORED'] else 'none (NOT_CHECKED)'), '',
         'Wall time per stage (s): %s' % json.dumps(TIMES), '', '| stage | check | result | detail |', '|---|---|---|---|']
    for s, c, st, d in RES: L.append('| %s | %s | %s | %s |' % (s, c.replace('|', '/'), st, str(d).replace('|', '/')[:300]))
    cnt = Counter(st for _, _, st, _ in RES)
    L += ['', 'Totals: %s' % dict(cnt)]
    Path(path).write_text('\n'.join(L) + '\n', encoding='utf8', newline='\n')


def main():
    global W
    a = sys.argv[1:]
    if not a: print(__doc__); sys.exit(2)
    W = Path(os.path.abspath(a[0])); W.mkdir(parents=True, exist_ok=True)
    stages = [0, 1, 2, 3, 4, 5, 6]
    for i, x in enumerate(a):
        if x == '--stages': stages = [int(t) for t in a[i + 1].split(',')]
        if x == '--runner': CONFIG['RUNNER'] = os.path.abspath(a[i + 1])
        if x == '--stored': CONFIG['STORED'] = Path(os.path.abspath(a[i + 1]))
        if x == '--workers': CONFIG['WORKERS'] = int(a[i + 1])
        if x == '--ctl-n': CONFIG['CTL_N'] = int(a[i + 1])
    if stages != [0] and 0 not in stages and not (W / 'bin' / 'cls.exe').exists(): stages = [0] + stages
    rf = W / 'results' / 'results.json'
    if rf.exists():
        old = jload(rf); RES.extend(tuple(x) for x in old['res']); TIMES.update(old['times'])
    for s in stages:
        RES[:] = [r for r in RES if not r[0].startswith(str(s))]
        {0: stage0, 1: stage1, 2: stage2, 3: stage3, 4: stage4, 5: stage5, 6: stage6}[s]()
        (W / 'results').mkdir(exist_ok=True)
        rf.write_text(json.dumps(dict(res=RES, times=TIMES), indent=1), encoding='utf8')
        write_result(W / 'REPLAY_RESULT.md')


if __name__ == '__main__':
    main()
