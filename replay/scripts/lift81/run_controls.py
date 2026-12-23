"""Planted controls through the q2 81-point stage (lift81q2).
Builds random valid 7-gate q2 circuits in the ENGINE chart (y-chart: S24 = {y0,y1,y2 != 0}, face coordinate fc,
other two coordinates j0<j1 are the first-layer coordinates), gate 3 = (y_fc + c1*e_j0 + c2*e_j1 + b)^2 with e_j = y_j^2-1,
gates 4..7 random arguments from the current span, readout random with nonzero coefficient on gate 7.
For each control: S24 truth -> q3_terminal_binary (own V2 graph) -> lift81q2 on the control (all 9 variants)
plus mutated copies (one value outside S24 changed). Only runs g++-built programs of this folder.
usage: python -B -X utf8 run_controls.py OUTDIR TERMINAL_EXE LIFT_EXE PER_VARIANT SEED0 [NMUT]"""
import sys, random, itertools, subprocess, json, time
from pathlib import Path

out = Path(sys.argv[1]); term = sys.argv[2]; lift = sys.argv[3]
per = int(sys.argv[4]); seed0 = int(sys.argv[5]); nmut = int(sys.argv[6]) if len(sys.argv) > 6 else 3
out.mkdir(parents=True, exist_ok=True)
pts = list(itertools.product(range(3), repeat=4))
P = [(a, b, c, d) for a in (1, 2) for b in (1, 2) for c in (1, 2) for d in range(3)]
Pidx = [p[0] * 27 + p[1] * 9 + p[2] * 3 + p[3] for p in P]
inS24 = set(Pidx)
Y = [list(p) for p in pts]

def vec(f): return [f(y) % 3 for y in Y]

def gen(rng, fc, c1, c2):
    j0, j1 = [j for j in range(3) if j != fc]
    one = [1] * 81
    ys = [vec(lambda y, j=j: y[j]) for j in range(4)]
    e0 = vec(lambda y: y[j0] * y[j0] + 2); e1 = vec(lambda y: y[j1] * y[j1] + 2)
    r1, r2, b3 = rng.randrange(3), rng.randrange(3), rng.randrange(3)
    g1 = vec(lambda y: (y[j0] + r1) ** 2); g2 = vec(lambda y: (y[j1] + r2) ** 2)
    w = [(ys[fc][i] + c1 * e0[i] + c2 * e1[i] + b3) % 3 for i in range(81)]
    g3 = [x * x % 3 for x in w]
    span = [one] + ys + [g1, g2, g3]
    for _ in range(4):
        while True:
            co = [rng.randrange(3) for _ in span]
            if any(co[1:]): break
        u = [sum(c * s[i] for c, s in zip(co, span)) % 3 for i in range(81)]
        span.append([x * x % 3 for x in u])
    while True:
        co = [rng.randrange(3) for _ in span]
        if co[-1]: break
    return [sum(c * s[i] for c, s in zip(co, span)) % 3 for i in range(81)]

def run(cmd, cwd):
    return subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, timeout=1500)

results = []
t_all = time.time()
seed = seed0
for vi in range(9):
    c1, c2 = vi % 3, vi // 3
    made = 0
    while made < per:
        seed += 1
        rng = random.Random(seed)
        fc = rng.randrange(3)
        truth = gen(rng, fc, c1, c2)
        name = f"ctrl_s{seed}_fc{fc}_v{vi}"
        d = out / name; d.mkdir(exist_ok=True)
        t24 = [truth[i] for i in Pidx]
        (d / 'q3.txt').write_text('24 1\n' + ''.join(' '.join(map(str, p)) + '\n' for p in P) + 'ctrl 0 ' + ' '.join(map(str, t24)) + '\n', newline='\n')
        (d / 'q3_face_target.txt').write_text(' '.join(map(str, truth)) + '\n', newline='\n')
        t0 = time.time()
        r = run([term, 'ctrl', 'q3.txt', 'q3_terminal_v2_ids.txt'], d)
        ids = (d / 'q3_terminal_v2_ids.txt').read_text().split() if (d / 'q3_terminal_v2_ids.txt').exists() else []
        if r.returncode != 0 or not ids:
            results.append({'name': name, 'valid': False, 'why': 'terminal rc=%d ids=%d' % (r.returncode, len(ids))})
            continue
        # cases: the control and nmut mutants (value outside S24 changed)
        recs = [(name, truth)]
        outside = [i for i in range(81) if i not in inS24]
        for m in range(nmut):
            t2 = list(truth); k = rng.choice(outside); t2[k] = (t2[k] + rng.choice((1, 2))) % 3
            recs.append((f"{name}_mut{m}", t2))
        (d / 'cases.txt').write_text(str(len(recs)) + '\n' + ''.join(f"{n} {1 << fc} " + ' '.join(map(str, t)) + '\n' for n, t in recs), newline='\n')
        r2 = run([lift, '--cases', 'cases.txt'], d)
        (d / 'lift.log').write_text(r2.stdout + r2.stderr, newline='\n')
        info = {'name': name, 'valid': True, 'fc': fc, 'variant': vi, 'rc': r2.returncode, 'sec': round(time.time() - t0, 2)}
        cur = None
        for line in r2.stdout.splitlines():
            p = line.split()
            if line.startswith('CASE81'): cur = p[1]; info.setdefault('cases', {})[cur] = {'surv36': p[3], 'var': {}}
            elif line.startswith('VAR81'):
                info['cases'][p[1]]['var'][p[2] + p[3]] = p[-1]
            elif line.startswith('VERDICT81'):
                info['cases'][p[1]]['verdict'] = p[2]
        if r2.returncode != 0 or name not in info.get('cases', {}):
            info['valid'] = False; info['why'] = 'lift rc=%d' % r2.returncode
            results.append(info); continue
        made += 1
        results.append(info)
        print(name, info['cases'][name]['verdict'], 'own', info['cases'][name]['var'].get(f'c1={c1}c2={c2}'),
              'mut', [info['cases'][f'{name}_mut{m}']['verdict'] for m in range(nmut)], flush=True)
(out / 'results.json').write_text(json.dumps(results, indent=1), newline='\n')
ok = [r for r in results if r.get('valid')]
own_hit = sum(1 for r in ok if r['cases'][r['name']]['var'][f"c1={r['variant'] % 3}c2={r['variant'] // 3}"] == 'HIT_81')
not_excl = sum(1 for r in ok if r['cases'][r['name']]['verdict'] == 'HIT_81')
muts = [r['cases'][k]['verdict'] for r in ok for k in r['cases'] if '_mut' in k]
print('CONTROLS valid', len(ok), 'invalid', len(results) - len(ok), 'own variant HIT', own_hit, 'case verdict HIT', not_excl,
      'mutants', len(muts), 'mutants excluded', sum(1 for m in muts if m == 'EXCLUDED_81'), 'sec', round(time.time() - t_all, 1))
