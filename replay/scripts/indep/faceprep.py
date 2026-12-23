"""faceprep.py DIR  : DIR holds records.npz, orbits.json, cls_out.txt, ids/ ; writes DIR/fg/<orbit>/ face-stage group folders
(same file layout the pack's q2_reuse_face.exe reads) and DIR/fg_plan.json.  Record id inside a group = 'r<record index>'."""
import sys, json, numpy as np
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import *

D = Path(sys.argv[1])
z = np.load(D / 'records.npz'); V = z['V'].astype(np.int16); ENC = z['ENC']; KEY = z['KEY']
orb = json.load(open(D / 'orbits.json'))
cls = {}
for l in (D / 'cls_out.txt').read_text().split('\n'):
    p = l.split()
    if len(p) >= 4: cls[p[0]] = (int(p[1].split('=')[1]), int(p[2].split('=')[1]), int(p[3].split('=')[1]))
plan = []
for oi, (k, rep) in enumerate(zip(orb['orbit_keys'], orb['rep_record'])):
    c = cls['o%d' % oi]
    if c[0] != 4: continue
    ref81 = V[rep]; ref24 = ref81[HI]
    tab = ref_tables(ref24)
    members = np.flatnonzero(KEY == k)
    lines = []
    for ri in members:
        vi, face = match_to_ref(V[ri], ref24, tab)
        lines.append('r%d %d ' % (ri, face) + ' '.join(map(str, vi.tolist())))
    f = D / 'fg' / ('o%d' % oi); f.mkdir(parents=True, exist_ok=True)
    (f / 'q3_face_target.txt').write_bytes((' '.join(map(str, ref81.tolist())) + '\n').encode())
    (f / 'q3_terminal_v2_ids.txt').write_bytes((D / 'ids' / ('o%d.ids' % oi)).read_bytes())
    (f / 'q3_pilot_group.txt').write_bytes((str(len(members)) + '\n' + '\n'.join(lines) + '\n').encode())
    plan.append({'orbit': oi, 'folder': str(f), 'n': int(len(members)), 'viableV2': c[2]})
json.dump(plan, open(D / 'fg_plan.json', 'w'))
print('groups', len(plan), 'records', sum(p['n'] for p in plan))
