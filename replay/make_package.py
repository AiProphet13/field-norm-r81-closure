# NOTE: lab helper that assembled this package from the lab project folders. It is NOT needed to replay.
# Its paths are placeholders (C:/LAB/...) and do not exist on your machine.
"""make_package.py : how replay/inputs, replay/src and replay/scripts were assembled (run once by the author, NOT part of a replay).
Copies the raw inputs, the C++ sources and the original scripts of the q2 closure worker folders into this package and writes
MANIFEST.sha256. Scripts are copied byte for byte; replay_all.py rewrites the absolute path constants only in the STAGED copies.
Needs the original project on this PC (read only) and the Q3 pack scratch folder q2paste (read only)."""
import hashlib, shutil
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROJ = Path('C:/LAB/CLOSURE')
PASTE = Path('C:/LAB/SCRATCH/q2paste')
INPUTS = {'model_input.json': PASTE / 'q3_work' / 'model_input.json', '_q4_input.txt': PASTE / 'norm_work' / '_q4_input.txt'}
SRC = {'tight_a.cpp': 'work/tight/tight_a.cpp', 'tight_b.cpp': 'work/tight/tight_b.cpp', 'cls.cpp': 'work/indep/cls.cpp',
       'q2_reuse_face.cpp': 'work/indep/q2_reuse_face.cpp', 'lift81q2.cpp': 'work/lift81/lift81q2.cpp',
       'q3_terminal_binary.cpp': 'work/lift81/pack_q3_terminal_binary.cpp'}
SCRIPTS = {'tight': ['gen_targets.py', 'make_json.py'],
           'indep': ['common.py', 'prep.py', 'faceprep.py', 'assemble.py', 'prepctl.py', 'evalctl.py'],
           'depaudit': ['dep_audit.py', 'finalize.py', 'check_truth.py'],
           'arch': ['dep_slices.py', 'dep_cover.py'],
           'lift81': ['run_controls.py'],
           'ledger': ['ledger_core.py', 'rec_transform.py', 'step12.py', 'build_ledger.py', 'audit_ledger.py', 'step3_controls.py']}


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


lines = []
for name, p in INPUTS.items():
    d = HERE / 'inputs' / name; d.parent.mkdir(exist_ok=True); shutil.copyfile(p, d); lines.append('%s  inputs/%s' % (sha(d), name))
for name, rel in SRC.items():
    d = HERE / 'src' / name; d.parent.mkdir(exist_ok=True); shutil.copyfile(PROJ / rel, d); lines.append('%s  src/%s' % (sha(d), name))
for sub, fl in SCRIPTS.items():
    for f in fl:
        d = HERE / 'scripts' / sub / f; d.parent.mkdir(parents=True, exist_ok=True); shutil.copyfile(PROJ / 'work' / sub / f, d)
        lines.append('%s  scripts/%s/%s' % (sha(d), sub, f))
for f in ('replay_all.py', 'run_folders.py'):
    if (HERE / f).exists(): lines.append('%s  %s' % (sha(HERE / f), f))
(HERE / 'MANIFEST.sha256').write_text('\n'.join(lines) + '\n', newline='\n')
print('\n'.join(lines))
