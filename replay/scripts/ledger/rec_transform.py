"""rec_transform.py : reproduce, for a record, the transform the face/81 pipeline used (faceprep.py: match_to_ref against the orbit
representative = lowest record index of the orbit).  Uses the pipeline's own group (common.py: transformations, ref_tables, encode)
because the lift81q2 inputs were made with it; every reconstructed frame is checked against the group file actually fed to lift81q2."""
import sys, numpy as np
from pathlib import Path
sys.path.insert(0, 'C:/LAB/CLOSURE/work/indep')
import common as C

SRC = Path('C:/LAB/SCRATCH/q2build/indep')
BANKI = {r['id']: C.bank_I(r) for r in C.BANKS}


def v81_of_row(bank, t0, t1, lidx, t2):
    return C.build_v81(C.TRUTH, BANKI[bank], C.chart_J(C.FORMS36[lidx]), (t0, t1), t2)


def match(v81, ref24, tab):
    """same arithmetic as common.match_to_ref but returns the transform too."""
    key = C.encode(v81[C.HI])
    gi, sg = tab[key]
    A, b = C.transformations[gi]; AI = C.inv(A)
    z = ((C.pts - b) @ AI.T) % 3
    vi = (sg * v81[z @ C.ix]) % 3
    assert C.encode(vi[C.HI]) == C.encode(ref24)
    fc = int(np.flatnonzero(A[:3, 2])[0])
    return dict(A=A, b=b, sg=sg, vi=vi.astype(np.int16), fc=fc, face=1 << fc, A3=np.array(A[:3, :3], dtype=np.int64))


_ZI = None


def all_frames(v81, R, face):
    """every transform T (7776 maps, sign +-) with R = +-v81 o T^-1 on all 81 points and the same face coordinate as lift81q2 was told: distinct A3 matrices.
    Each such frame is a valid reading of the same lift81q2 result (T2^-1 T1 is a symmetry of the record's 81-point function up to sign)."""
    global _ZI, _FCS
    if _ZI is None:
        _ZI = np.array([((C.pts - b) @ C.inv(A).T % 3) @ C.ix for (A, b) in C.transformations])
        _FCS = np.array([int(np.flatnonzero(A[:3, 2])[0]) for (A, b) in C.transformations])
    G = np.asarray(v81, dtype=np.int64)[_ZI]
    R = np.asarray(R, dtype=np.int64)
    ok = ((G == R).all(axis=1)) | (((2 * G) % 3 == R).all(axis=1))
    ok &= (_FCS == face.bit_length() - 1)
    out = {}
    for gi in np.flatnonzero(ok):
        A3 = np.array(C.transformations[gi][0][:3, :3], dtype=np.int64); out[A3.tobytes()] = A3
    return list(out.values())


def read_group(setname, orbit):
    """q3_pilot_group.txt of an orbit folder: name -> (face, truth list)."""
    lines = (SRC / setname / 'fg' / orbit / 'q3_pilot_group.txt').read_text().split('\n')
    n = int(lines[0]); out = {}
    for l in lines[1:1 + n]:
        p = l.split(); out[p[0]] = (int(p[1]), [int(x) for x in p[2:]])
    return out
