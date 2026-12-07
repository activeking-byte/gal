"""Tappa 4: basi, dipendenza lineare, generatori, dimensione (problema finale)."""
import sympy as sp
from util import L, aug, vec

k = sp.symbols('k')


def calc():
    R = {}
    v1, v2 = sp.Matrix([1, 0, 1, 2]), sp.Matrix([0, 1, 1, 1])
    v3 = sp.Matrix([2, 1, k, 5])
    A = sp.Matrix.hstack(v1, v2, v3)
    U = sp.Matrix([[1, 0, 2], [0, 1, 1], [0, 0, k - 3], [0, 0, 0]])
    # riduzione: R3-R1, R4-2R1, poi R3-R2, R4-R2
    M = A.copy()
    M[2, :] -= M[0, :]; M[3, :] -= 2 * M[0, :]
    M[2, :] -= M[1, :]; M[3, :] -= M[1, :]
    assert sp.simplify(M - U) == sp.zeros(4, 3)
    assert [x for x in [0, 1, 2, 3, 4] if A.subs(k, x).rank() < 3] == [3]
    assert v3.subs(k, 3) == 2 * v1 + v2
    A0 = A.subs(k, 0)
    w = sp.Matrix([3, 0, 0, 6]); c = sp.Matrix([1, -1, 1])
    assert A0 * c == w and A0.rank() == 3
    w2 = sp.Matrix([1, 0, 0, 0])
    assert A0.row_join(w2).rank() == 4  # w2 non sta nello span
    R['eF_v1'], R['eF_v2'], R['eF_v3'] = vec(*v1), vec(*v2), vec(*v3)
    R['eF_A'], R['eF_U'] = L(A), L(U)
    R['eF_w'], R['eF_w2'] = vec(*w), vec(*w2)
    return R
