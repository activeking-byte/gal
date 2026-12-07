"""Tappa 5: passaggio tra basi, matrice rappresentativa sotto cambio di base, rette e piani."""
import sympy as sp
from util import L, aug, vec, check_solution_set


def calc():
    R = {}

    # Capire: matrice di passaggio in R^2
    v1, v2 = sp.Matrix([1, 1]), sp.Matrix([1, -1])
    S = sp.Matrix.hstack(v1, v2)
    R['c_S'], R['c_Si'] = L(S), L(S.inv())

    # Vedere 1: L: R^3 -> R^2, A canonica; nuova base nel dominio, canonica nel codominio
    A = sp.Matrix([[1, 0, 2], [0, 1, -1]])
    SV = sp.Matrix([[-2, 1, 0], [1, 0, 1], [1, 0, 0]])
    assert SV.rank() == 3
    At = A * SV
    assert At == sp.Matrix([[0, 1, 0], [0, 0, 1]])
    R['v_A'], R['v_SV'], R['v_At'] = L(A), L(SV), L(At)
    for j in range(3):
        R['v_b%d' % (j + 1)] = vec(*SV[:, j])
    # controllo con un vettore: coordinate b~ = (1,2,3) rispetto a B~
    bt = sp.Matrix([1, 2, 3]); xv = SV * bt
    assert A * xv == At * bt
    R['v_bt'], R['v_x'], R['v_Ax'] = vec(*bt), vec(*xv), vec(*(A * xv))

    # Vedere 2 (tocca a te): piano parametrico -> cartesiano
    r0 = sp.Matrix([1, 0, 2]); u = sp.Matrix([1, 1, 0]); w = sp.Matrix([0, 1, 2])
    n = sp.Matrix.hstack(u, w).T.nullspace()[0]
    n = n / sp.gcd(list(n)) if all(e.is_integer for e in n) else n
    n = n * (1 if n[0] > 0 else -1)
    assert n.T * u == sp.zeros(1) and n.T * w == sp.zeros(1)
    d = (n.T * r0)[0]
    R['v2_r0'], R['v2_u'], R['v2_w'], R['v2_n'] = vec(*r0), vec(*u), vec(*w), vec(*n)
    R['v2_UT'] = L(sp.Matrix([[1, 1, 0], [0, 1, 2]]))
    R['v2_eq'] = r'%s=%s' % (sp.latex(n[0] * sp.Symbol('x') + n[1] * sp.Symbol('y') + n[2] * sp.Symbol('z')), sp.latex(d))
    assert list(n) == [2, -2, 1] and d == 4

    # 05.0.1 matrice di passaggio
    B1, B2 = sp.Matrix([2, 1]), sp.Matrix([1, 1])
    Bt1, Bt2 = sp.Matrix([3, 2]), sp.Matrix([1, 0])
    Bm = sp.Matrix.hstack(B1, B2)
    Sp = Bm.inv() * sp.Matrix.hstack(Bt1, Bt2)
    assert Bm * Sp == sp.Matrix.hstack(Bt1, Bt2)
    R['e01_b1'], R['e01_b2'], R['e01_t1'], R['e01_t2'] = vec(*B1), vec(*B2), vec(*Bt1), vec(*Bt2)
    R['e01_S'] = L(Sp)
    assert Sp == sp.Matrix([[1, 1], [1, -1]])

    # 05.1.1 cambio di coordinate c~ = S^{-1} c
    c = sp.Matrix([4, 2])
    ct = Sp.inv() * c
    assert Sp * ct == c and ct == sp.Matrix([3, 1])
    R['e11_c'], R['e11_ct'], R['e11_Si'] = vec(*c), vec(*ct), L(Sp.inv())

    # 05.1.2 retta per due punti, punto sulla retta
    P, Q = sp.Matrix([1, 2, -1]), sp.Matrix([3, 1, 1])
    a = Q - P
    T = sp.Matrix([5, 0, 3])
    tt = (T - P)[0] / a[0]
    assert P + tt * a == T and tt == 2
    T2 = sp.Matrix([5, 0, 2])
    assert sp.Matrix.hstack(a, T2 - P).rank() == 2
    R['e12_a'], R['e12_T'], R['e12_T2'] = vec(*a), vec(*T), vec(*T2)

    # 05.2.1 cartesiana di un piano per tre punti
    A1, A2, A3 = sp.Matrix([1, 0, 0]), sp.Matrix([0, 2, 0]), sp.Matrix([1, 1, 1])
    uu, ww = A2 - A1, A3 - A1
    nn = sp.Matrix.hstack(uu, ww).T.nullspace()[0]
    nn = nn * sp.ilcm(*[sp.fraction(e)[1] for e in nn])
    nn = nn if nn[0] > 0 else -nn
    dd = (nn.T * A1)[0]
    for Pt in (A1, A2, A3):
        assert (nn.T * Pt)[0] == dd
    assert list(nn) == [2, 1, -1] and dd == 2
    R['e21_u'], R['e21_w'] = vec(*uu), vec(*ww)

    # 05.2.2 retta in R^3 da cartesiane a parametriche
    C = sp.Matrix([[1, 1, -1], [0, 1, 2]]); bc = sp.Matrix([2, 1])
    p0 = sp.Matrix([1, 1, 0]); dir_ = sp.Matrix([3, -2, 1])
    check_solution_set(C, bc, p0, [dir_])
    R['e22_p0'], R['e22_d'] = vec(*p0), vec(*dir_)

    # 05.3.1 matrice rispetto a una base adattata: diventa diagonale
    M = sp.Matrix([[3, 1], [1, 3]])
    Sb = sp.Matrix([[1, 1], [1, -1]])
    Mt = Sb.inv() * M * Sb
    assert Mt == sp.diag(4, 2)
    R['e31_M'], R['e31_Sb'], R['e31_Sbi'], R['e31_Mt'] = L(M), L(Sb), L(Sb.inv()), L(Mt)
    R['e31_MS'] = L(M * Sb)

    # 05.F.1 stile esame: L definita sui vettori di una base
    # L: R^3 -> R^2, L(1,1,0) = (1,0), L(0,1,1) = (0,1), L(1,0,1) = (1,1)
    Bt = sp.Matrix([[1, 0, 1], [1, 1, 0], [0, 1, 1]])
    Img = sp.Matrix([[1, 0, 1], [0, 1, 1]])
    assert Bt.rank() == 3
    Acan = Img * Bt.inv()
    assert Acan * Bt == Img
    R['eF_Bt'], R['eF_Img'], R['eF_Bti'], R['eF_A'] = L(Bt), L(Img), L(Bt.inv()), L(Acan)
    # (c) rispetto a B~ nel dominio e C~ = {(1,1),(1,-1)} nel codominio
    SW = sp.Matrix([[1, 1], [1, -1]])
    At2 = SW.inv() * Acan * Bt
    assert At2 == SW.inv() * Img
    R['eF_SWi'], R['eF_At'] = L(SW.inv()), L(At2)
    # (d) ker
    kerv = Acan.nullspace()
    assert len(kerv) == 1
    kv = kerv[0] * sp.ilcm(*[sp.fraction(e)[1] for e in kerv[0]])
    kv = kv if kv[0] >= 0 else -kv
    assert Acan * kv == sp.zeros(2, 1)
    R['eF_k'] = vec(*kv)
    # verifica: (1,1,0)+(0,1,1)-(1,0,1) = (0,2,0) va in (1,0)+(0,1)-(1,1) = 0
    assert kv == sp.Matrix([0, 1, 0])
    return R
