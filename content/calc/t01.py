"""Tappa 1: sistemi lineari e MEG. Ogni risultato mostrato e' calcolato e verificato qui."""
import sympy as sp
from util import L, aug, vec, is_echelon, check_solution_set

x, y, z, w, t, s, k = sp.symbols('x y z w t s k')


def calc():
    R = {}

    # Vedere: sistema 3x4 risolto con MEG, soluzioni con un parametro
    A = sp.Matrix([[1, 2, -1, 1], [2, 4, -1, 3], [-1, -2, 2, 0]])
    b = sp.Matrix([1, 3, 0])
    U = sp.Matrix([[1, 2, -1, 1, 1], [0, 0, 1, 1, 1], [0, 0, 0, 0, 0]])
    M = A.row_join(b)
    M1 = M.copy(); M1[1, :] = M[1, :] - 2 * M[0, :]; M1[2, :] = M[2, :] + M[0, :]
    M2 = M1.copy(); M2[2, :] = M1[2, :] - M1[1, :]
    assert M2 == U and is_echelon(U)
    R['v_A'] = aug(A, b)
    R['v_M1'] = aug(M1[:, :4], M1[:, 4])
    R['v_U'] = aug(U[:, :4], U[:, 4])
    # dipendenti x, z; libere y, w: z = 1 - w, x = 1 - 2y + z - w = 2 - 2y - 2w
    p = sp.Matrix([2, 0, 1, 0]); d1 = sp.Matrix([-2, 1, 0, 0]); d2 = sp.Matrix([-2, 0, -1, 1])
    check_solution_set(A, b, p, [d1, d2])
    assert A.rank() == 2 and M.rank() == 2
    R['v_sol'] = r'\{(2-2s-2t,\ s,\ 1-t,\ t) : s,t\in\K\}'

    # Vedere, secondo esempio (passi "tocca a te"): soluzione unica
    A2v = sp.Matrix([[1, 1, 1], [2, 3, 1], [3, 4, 3]]); b2v = sp.Matrix([2, 3, 7])
    M = A2v.row_join(b2v)
    M1 = M.copy(); M1[1, :] = M[1, :] - 2 * M[0, :]; M1[2, :] = M[2, :] - 3 * M[0, :]
    M2 = M1.copy(); M2[2, :] = M1[2, :] - M1[1, :]
    assert is_echelon(M2) and A2v.rank() == 3
    sol2 = A2v.LUsolve(b2v)
    R['v2_A'] = aug(A2v, b2v); R['v2_M1'] = aug(M1[:, :3], M1[:, 3]); R['v2_U'] = aug(M2[:, :3], M2[:, 3])
    R['v2_sol'] = vec(*sol2)

    # 01.0.1 riconoscere matrici a scala
    m1 = sp.Matrix([[1, 3, 0], [0, 0, 2], [0, 0, 0]])
    m2 = sp.Matrix([[0, 1, 4], [2, 0, 1], [0, 0, 3]])
    m3 = sp.Matrix([[3, 1, 1, 0], [0, 0, 5, 1], [0, 0, 7, 2]])
    m4 = sp.Matrix([[0, 0, 0], [0, 0, 0]])
    assert [is_echelon(m) for m in (m1, m2, m3, m4)] == [True, False, False, True]
    for i, m in enumerate((m1, m2, m3, m4), 1):
        R['e01_m%d' % i] = L(m)

    # 01.1.1 ridurre a scala e rango
    B = sp.Matrix([[1, -1, 2], [2, -1, 3], [3, -3, 7]])
    B1 = sp.Matrix([[1, -1, 2], [0, 1, -1], [0, 0, 1]])
    assert is_echelon(B1) and B.rank() == 3
    assert (B.row(1) - 2 * B.row(0)) == B1.row(1) and (B.row(2) - 3 * B.row(0)) == B1.row(2)
    R['e11_B'] = L(B); R['e11_U'] = L(B1)

    # 01.1.2 rango di una 3x4
    C = sp.Matrix([[1, 2, 0, 1], [2, 4, 1, 1], [3, 6, 1, 2]])
    C1 = sp.Matrix([[1, 2, 0, 1], [0, 0, 1, -1], [0, 0, 0, 0]])
    assert is_echelon(C1) and C.rank() == 2 and C1.rref()[0] == C.rref()[0]
    R['e12_C'] = L(C); R['e12_U'] = L(C1)

    # 01.1.3 lettura delle soluzioni dalla forma a scala
    U3 = sp.Matrix([[1, 0, 2, 3], [0, 1, -1, 1], [0, 0, 0, 2]])
    R['e13_U'] = aug(U3[:, :3], U3[:, 3])
    U4 = sp.Matrix([[1, 1, 0, 2], [0, 1, 1, 0], [0, 0, 1, 1]])
    zz = 1; yy = 0 - zz; xx = 2 - yy
    sol = sp.Matrix([xx, yy, zz])
    assert U4[:, :3] * sol == U4[:, 3]
    R['e13_U2'] = aug(U4[:, :3], U4[:, 3]); R['e13_sol2'] = vec(*sol)

    # 01.2.1 sistema da risolvere con parametri
    A2 = sp.Matrix([[1, 1, 1, 1], [1, 2, 0, 3], [2, 3, 1, 4]])
    b2 = sp.Matrix([2, 3, 5])
    p2 = sp.Matrix([1, 1, 0, 0]); e1 = sp.Matrix([-2, 1, 1, 0]); e2 = sp.Matrix([1, -2, 0, 1])
    check_solution_set(A2, b2, p2, [e1, e2])
    R['e21_sis'] = r'\begin{cases} x+y+z+w=2\\ x+2y+3w=3\\ 2x+3y+z+4w=5 \end{cases}'
    R['e21_U'] = aug(sp.Matrix([[1, 1, 1, 1], [0, 1, -1, 2], [0, 0, 0, 0]]), sp.Matrix([2, 1, 0]))
    assert (A2.row_join(b2)).rank() == 2
    R['e21_sol'] = r'\{(1-2s+t,\ 1+s-2t,\ s,\ t): s,t\in\K\}'

    # 01.2.2 sistema impossibile
    A3 = sp.Matrix([[1, -1, 2], [2, 1, 1], [4, -1, 5]]); b3 = sp.Matrix([1, 0, 3])
    assert A3.rank() == 2 and A3.row_join(b3).rank() == 3
    R['e22_sis'] = r'\begin{cases} x-y+2z=1\\ 2x+y+z=0\\ 4x-y+5z=3 \end{cases}'
    R['e22_U'] = aug(sp.Matrix([[1, -1, 2], [0, 3, -3], [0, 0, 0]]), sp.Matrix([1, -2, 1]))

    # 01.3.1 discussione con parametro k
    Ak = sp.Matrix([[1, 1, 1], [1, k, 1], [1, 1, k]]); bk = sp.Matrix([1, 1, k])
    # riduzione: R2-R1, R3-R1 -> [[1,1,1|1],[0,k-1,0|0],[0,0,k-1|k-1]]
    for kv in [0, 2, 5, -3]:
        Akv = Ak.subs(k, kv); bkv = bk.subs(k, kv)
        assert Akv.rank() == 3
        s0 = Akv.LUsolve(bkv)
        assert s0 == sp.Matrix([0, 0, 1])
    A1 = Ak.subs(k, 1)
    assert A1.rank() == 1 and A1.row_join(bk.subs(k, 1)).rank() == 1
    R['e31_sis'] = r'\begin{cases} x+y+z=1\\ x+ky+z=1\\ x+y+kz=k \end{cases}'
    R['e31_U'] = aug(sp.Matrix([[1, 1, 1], [0, k - 1, 0], [0, 0, k - 1]]), sp.Matrix([1, 0, k - 1]))

    # 01.F.1 stile esame (dalla crocetta di giugno, riformulata): 4 equazioni, 4 incognite
    AF = sp.Matrix([[0, -1, 2, 6], [6, 2, 4, 8], [0, 1, -2, -6], [3, 1, 2, 4]])
    for c, attesa in [(sp.Rational(1, 2), 'inf'), (-1, 'nessuna')]:
        bF = sp.Matrix([0, 1, 0, c])
        r, rc = AF.rank(), AF.row_join(bF).rank()
        assert r == 2 and ((rc == 2) == (attesa == 'inf'))
    pF = sp.Matrix([sp.Rational(1, 6), 0, 0, 0])
    f1 = sp.Matrix([-sp.Rational(4, 3), 2, 1, 0]); f2 = sp.Matrix([-sp.Rational(10, 3), 6, 0, 1])
    check_solution_set(AF, sp.Matrix([0, 1, 0, sp.Rational(1, 2)]), pF, [f1, f2])
    R['eF1_sis'] = r'\begin{cases} -y+2z+6w=0\\ 6x+2y+4z+8w=1\\ y-2z-6w=0\\ 3x+y+2z+4w=c \end{cases}'
    R['eF1_U'] = aug(sp.Matrix([[3, 1, 2, 4], [0, 1, -2, -6], [0, 0, 0, 0], [0, 0, 0, 0]]),
                     sp.Matrix([sp.Symbol('c'), 0, 1 - 2 * sp.Symbol('c'), 0]))
    R['eF1_sol'] = r'\left\{\left(\tfrac16-\tfrac43 s-\tfrac{10}3 t,\ 2s+6t,\ s,\ t\right): s,t\in\R\right\}'

    # crocette: rango di una matrice con parametro (verifica)
    Q = sp.Matrix([[1, 2, 3], [2, 4, 6], [1, 0, 1]])
    assert Q.rank() == 2
    R['mc2_Q'] = L(Q)
    return R
