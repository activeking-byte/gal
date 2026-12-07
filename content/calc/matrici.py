"""Tappa 2: algebra delle matrici, Rouche-Capelli, Cramer, inversa, MEG-J, equazioni di matrici."""
import sympy as sp
from util import L, aug, vec, is_echelon, check_solution_set

k = sp.symbols('k')


def rref_aug(M):
    """Forma totalmente ridotta (pivot 1, zeri sopra e sotto)."""
    return M.rref()[0]


def calc():
    R = {}

    # Capire: prodotto non commutativo
    A = sp.Matrix([[1, 2], [0, 1]]); B = sp.Matrix([[1, 0], [3, 1]])
    assert A * B != B * A
    R['c_A'], R['c_B'], R['c_AB'], R['c_BA'] = L(A), L(B), L(A * B), L(B * A)

    # Capire: AB = 0 con A, B non nulle
    N1 = sp.Matrix([[1, 1], [1, 1]]); N2 = sp.Matrix([[1, -1], [-1, 1]])
    assert N1 * N2 == sp.zeros(2) and N1 != sp.zeros(2) and N2 != sp.zeros(2)
    R['c_N1'], R['c_N2'] = L(N1), L(N2)

    # Vedere 1: inversa colonna per colonna (esempio degli appunti, ridotto ai conti)
    V = sp.Matrix([[1, 0, 1], [0, 1, 2], [0, 0, 1]])
    Vi = V.inv()
    assert V * Vi == sp.eye(3) and Vi * V == sp.eye(3)
    R['v_A'], R['v_Ai'] = L(V), L(Vi)
    for j in range(3):
        R['v_u%d' % (j + 1)] = vec(*Vi[:, j])
    bb = sp.Matrix([1, 2, 3])
    R['v_b'], R['v_x'] = vec(*bb), vec(*(Vi * bb))
    assert V * (Vi * bb) == bb

    # Vedere 2 (tocca a te): MEG-J su [A|I]
    G = sp.Matrix([[1, 2, 0], [0, 1, 1], [1, 2, 1]])
    GI = G.row_join(sp.eye(3))
    G1 = GI.copy(); G1[2, :] = GI[2, :] - GI[0, :]                  # R3 -> R3 - R1
    assert is_echelon(G1[:, :3])
    G2 = G1.copy(); G2[1, :] = G1[1, :] - G1[2, :]                  # R2 -> R2 - R3
    G3 = G2.copy(); G3[0, :] = G2[0, :] - 2 * G2[1, :]              # R1 -> R1 - 2R2
    assert G3[:, :3] == sp.eye(3) and G3[:, 3:] == G.inv()
    R['v2_AI'] = r'\left[\begin{array}{ccc|ccc}' + r' \\ '.join(' & '.join(sp.latex(e) for e in GI.row(i)) for i in range(3)) + r'\end{array}\right]'
    def a33(M):
        return r'\left[\begin{array}{ccc|ccc}' + r' \\ '.join(' & '.join(sp.latex(e) for e in M.row(i)) for i in range(3)) + r'\end{array}\right]'
    R['v2_AI'], R['v2_G1'], R['v2_G3'] = a33(GI), a33(G1), a33(G3)
    R['v2_inv'] = L(G.inv())

    # 02.0.1 tipi e prodotti possibili
    P = sp.Matrix([[1, 0, 2], [-1, 3, 1]]); Q = sp.Matrix([[2, 1], [0, 1], [1, 0]])
    R['e01_P'], R['e01_Q'] = L(P), L(Q)
    R['e01_PQ'], R['e01_QP'] = L(P * Q), L(Q * P)
    assert (P * Q).shape == (2, 2) and (Q * P).shape == (3, 3)
    R['e01_PQ11'] = str((P * Q)[0, 0])

    # 02.1.1 trasposta del prodotto
    assert (P * Q).T == Q.T * P.T
    R['e11_PQT'] = L((P * Q).T)
    R['e11_QTPT'] = L(Q.T * P.T)

    # 02.1.2 Rouche-Capelli: numero di soluzioni e parametri
    A2 = sp.Matrix([[1, 2, -1, 0], [2, 4, 0, 2], [1, 2, 1, 2]]); b2 = sp.Matrix([1, 4, 3])
    assert A2.rank() == 2 and A2.row_join(b2).rank() == 2
    p = sp.Matrix([2, 0, 1, 0]); d1 = sp.Matrix([-2, 1, 0, 0]); d2 = sp.Matrix([-1, 0, -1, 1])
    check_solution_set(A2, b2, p, [d1, d2])
    R['e12_sis'] = r'\begin{cases} x_1+2x_2-x_3=1\\ 2x_1+4x_2+2x_4=4\\ x_1+2x_2+x_3+2x_4=3 \end{cases}'
    R['e12_U'] = aug(sp.Matrix([[1, 2, -1, 0], [0, 0, 2, 2], [0, 0, 0, 0]]), sp.Matrix([1, 2, 0]))
    R['e12_sol'] = r'\left\{\vv x=%s+s%s+t%s : s,t\in\R\right\}' % (vec(*p), vec(*d1), vec(*d2))

    # 02.1.3 inversa 2x2 con la formula
    M = sp.Matrix([[3, 5], [1, 2]])
    assert M.det() == 1
    R['e13_M'], R['e13_Mi'] = L(M), L(M.inv())

    # 02.2.1 inversa 3x3 con MEG-J
    H = sp.Matrix([[1, 1, 0], [0, 1, 1], [1, 0, 2]])
    assert H.rank() == 3
    R['e21_H'], R['e21_Hi'] = L(H), L(H.inv())
    assert H * H.inv() == sp.eye(3)
    R['e21_det'] = str(H.det())

    # 02.2.2 equazione AX = B
    A3 = sp.Matrix([[2, 1], [1, 1]]); B3 = sp.Matrix([[1, 0, 3], [2, 1, 1]])
    X = A3.inv() * B3
    assert A3 * X == B3
    R['e22_A'], R['e22_B'], R['e22_Ai'], R['e22_X'] = L(A3), L(B3), L(A3.inv()), L(X)
    # e YA = B'
    B4 = sp.Matrix([[1, 1], [0, 3]])
    Y = B4 * A3.inv()
    assert Y * A3 == B4
    R['e22_B2'], R['e22_Y'] = L(B4), L(Y)

    # 02.3.1 invertibilita' al variare di k
    Ak = sp.Matrix([[1, 2, k], [0, k, 1], [1, 2, 2]])
    # MEG: R3 -> R3 - R1: [0,0,2-k]; pivot k (colonna 2) e 2-k (colonna 3)
    U = sp.Matrix([[1, 2, k], [0, k, 1], [0, 0, 2 - k]])
    assert sp.simplify(Ak.det() - U.det()) == 0
    for kv in [0, 2]:
        assert Ak.subs(k, kv).rank() == 2
    for kv in [1, -1, 3, 5]:
        assert Ak.subs(k, kv).rank() == 3
    R['e31_A'], R['e31_U'] = L(Ak), L(U)
    A0 = Ak.subs(k, 0)
    R['e31_A0'] = L(A0)

    # 02.F.1 stile esame: A_k, invertibilita', inversa, equazione AX=B con A singolare
    F = sp.Matrix([[1, 0, 1], [2, 1, k], [1, 1, 0]])
    UF = sp.Matrix([[1, 0, 1], [0, 1, k - 2], [0, 0, 1 - k]])
    # R2 -> R2 - 2R1, R3 -> R3 - R1, R3 -> R3 - R2
    assert sp.simplify(F.det() - UF.det()) == 0
    assert F.subs(k, 1).rank() == 2 and all(F.subs(k, v).rank() == 3 for v in [0, 2, 3, -1])
    R['eF_A'], R['eF_U'] = L(F), L(UF)
    F0 = F.subs(k, 0)
    R['eF_A0'], R['eF_A0i'] = L(F0), L(F0.inv())
    assert F0 * F0.inv() == sp.eye(3)
    # (c) k=1: AX = B con B colonna (1,3,2)^T e (1,0,0)^T
    F1 = F.subs(k, 1)
    c1 = sp.Matrix([1, 3, 2]); c2 = sp.Matrix([1, 0, 0])
    assert F1.row_join(c1).rank() == 2 and F1.row_join(c2).rank() == 3
    R['eF_A1'] = L(F1)
    R['eF_B1'] = L(c1.row_join(c1 * 2))
    R['eF_B2'] = L(c1.row_join(c2))
    # soluzioni di F1 x = c1: x = (1,1,0) + t(-1,1,1)
    check_solution_set(F1, c1, sp.Matrix([1, 1, 0]), [sp.Matrix([-1, 1, 1])])
    R['eF_U1'] = aug(sp.Matrix([[1, 0, 1], [0, 1, -1], [0, 0, 0]]), sp.Matrix([1, 1, 0]))

    # crocette
    C = sp.Matrix([[2, 4], [1, 2]])
    assert C.rank() == 1 and C.det() == 0
    R['mc_C'] = L(C)
    D = sp.Matrix([[1, 1], [0, 1]])
    R['mc_D'] = L(D); R['mc_D2'] = L(D * D)
    assert D * D == sp.Matrix([[1, 2], [0, 1]])
    return R
