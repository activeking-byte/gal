"""Tappa 4: applicazioni lineari, nucleo e immagine, controimmagini, basi e coordinate, matrice rappresentativa."""
import sympy as sp
from util import L, aug, vec, check_solution_set

k, x = sp.symbols('k x')


def calc():
    R = {}

    # Vedere 1: L(x,y,z) = (x + 2y - z, 2x + 4y + z): matrice, nucleo, controimmagine
    A = sp.Matrix([[1, 2, -1], [2, 4, 1]])
    R['v_A'] = L(A)
    for j in range(3):
        R['v_Le%d' % (j + 1)] = vec(*A[:, j])
    U = sp.Matrix([[1, 2, -1], [0, 0, 3]])
    M = A.copy(); M[1, :] = M[1, :] - 2 * M[0, :]
    assert M == U
    R['v_U'] = L(U)
    n1 = sp.Matrix([-2, 1, 0])
    check_solution_set(A, sp.zeros(2, 1), sp.zeros(3, 1), [n1])
    R['v_n1'] = vec(*n1)
    w = sp.Matrix([2, 7]); v0 = sp.Matrix([3, 0, 1])
    assert A * v0 == w
    check_solution_set(A, w, v0, [n1])
    R['v_w'], R['v_v0'] = vec(*w), vec(*v0)
    R['v_Uw'] = aug(U, sp.Matrix([2, 3]))

    # Vedere 2 (tocca a te): coordinate rispetto a una base di R^3
    S = sp.Matrix([[1, 1, 0], [0, 1, 1], [1, 0, 2]])
    assert S.rank() == 3
    v = sp.Matrix([2, 3, 4])
    c = S.LUsolve(v)
    assert S * c == v
    R['v2_b1'], R['v2_b2'], R['v2_b3'] = vec(*S[:, 0]), vec(*S[:, 1]), vec(*S[:, 2])
    R['v2_v'] = vec(*v)
    R['v2_Sv'] = aug(S, v)
    # R3 -> R3 - R1: [0,-1,2 | 2]; R3 -> R3 + R2: [0,0,3 | 5]
    R['v2_U'] = aug(sp.Matrix([[1, 1, 0], [0, 1, 1], [0, 0, 3]]), sp.Matrix([2, 3, 5]))
    R['v2_c'] = vec(*c)
    R['v2_c3'] = sp.latex(c[2])

    # 04.1.1 matrice rappresentativa
    B = sp.Matrix([[1, -1, 0], [0, 2, 1]])
    R['e11_A'] = L(B)

    # 04.1.2 nucleo e iniettivita'
    C = sp.Matrix([[1, 2], [3, 6], [0, 0]])
    check_solution_set(C, sp.zeros(3, 1), sp.zeros(2, 1), [sp.Matrix([-2, 1])])
    R['e12_C'] = L(C)
    D = sp.Matrix([[1, 1], [1, -1], [2, 0]])
    assert D.rank() == 2
    R['e12_D'] = L(D)

    # 04.1.3 coordinate rispetto a una base di R^2
    T = sp.Matrix([[1, 1], [1, -1]]); vv = sp.Matrix([5, 1])
    cc = T.LUsolve(vv)
    assert cc == sp.Matrix([3, 2])
    R['e13_v'] = vec(*vv)

    # 04.2.1 controimmagine
    E = sp.Matrix([[1, 0, 1, 1], [0, 1, 1, -1], [1, 1, 2, 0]])
    b = sp.Matrix([1, 2, 3]); bb = sp.Matrix([1, 2, 4])
    assert E.rank() == 2 and E.row_join(b).rank() == 2 and E.row_join(bb).rank() == 3
    p = sp.Matrix([1, 2, 0, 0]); d1 = sp.Matrix([-1, -1, 1, 0]); d2 = sp.Matrix([-1, 1, 0, 1])
    check_solution_set(E, b, p, [d1, d2])
    R['e21_E'], R['e21_b'], R['e21_bb'] = L(E), vec(*b), vec(*bb)
    R['e21_p'], R['e21_d1'], R['e21_d2'] = vec(*p), vec(*d1), vec(*d2)

    # 04.2.2 derivata P2 -> P1 e coordinate di un polinomio
    # base B = {1, x, x^2} di P2, C = {1, x} di P1; D(p) = p'
    Dm = sp.Matrix([[0, 1, 0], [0, 0, 2]])
    q = 3 - x + 4 * x**2
    cq = sp.Matrix([3, -1, 4]); dq = sp.Poly(sp.diff(q, x), x).all_coeffs()[::-1]
    assert Dm * cq == sp.Matrix(dq)
    R['e22_D'] = L(Dm)
    R['e22_Dq'] = vec(*(Dm * cq))
    # coordinate di q rispetto a {1, 1+x, (1+x)^2}
    a, bco, cco = sp.symbols('a b c')
    sol = sp.solve(sp.Poly(a + bco * (1 + x) + cco * (1 + x)**2 - q, x).all_coeffs(), [a, bco, cco])
    cb = sp.Matrix([sol[a], sol[bco], sol[cco]])
    assert cb == sp.Matrix([8, -9, 4])
    R['e22_cb'] = vec(*cb)

    # 04.3.1 base di R^3 al variare di k
    Sk = sp.Matrix([[1, 0, k], [1, 1, 0], [0, k, 1]])
    # R2 -> R2 - R1: [0,1,-k]; R3 -> R3 - k R2: [0,0,1+k^2]
    Uk = sp.Matrix([[1, 0, k], [0, 1, -k], [0, 0, 1 + k**2]])
    assert sp.expand(Sk.det() - Uk.det()) == 0
    R['e31_v1'], R['e31_v2'], R['e31_v3'] = vec(*Sk[:, 0]), vec(*Sk[:, 1]), vec(*Sk[:, 2])
    R['e31_U'] = L(Uk)

    # 04.F.1 stile esame
    F = sp.Matrix([[1, 1, 0], [0, 1, k], [1, 0, -1]])
    # R3 -> R3 - R1: [0,-1,-1]; R3 -> R3 + R2: [0,0,k-1]
    UF = sp.Matrix([[1, 1, 0], [0, 1, k], [0, 0, k - 1]])
    assert sp.expand(F.det() - UF.det()) == 0
    F1 = F.subs(k, 1)
    nF = sp.Matrix([1, -1, 1])
    check_solution_set(F1, sp.zeros(3, 1), sp.zeros(3, 1), [nF])
    wF = sp.Matrix([2, 1, 1]); pF = sp.Matrix([1, 1, 0])
    check_solution_set(F1, wF, pF, [nF])
    wF2 = sp.Matrix([1, 0, 0])
    assert F1.row_join(wF2).rank() == 3
    R['eF_A'], R['eF_U'] = L(F), L(UF)
    R['eF_n'], R['eF_w'], R['eF_p'], R['eF_w2'] = vec(*nF), vec(*wF), vec(*pF), vec(*wF2)
    R['eF_U1'] = aug(UF.subs(k, 1), sp.Matrix([2, 1, 0]))
    R['eF_U2'] = aug(UF.subs(k, 1), sp.Matrix([1, 0, -1]))
    # verifica riduzioni con termini noti
    for rhs, atteso in ((wF, sp.Matrix([2, 1, 0])), (wF2, sp.Matrix([1, 0, -1]))):
        Mx = F1.row_join(rhs); Mx[2, :] = Mx[2, :] - Mx[0, :]; Mx[2, :] = Mx[2, :] + Mx[1, :]
        assert Mx[:, 3] == atteso and Mx[:, :3] == UF.subs(k, 1)
    return R
