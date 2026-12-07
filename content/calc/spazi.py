"""Tappa 3: invertibilita' del prodotto, spazi vettoriali, sottospazi, combinazioni lineari, span."""
import sympy as sp
from util import L, aug, vec, check_solution_set

k = sp.symbols('k')


def comb(vs, w):
    """Coefficienti c con sum c_i v_i = w (None se w non sta nello span)."""
    A = sp.Matrix.hstack(*vs)
    if A.rank() != A.row_join(w).rank():
        return None
    sol, params = A.gauss_jordan_solve(w)
    return sol.subs({p: 0 for p in params})


def calc():
    R = {}

    # Vedere: w in span{v1, v2}?
    v1 = sp.Matrix([1, 0, 2]); v2 = sp.Matrix([1, 1, 1]); w = sp.Matrix([3, 1, 5]); u = sp.Matrix([1, 2, 1])
    c = comb([v1, v2], w)
    assert c == sp.Matrix([2, 1]) and comb([v1, v2], u) is None
    R['v_v1'], R['v_v2'], R['v_w'], R['v_u'] = vec(*v1), vec(*v2), vec(*w), vec(*u)
    R['v_Aw'] = aug(sp.Matrix.hstack(v1, v2), w)
    R['v_Uw'] = aug(sp.Matrix([[1, 1], [0, 1], [0, 0]]), sp.Matrix([3, 1, 0]))
    R['v_Uu'] = aug(sp.Matrix([[1, 1], [0, 1], [0, 0]]), sp.Matrix([1, 2, -3]))
    # verifica delle riduzioni
    M = sp.Matrix.hstack(v1, v2, w); M[2, :] = M[2, :] - 2 * M[0, :]; M[2, :] = M[2, :] + M[1, :]
    assert M == sp.Matrix([[1, 1, 3], [0, 1, 1], [0, 0, 0]])
    M = sp.Matrix.hstack(v1, v2, u); M[2, :] = M[2, :] - 2 * M[0, :]; M[2, :] = M[2, :] + M[1, :]
    assert M == sp.Matrix([[1, 1, 1], [0, 1, 2], [0, 0, 1]])

    # Vedere 2 (tocca a te): generatori del nucleo di un sistema omogeneo
    H = sp.Matrix([[1, 1, -1, 0], [0, 1, 0, 2]])
    g1 = sp.Matrix([1, 0, 1, 0]); g2 = sp.Matrix([2, -2, 0, 1])
    check_solution_set(H, sp.zeros(2, 1), sp.zeros(4, 1), [g1, g2])
    R['v2_g1'], R['v2_g2'] = vec(*g1), vec(*g2)

    # 03.1.1 combinazione lineare in R^3
    a1 = sp.Matrix([1, 2, 0]); a2 = sp.Matrix([0, 1, 1]); a3 = sp.Matrix([1, 0, 1]); t = sp.Matrix([3, 3, 3])
    cc = comb([a1, a2, a3], t)
    assert sp.Matrix.hstack(a1, a2, a3).rank() == 3 and cc == sp.Matrix([1, 1, 2])
    R['e11_a1'], R['e11_a2'], R['e11_a3'], R['e11_t'] = vec(*a1), vec(*a2), vec(*a3), vec(*t)

    # 03.1.2 inversa del prodotto
    A = sp.Matrix([[1, 1], [0, 1]]); B = sp.Matrix([[2, 0], [1, 1]])
    assert (A * B).inv() == B.inv() * A.inv() and (A * B).inv() != A.inv() * B.inv()
    R['e12_A'], R['e12_B'], R['e12_Ai'], R['e12_Bi'] = L(A), L(B), L(A.inv()), L(B.inv())
    R['e12_ABi'], R['e12_sbagliata'] = L((A * B).inv()), L(A.inv() * B.inv())

    # 03.2.2 span come soluzioni di un omogeneo in R^4
    K = sp.Matrix([[1, -1, 0, 2], [2, -2, 1, 3]])
    # R2 -> R2 - 2R1: [0,0,1,-1]; libere x2 = s, x4 = t; x3 = t; x1 = s - 2t
    h1 = sp.Matrix([1, 1, 0, 0]); h2 = sp.Matrix([-2, 0, 1, 1])
    check_solution_set(K, sp.zeros(2, 1), sp.zeros(4, 1), [h1, h2])
    R['e22_sis'] = r'\begin{cases} x_1-x_2+2x_4=0\\ 2x_1-2x_2+x_3+3x_4=0\end{cases}'
    R['e22_h1'], R['e22_h2'] = vec(*h1), vec(*h2)

    # 03.3.1 parametro: w_k in span{v1, v2}
    b1 = sp.Matrix([1, 1, 0]); b2 = sp.Matrix([2, 1, 1]); wk = sp.Matrix([1, k, 2])
    Mk = sp.Matrix.hstack(b1, b2, wk)
    # R2 -> R2 - R1: [0,-1,k-1]; R3 -> R3 + R2: [0,0,k+1]
    Uk = sp.Matrix([[1, 2, 1], [0, -1, k - 1], [0, 0, k + 1]])
    assert sp.simplify(Mk.det() - Uk.det()) == 0
    assert Mk.subs(k, -1).rank() == 2 and all(Mk.subs(k, v).rank() == 3 for v in [0, 1, 2])
    cm = comb([b1, b2], wk.subs(k, -1))
    assert cm == sp.Matrix([-3, 2])
    R['e31_b1'], R['e31_b2'], R['e31_w'] = vec(*b1), vec(*b2), vec(*wk)
    R['e31_U'] = aug(Uk[:, :2], Uk[:, 2])

    # 03.F.1 stile esame: W_k = {x in R^4 : x1 + x2 = k x3 - k^2 + k, x4 = 2 x2} sottospazio sse termine noto 0
    # termine noto: k(1-k) = 0 <=> k in {0,1}
    for kv in (0, 1):
        assert kv * (1 - kv) == 0
    W = sp.Matrix([[1, 1, -1, 0], [0, -2, 0, 1]])  # caso k = 1: x1 + x2 - x3 = 0, x4 - 2x2 = 0
    f1 = sp.Matrix([-1, 1, 0, 2]); f2 = sp.Matrix([1, 0, 1, 0])
    check_solution_set(W, sp.zeros(2, 1), sp.zeros(4, 1), [f1, f2])
    z = sp.Matrix([1, 2, 3, 4])
    assert W * z == sp.zeros(2, 1)
    assert z == 2 * f1 + 3 * f2
    R['eF_f1'], R['eF_f2'], R['eF_z'] = vec(*f1), vec(*f2), vec(*z)

    # crocetta: AB invertibile?
    C = sp.Matrix([[1, 2], [2, 4]]); Dm = sp.Matrix([[1, 0], [0, 3]])
    assert (C * Dm).rank() == 1
    R['mc_C'], R['mc_D'] = L(C), L(Dm)
    return R
