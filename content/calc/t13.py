"""Tappa 13: proiezione ortogonale, Gram-Schmidt, matrici ortogonali, teorema spettrale."""
import sympy as sp
from util import L, vec


def ip(a, b):
    return (sp.Matrix(a).T * sp.Matrix(b))[0]


def gs(vs):
    """Gram-Schmidt; i w_i nulli vengono scartati dal sistema ortogonale ma restituiti in 'tutti'."""
    tutti, buoni = [], []
    for v in vs:
        v = sp.Matrix(v)
        w = v - sum((ip(v, b) / ip(b, b) * b for b in buoni), sp.zeros(len(v), 1))
        tutti.append(w)
        if w != sp.zeros(len(v), 1):
            buoni.append(w)
    return tutti


def uv(v):
    """Vettore normalizzato come 1/sqrt(n) * (v intero)."""
    s = sp.sqrt(ip(v, v))
    return vec(*v) if s == 1 else r'\frac{1}{%s}%s' % (sp.latex(s), vec(*v))


def unit(v):
    v = sp.Matrix(v)
    return v / sp.sqrt(ip(v, v))


def diag_ort(A, basi):
    """basi: lista di (autovalore, [vettori della base dell'autospazio scelti a mano]).
    Verifica tutto e restituisce (Q, D, lista dei w di Gram-Schmidt per autovalore)."""
    A = sp.Matrix(A)
    assert A == A.T
    cols, ws, ev = [], [], []
    for lam, vs in basi:
        vs = [sp.Matrix(v) for v in vs]
        for v in vs:
            assert A * v == lam * v and v != sp.zeros(len(v), 1)
        assert sp.Matrix.hstack(*vs).rank() == len(vs)
        w = gs(vs)
        assert all(x != sp.zeros(len(x), 1) for x in w)
        ws.append(w)
        cols += [unit(x) for x in w]
        ev += [lam] * len(vs)
    n = A.rows
    assert len(cols) == n
    Q = sp.Matrix.hstack(*cols)
    D = sp.diag(*ev)
    assert sp.simplify(Q.T * Q - sp.eye(n)) == sp.zeros(n, n)
    assert sp.simplify(Q.T * A * Q - D) == sp.zeros(n, n)
    assert sp.simplify(Q * D * Q.T - A) == sp.zeros(n, n)
    # i molteplicita corrispondono a quelle algebriche
    ma = A.charpoly().all_roots() if False else sorted(sp.roots(A.charpoly().as_expr(), multiple=True))
    assert ma == sorted(ev)
    return Q, D, ws


def calc():
    R = {}

    # ---- Capire: proiezione ortogonale su W = span{w1,w2}
    w1, w2, v = sp.Matrix([1, 1, 0]), sp.Matrix([1, -1, 2]), sp.Matrix([2, 0, 4])
    assert ip(w1, w2) == 0
    c1, c2 = ip(v, w1) / ip(w1, w1), ip(v, w2) / ip(w2, w2)
    v0 = c1 * w1 + c2 * w2
    assert (c1, c2) == (1, sp.Rational(5, 3))
    assert v0 == sp.Matrix([sp.Rational(8, 3), -sp.Rational(2, 3), sp.Rational(10, 3)])
    r = v - v0
    assert ip(r, w1) == 0 and ip(r, w2) == 0
    R['p_w1'], R['p_w2'], R['p_v'], R['p_v0'], R['p_r'] = vec(*w1), vec(*w2), vec(*v), vec(*v0), vec(*r)

    # ---- Capire: Gram-Schmidt su un sistema dipendente (v3 = 2 v1 + v2)
    a1, a2, a3 = sp.Matrix([1, 2, 0]), sp.Matrix([2, 1, 1]), sp.Matrix([4, 5, 1])
    assert a3 == 2 * a1 + a2
    g = gs([a1, a2, a3])
    assert g[0] == a1 and g[1] == sp.Matrix([sp.Rational(6, 5), -sp.Rational(3, 5), 1])
    assert g[2] == sp.zeros(3, 1)
    assert ip(a2, a1) == 4 and ip(a1, a1) == 5 and ip(g[1], g[1]) == sp.Rational(14, 5)
    R['d_a1'], R['d_a2'], R['d_a3'], R['d_w2'] = vec(*a1), vec(*a2), vec(*a3), vec(*g[1])

    # ---- Capire: matrice ortogonale 2x2
    Q0 = sp.Matrix([[sp.Rational(3, 5), -sp.Rational(4, 5)], [sp.Rational(4, 5), sp.Rational(3, 5)]])
    assert Q0.T * Q0 == sp.eye(2) and Q0.inv() == Q0.T
    R['o_Q'], R['o_Qt'] = L(Q0), L(Q0.T)
    # perche serve la simmetria: B non simmetrica, autovettori non ortogonali
    B = sp.Matrix([[2, 1], [0, 3]])
    bv, bw = sp.Matrix([1, 0]), sp.Matrix([1, 1])
    assert B * bv == 2 * bv and B * bw == 3 * bw and ip(bv, bw) == 1 and B != B.T
    R['s_B'] = L(B)
    S0 = sp.Matrix([[2, 1], [1, 2]])
    assert S0 * sp.Matrix([1, 1]) == 3 * sp.Matrix([1, 1]) and S0 * sp.Matrix([1, -1]) == sp.Matrix([1, -1])
    R['s_S'] = L(S0)

    # ---- Vedere 1: A = nn^T - 2I, n = (1,2,2): autovalori 7, -2 (doppio)
    n = sp.Matrix([1, 2, 2])
    A = n * n.T - 2 * sp.eye(3)
    assert A == sp.Matrix([[-1, 2, 2], [2, 2, 4], [2, 4, 2]]) and A == A.T
    lam = sp.Symbol('lambda')
    cp = sp.factor((A - lam * sp.eye(3)).det())
    assert sp.expand((lam - 7) * (lam + 2) ** 2 - (lam * sp.eye(3) - A).det()) == 0
    assert sp.expand((A - lam * sp.eye(3)).det() + (lam - 7) * (lam + 2) ** 2) == 0
    p1, p2 = sp.Matrix([-2, 1, 0]), sp.Matrix([-2, 0, 1])
    assert (A + 2 * sp.eye(3)).rank() == 1 and ip(n, p1) == 0 and ip(n, p2) == 0
    assert ip(p1, p2) == 4
    Q, D, ws = diag_ort(A, [(-2, [p1, p2]), (7, [n])])
    assert ws[0][1] == sp.Matrix([-sp.Rational(2, 5), -sp.Rational(4, 5), 1])
    q2 = sp.Matrix([-2, -4, 5])
    assert ws[0][1] == q2 / 5 and ip(q2, q2) == 45
    R['v_A'] = L(A)
    R['v_n'], R['v_p1'], R['v_p2'] = vec(*n), vec(*p1), vec(*p2)
    R['v_w2'], R['v_w2s'] = vec(*ws[0][1]), vec(*q2)
    R['v_u1'], R['v_u2'], R['v_u3'] = uv(p1), uv(q2), uv(n)
    R['v_Q'], R['v_D'], R['v_Qt'] = L(Q), L(D), L(Q.T)
    R['v_QtQ'] = L(sp.simplify(Q.T * Q))
    R['v_QtAQ'] = L(sp.simplify(Q.T * A * Q))

    # ---- Vedere 2 (tocca a te): A_a con parametro, simmetrica iff a = 2
    a = sp.Symbol('a')
    Aa = sp.Matrix([[2, 1, a], [1, 2, 2], [2, 2, 5]])
    assert sp.solve(Aa[0, 2] - Aa[2, 0], a) == [2]
    A2 = Aa.subs(a, 2)
    t_n = sp.Matrix([1, 1, 2])
    assert A2 == sp.eye(3) + t_n * t_n.T
    assert sp.expand((A2 - lam * sp.eye(3)).det() + (lam - 1) ** 2 * (lam - 7)) == 0
    t1, t2 = sp.Matrix([-1, 1, 0]), sp.Matrix([-2, 0, 1])
    assert (A2 - sp.eye(3)).rank() == 1 and ip(t_n, t1) == 0 and ip(t_n, t2) == 0 and ip(t1, t2) == 2
    Qt, Dt, wt = diag_ort(A2, [(1, [t1, t2]), (7, [t_n])])
    assert wt[0][1] == sp.Matrix([-1, -1, 1]) and ip(wt[0][1], wt[0][1]) == 3
    R['t_A'], R['t_A2'] = L(Aa), L(A2)
    R['t_n'], R['t_v1'], R['t_v2'], R['t_w2'] = vec(*t_n), vec(*t1), vec(*t2), vec(*wt[0][1])
    R['t_u1'], R['t_u2'], R['t_u3'] = uv(t1), uv(wt[0][1]), uv(t_n)
    R['t_Q'], R['t_D'] = L(Qt), L(Dt)

    # ---- 13.0.1 proiezione su W = span{(1,0,1),(1,2,-1)}
    e1, e2, ev = sp.Matrix([1, 0, 1]), sp.Matrix([1, 2, -1]), sp.Matrix([1, 1, 4])
    assert ip(e1, e2) == 0
    k1, k2 = ip(ev, e1) / ip(e1, e1), ip(ev, e2) / ip(e2, e2)
    assert (k1, k2) == (sp.Rational(5, 2), -sp.Rational(1, 6))
    e0 = k1 * e1 + k2 * e2
    assert e0 == sp.Matrix([sp.Rational(7, 3), -sp.Rational(1, 3), sp.Rational(8, 3)])
    er = ev - e0
    assert ip(er, e1) == 0 and ip(er, e2) == 0
    R['e01_w1'], R['e01_w2'], R['e01_v'], R['e01_v0'], R['e01_r'] = vec(*e1), vec(*e2), vec(*ev), vec(*e0), vec(*er)

    # ---- 13.1.1 Gram-Schmidt su due vettori
    f1, f2 = sp.Matrix([1, 1, 0]), sp.Matrix([2, 0, 1])
    fg = gs([f1, f2])
    assert fg[1] == sp.Matrix([1, -1, 1]) and ip(fg[1], fg[1]) == 3 and ip(fg[0], fg[1]) == 0
    R['e11_v1'], R['e11_v2'], R['e11_w2'] = vec(*f1), vec(*f2), vec(*fg[1])
    R['e11_u1'], R['e11_u2'] = uv(f1), uv(fg[1])

    # ---- 13.1.2 sistema dipendente
    h1, h2, h3 = sp.Matrix([1, 1, 1]), sp.Matrix([1, 0, 2]), sp.Matrix([2, 1, 3])
    assert h3 == h1 + h2
    hg = gs([h1, h2, h3])
    assert hg[1] == sp.Matrix([0, -1, 1]) and hg[2] == sp.zeros(3, 1)
    assert sp.Matrix.hstack(h1, h2, h3).rank() == 2
    R['e12_v1'], R['e12_v2'], R['e12_v3'], R['e12_w2'] = vec(*h1), vec(*h2), vec(*h3), vec(*hg[1])

    # ---- 13.1.3 matrice ortogonale con parametro
    b = sp.Symbol('b', positive=True)
    Qb = sp.Matrix([[b, 2 * b], [-2 * b, b]])
    sol = sp.solve(sp.Eq(b ** 2, sp.Rational(1, 5)), b)
    assert sol == [sp.sqrt(5) / 5]
    Qn = Qb.subs(b, sol[0])
    assert sp.simplify(Qn.T * Qn) == sp.eye(2)
    assert sp.simplify((Qb.T * Qb)[0, 0]) == 5 * b ** 2 and (Qb.T * Qb)[0, 1] == 0
    R['e13_Q'], R['e13_Qn'] = L(Qb), L(Qn)
    R['e13_Qi'] = L(Qn.T)

    # ---- 13.2.1 simmetria con parametro, poi diagonalizzazione
    k = sp.Symbol('k')
    Ak = sp.Matrix([[1, k ** 2, 0], [3 * k - 2, 1, 0], [0, 0, 2]])
    assert sorted(sp.solve(Ak[0, 1] - Ak[1, 0], k)) == [1, 2]
    A21 = Ak.subs(k, 1)
    assert A21 == sp.Matrix([[1, 1, 0], [1, 1, 0], [0, 0, 2]])
    Q21, D21, _ = diag_ort(A21, [(0, [[1, -1, 0]]), (2, [[1, 1, 0], [0, 0, 1]])])
    A22 = Ak.subs(k, 2)
    assert A22 == A22.T and A22 == sp.Matrix([[1, 4, 0], [4, 1, 0], [0, 0, 2]])
    R['e21_A'], R['e21_A1'] = L(Ak), L(A21)
    R['e21_Q'], R['e21_D'] = L(Q21), L(D21)

    # ---- 13.2.2 autovalori distinti
    A3 = sp.Matrix([[2, 2, 0], [2, 5, 0], [0, 0, 3]])
    assert sp.expand((A3 - lam * sp.eye(3)).det() - (3 - lam) * (lam - 1) * (lam - 6)) == 0
    Q3, D3, _ = diag_ort(A3, [(1, [[2, -1, 0]]), (3, [[0, 0, 1]]), (6, [[1, 2, 0]])])
    assert ip([2, -1, 0], [1, 2, 0]) == 0
    R['e22_A'], R['e22_Q'], R['e22_D'] = L(A3), L(Q3), L(D3)

    # ---- 13.3.1 A = nn^T con n = (2,1,-2)
    m = sp.Matrix([2, 1, -2])
    A4 = m * m.T
    assert A4 == sp.Matrix([[4, 2, -4], [2, 1, -2], [-4, -2, 4]]) and A4.rank() == 1
    g1, g2 = sp.Matrix([-1, 2, 0]), sp.Matrix([1, 0, 1])
    assert A4 * g1 == sp.zeros(3, 1) and A4 * g2 == sp.zeros(3, 1) and ip(g1, g2) == -1
    Q4, D4, w4 = diag_ort(A4, [(0, [g1, g2]), (9, [m])])
    assert w4[0][1] == sp.Matrix([4, 2, 5]) / 5 and ip(sp.Matrix([4, 2, 5]), sp.Matrix([4, 2, 5])) == 45
    R['e31_A'], R['e31_m'] = L(A4), vec(*m)
    R['e31_g1'], R['e31_g2'], R['e31_w2'] = vec(*g1), vec(*g2), vec(4, 2, 5)
    R['e31_u1'], R['e31_u2'], R['e31_u3'] = uv(g1), uv(sp.Matrix([4, 2, 5])), uv(m)
    R['e31_Q'], R['e31_D'] = L(Q4), L(D4)

    # ---- 13.F.1 problema finale
    x = sp.Symbol('x')
    Ax = sp.Matrix([[3, 1, 2 * x + 1], [1, 3, -1], [-1, x, 3]])
    d1, d2 = Ax[0, 2] - Ax[2, 0], Ax[1, 2] - Ax[2, 1]
    assert sp.solve(d1, x) == [-1] and sp.solve(d2, x) == [-1]
    AF = Ax.subs(x, -1)
    assert AF == sp.Matrix([[3, 1, -1], [1, 3, -1], [-1, -1, 3]])
    assert AF == 2 * sp.eye(3) + sp.Matrix([1, 1, -1]) * sp.Matrix([1, 1, -1]).T
    assert sp.expand((AF - lam * sp.eye(3)).det() + (lam - 2) ** 2 * (lam - 5)) == 0
    f1_, f2_, f3_ = sp.Matrix([1, -1, 0]), sp.Matrix([1, 0, 1]), sp.Matrix([1, 1, -1])
    assert ip(f1_, f2_) == 1
    QF, DF, wF = diag_ort(AF, [(2, [f1_, f2_]), (5, [f3_])])
    assert wF[0][1] == sp.Matrix([sp.Rational(1, 2), sp.Rational(1, 2), 1])
    assert AF.det() == 20
    R['eF_Ax'], R['eF_A'] = L(Ax), L(AF)
    R['eF_v1'], R['eF_v2'], R['eF_v3'] = vec(*f1_), vec(*f2_), vec(*f3_)
    R['eF_w2'] = vec(1, 1, 2)
    R['eF_u1'], R['eF_u2'], R['eF_u3'] = uv(f1_), uv(sp.Matrix([1, 1, 2])), uv(f3_)
    R['eF_Q'], R['eF_D'] = L(QF), L(DF)
    assert sp.simplify(QF * DF * QF.T - AF) == sp.zeros(3, 3)

    # ---- 13.R.1 ripasso (tappa 11)
    Br = sp.Matrix([[1, 1], [0, 2]])
    assert Br.eigenvals() == {1: 1, 2: 1} and Br != Br.T
    assert Br * sp.Matrix([1, 0]) == sp.Matrix([1, 0]) and Br * sp.Matrix([1, 1]) == 2 * sp.Matrix([1, 1])
    assert ip([1, 0], [1, 1]) == 1
    R['eR_B'] = L(Br)

    # ---- crocette ed esempi
    Qa = sp.Matrix([[sp.Rational(5, 13), -sp.Rational(12, 13)], [sp.Rational(12, 13), sp.Rational(5, 13)]])
    assert Qa.T * Qa == sp.eye(2)
    Qe = sp.diag(Qa, 1)
    assert Qe.T * Qe == sp.eye(3) and Qe != Qe.T
    R['x_Q'] = L(Qe)
    Bc = sp.Matrix([[2, 1], [0, 3]])
    assert Bc.eigenvals() == {2: 1, 3: 1}
    P = sp.Matrix([[2, 1, 1], [1, 2, 1], [1, 1, 2]])
    q1, q2 = sp.Matrix([1, -1, 0]), sp.Matrix([1, 0, -1])
    assert P * q1 == q1 and P * q2 == q2 and ip(q1, q2) == 1 and P == P.T
    qw = gs([q1, q2])[1]
    assert qw == sp.Matrix([sp.Rational(1, 2), sp.Rational(1, 2), -1]) and P * qw == qw
    R['x_P'], R['x_q1'], R['x_q2'], R['x_qw'] = L(P), vec(*q1), vec(*q2), vec(1, 1, -2)
    assert P * sp.Matrix([1, 1, 1]) == 4 * sp.Matrix([1, 1, 1])
    # crocetta: matrice ortogonale tra quattro
    M1 = sp.Matrix([[1, 1], [1, -1]])
    M2 = sp.Matrix([[0, 1], [1, 0]])
    M3 = sp.Matrix([[1, 0], [0, 2]])
    M4 = sp.Matrix([[1, 1], [0, 1]])
    assert M2.T * M2 == sp.eye(2)
    assert all(M.T * M != sp.eye(2) for M in (M1, M3, M4))
    return R
