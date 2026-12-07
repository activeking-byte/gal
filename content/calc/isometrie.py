"""Tappa 15: isometrie, orientazione, complemento ortogonale, prodotto vettoriale."""
import sympy as sp
from util import L, aug, vec, check_solution_set


def cross(u, v):
    c = u.cross(v)
    # formula con il determinante simbolico (sviluppo sulla prima riga)
    i = sp.Matrix([[u[1], u[2]], [v[1], v[2]]]).det()
    j = -sp.Matrix([[u[0], u[2]], [v[0], v[2]]]).det()
    k = sp.Matrix([[u[0], u[1]], [v[0], v[1]]]).det()
    assert c == sp.Matrix([i, j, k])
    return c


def perp_basis(rows):
    """Base di W^perp = ker della matrice con le righe date."""
    A = sp.Matrix(rows)
    ns = A.nullspace()
    out = []
    for n in ns:
        n = n * sp.ilcm(*[sp.fraction(e)[1] for e in n])
        out.append(n)
    return A, out


def calc():
    R = {}
    t = sp.symbols('theta', real=True)

    # Capire: rotazione e riflessione
    Rot = sp.Matrix([[sp.cos(t), -sp.sin(t)], [sp.sin(t), sp.cos(t)]])
    assert sp.simplify(Rot.T * Rot - sp.eye(2)) == sp.zeros(2)
    assert sp.simplify(Rot.det()) == 1
    Ref = sp.Matrix([[-1, 0], [0, 1]])
    assert Ref.T * Ref == sp.eye(2) and Ref.det() == -1
    R['c_rot'], R['c_ref'] = L(Rot), L(Ref)
    # scambio degli assi x,y in R^3: det -1
    S = sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 1]])
    assert S.det() == -1
    R['c_S'] = L(S)
    # riflessione rispetto alla retta y=x
    Rf = sp.Matrix([[0, 1], [1, 0]])
    assert Rf.T * Rf == sp.eye(2) and Rf.det() == -1
    R['c_Rf'] = L(Rf)
    # esempio di matrice con det 1 non ortogonale
    N = sp.Matrix([[1, 1], [0, 1]])
    assert N.det() == 1 and N.T * N != sp.eye(2)
    R['c_N'], R['c_NTN'] = L(N), L(N.T * N)
    # W = span{(1,0,0),(0,1,0)}: W^perp = asse z
    assert sp.Matrix([[1, 0, 0], [0, 1, 0]]).nullspace()[0].T == sp.Matrix([[0, 0, 1]])

    # Vedere 1: retta per P0 ortogonale al piano W = span{w1,w2}
    w1, w2 = sp.Matrix([1, 2, 0]), sp.Matrix([0, 1, 3])
    P0 = sp.Matrix([2, 1, -1])
    A, (n,) = perp_basis([list(w1), list(w2)])
    n = n * (1 if n[2] > 0 else -1)
    assert list(n) == [6, -3, 1]
    assert A * n == sp.zeros(2, 1)
    assert A.rank() == 2
    c = cross(w1, w2)
    assert c == n
    d1 = A * P0
    assert list(d1) == [4, -2]
    check_solution_set(A, d1, P0, [n])
    area = sp.sqrt(c.dot(c)) / 2
    assert c.dot(c) == 46 and area == sp.sqrt(46) / 2
    R['v_w1'], R['v_w2'], R['v_P0'], R['v_n'] = vec(*w1), vec(*w2), vec(*P0), vec(*n)
    R['v_A'] = L(A)
    R['v_Ab'] = aug(A, sp.zeros(2, 1)).replace('c|c', 'c|c')
    R['v_d1'] = vec(*d1)
    R['v_det'] = r'\begin{vmatrix}\vv i&\vv j&\vv k\\ 1&2&0\\ 0&1&3\end{vmatrix}'
    R['v_det1'] = r'\begin{vmatrix}2&0\\1&3\end{vmatrix}\vv i-\begin{vmatrix}1&0\\0&3\end{vmatrix}\vv j+\begin{vmatrix}1&2\\0&1\end{vmatrix}\vv k'
    assert (2 * 3 - 0 * 1, 1 * 3 - 0 * 0, 1 * 1 - 2 * 0) == (6, 3, 1)
    R['v_cartx'] = r'\begin{cases}x+2y=4\\ y+3z=-2\end{cases}'
    R['v_norm2'] = '36+9+1=46'
    R['v_area'] = sp.latex(area)

    # Vedere 2 (tocca a te): W^perp in R^4
    u1, u2 = sp.Matrix([1, 0, 1, 0]), sp.Matrix([0, 1, 1, 1])
    A4 = sp.Matrix.hstack(u1, u2).T
    b1, b2 = sp.Matrix([-1, -1, 1, 0]), sp.Matrix([0, -1, 0, 1])
    check_solution_set(A4, sp.zeros(2, 1), sp.zeros(4, 1), [b1, b2])
    for b in (b1, b2):
        assert u1.dot(b) == 0 and u2.dot(b) == 0
    assert 4 - 2 == 2
    R['v2_u1'], R['v2_u2'], R['v2_A'] = vec(*u1), vec(*u2), L(A4)
    R['v2_b1'], R['v2_b2'] = vec(*b1), vec(*b2)

    # Esercizio 15.0.1: matrice ortogonale 2x2 con det -1
    Q0 = sp.Matrix([[5, 12], [12, -5]]) / 13
    assert Q0.T * Q0 == sp.eye(2) and Q0.det() == -1
    R['e01_Q'] = L(Q0)
    R['e01_QTQ'] = L(Q0.T * Q0)

    # 15.1.1 parametro a
    a = sp.Rational(-4, 5)
    Q1 = sp.Matrix([[sp.Rational(3, 5), sp.Rational(4, 5)], [a, sp.Rational(3, 5)]])
    assert Q1.T * Q1 == sp.eye(2) and Q1.det() == 1
    x = sp.symbols('x')
    Qx = sp.Matrix([[sp.Rational(3, 5), sp.Rational(4, 5)], [x, sp.Rational(3, 5)]])
    assert sp.solve(sp.expand((Qx.T * Qx)[0, 1]), x) == [a]
    assert sp.solve(sp.expand((Qx.T * Qx)[0, 0] - 1), x) == [-sp.Rational(4, 5), sp.Rational(4, 5)]
    R['e11_Q'], R['e11_Q1'] = L(Qx.subs(x, sp.Symbol('a'))), L(Q1)

    # Matrice 3x3 ortogonale per 15.1.2 e F
    Q = sp.Matrix([[1, 2, 2], [2, 1, -2], [2, -2, 1]]) / 3
    assert Q.T * Q == sp.eye(3) and Q.det() == -1
    v = sp.Matrix([3, 0, 4])
    Qv = Q * v
    assert Qv == sp.Matrix([sp.Rational(11, 3), sp.Rational(-2, 3), sp.Rational(10, 3)])
    assert v.dot(v) == 25 and Qv.dot(Qv) == 25
    R['e12_Q'], R['e12_v'], R['e12_Qv'] = L(Q), vec(*v), L(Qv)
    R['e12_nQv'] = r'\frac{121+4+100}{9}=25'
    assert sp.Rational(121 + 4 + 100, 9) == 25

    # 15.1.3 W = ker(A): W^perp = Row(A)
    C = sp.Matrix([[1, -2, 1], [0, 1, -1]])
    kw = C.nullspace()
    assert len(kw) == 1 and kw[0] * 1 == sp.Matrix([1, 1, 1])
    assert 3 - C.rank() == 1 and C.rank() == 2
    for r_ in range(2):
        assert C.row(r_).dot(kw[0]) == 0
    R['e13_C'] = L(C)

    # 15.2.1 area del triangolo, piano per tre punti con il prodotto vettoriale
    Pa, Pb, Pc = sp.Matrix([1, 0, 0]), sp.Matrix([2, -1, 2]), sp.Matrix([3, 0, 1])
    ab, ac = Pb - Pa, Pc - Pa
    cr = cross(ab, ac)
    assert cr == sp.Matrix([-1, 3, 2]) and cr.dot(cr) == 14
    ar = sp.sqrt(14) / 2
    assert sp.Rational(14, 4) ** 1 == sp.Rational(7, 2) and ar ** 2 == sp.Rational(7, 2)
    nn = -cr
    dd = nn.dot(Pa)
    assert dd == 1 and nn.dot(Pb) == 1 and nn.dot(Pc) == 1
    R['e21_A'], R['e21_B'], R['e21_C'] = vec(*Pa), vec(*Pb), vec(*Pc)
    R['e21_ab'], R['e21_ac'], R['e21_cr'] = vec(*ab), vec(*ac), vec(*cr)
    R['e21_ar'] = sp.latex(ar)

    # 15.2.2 intersezione di due piani
    n1, n2 = sp.Matrix([1, 2, -1]), sp.Matrix([2, -1, 1])
    dv = cross(n1, n2)
    assert dv == sp.Matrix([1, -3, -5]) and dv.dot(n1) == 0 and dv.dot(n2) == 0
    p0 = sp.Matrix([1, 1, 0])
    assert n1.dot(p0) == 3 and n2.dot(p0) == 1
    M2 = sp.Matrix([[1, 2, -1], [2, -1, 1]])
    check_solution_set(M2, sp.Matrix([3, 1]), p0, [dv])
    R['e22_n1'], R['e22_n2'], R['e22_d'], R['e22_p0'] = vec(*n1), vec(*n2), vec(*dv), vec(*p0)

    # 15.3.1 autospazi via W3 = W0^perp
    S3 = sp.Matrix([[2, -1, -1], [-1, 2, -1], [-1, -1, 2]])
    assert S3 == S3.T
    ev = S3.eigenvects()
    assert sorted((e[0], e[1]) for e in ev) == [(0, 1), (3, 2)]
    k0 = S3.nullspace()
    assert len(k0) == 1 and k0[0] == sp.Matrix([1, 1, 1])
    f1, f2 = sp.Matrix([-1, 1, 0]), sp.Matrix([-1, 0, 1])
    for f in (f1, f2):
        assert S3 * f == 3 * f and f.dot(k0[0]) == 0
    assert sp.Matrix.hstack(f1, f2).rank() == 2
    R['e31_A'], R['e31_k0'], R['e31_f1'], R['e31_f2'] = L(S3), vec(1, 1, 1), vec(*f1), vec(*f2)
    R['e31_pc'] = r'-\lambda(\lambda-3)^2'
    lam = sp.symbols('lambda')
    assert sp.factor((S3 - lam * sp.eye(3)).det()) == -lam * (lam - 3) ** 2

    # F: L_Q riflessione
    ev = Q.eigenvects()
    assert sorted((e[0], e[1]) for e in ev) == [(-1, 1), (1, 2)]
    m1 = sp.Matrix([-1, 1, 1])
    assert Q * m1 == -m1
    g1, g2 = sp.Matrix([1, 1, 0]), sp.Matrix([1, 0, 1])
    assert Q * g1 == g1 and Q * g2 == g2
    for g in (g1, g2):
        assert g.dot(m1) == 0
    assert sp.Matrix.hstack(g1, g2).rank() == 2
    h2 = g2 - (g2.dot(g1) / g1.dot(g1)) * g1
    assert h2 == sp.Matrix([sp.Rational(1, 2), sp.Rational(-1, 2), 1])
    hh = sp.Matrix([1, -1, 2])
    assert hh.dot(g1) == 0 and hh.dot(m1) == 0 and Q * hh == hh
    cg = cross(g1, g2)
    assert cg == sp.Matrix([1, -1, -1]) and cg == -m1 and cg.dot(cg) == 3
    R['eF_Q'], R['eF_m1'], R['eF_g1'], R['eF_g2'], R['eF_h2'] = L(Q), vec(*m1), vec(*g1), vec(*g2), vec(*h2)
    R['eF_hh'], R['eF_cg'] = vec(*hh), vec(*cg)
    R['eF_G'] = L(sp.Matrix.hstack(m1, g1, g2))
    # R: proiezione di v su W_{-1}
    pr = (v.dot(m1) / m1.dot(m1)) * m1
    assert v.dot(m1) == 1 and m1.dot(m1) == 3
    assert pr == sp.Matrix([sp.Rational(-1, 3), sp.Rational(1, 3), sp.Rational(1, 3)])
    assert v - 2 * pr == Qv
    R['eR_pr'], R['eR_v'] = L(pr), vec(*v)

    # Crocette
    assert sp.Matrix([[0, 1, 0]]).cross(sp.Matrix([[1, 0, 0]])) == sp.Matrix([[0, 0, -1]])
    R['c3_u'], R['c3_v'] = vec(0, 1, 0), vec(1, 0, 0)
    return R
