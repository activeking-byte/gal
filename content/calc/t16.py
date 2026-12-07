"""Tappa 16: coniche e quadriche, centro, forma canonica, classificazione."""
import sympy as sp
from util import L, vec

x, y, z = sp.symbols('x y z')
h = sp.Rational(1, 2)


def pol(A, b, c, vars_):
    X = sp.Matrix(vars_)
    return sp.expand((X.T * A * X)[0] + 2 * (X.T * b)[0] + c)


def P(A, b, c, X):
    X = sp.Matrix(X)
    return (X.T * A * X)[0] + 2 * (X.T * b)[0] + c


def centro(A, b):
    assert A.det() != 0
    return -A.inv() * b


def ctilde(A, b, c, x0):
    """c~ = c - <x0,A x0>; con Ax0=-b vale anche c + <b,x0> = p(x0)."""
    assert A * x0 == -b
    v = c - (x0.T * A * x0)[0]
    assert v == c + (b.T * x0)[0] == P(A, b, c, x0)
    return v


def lt(e):
    return sp.latex(sp.nsimplify(e))


def calc():
    R = {}

    # ---------- Capire ----------
    # sfera x^2+y^2+z^2+2(x-z)-2=0
    A, b, c = sp.eye(3), sp.Matrix([1, 0, -1]), -2
    assert pol(A, b, c, [x, y, z]) == sp.expand(x**2 + y**2 + z**2 + 2 * (x - z) - 2)
    x0 = centro(A, b)
    assert list(x0) == [-1, 0, 1]
    ct = ctilde(A, b, c, x0)
    assert ct == -4 and sp.sqrt(-ct) == 2
    R['c_sf_b'], R['c_sf_x0'], R['c_sf_ct'] = vec(*b), vec(*x0), lt(ct)

    # xy = 1
    A = sp.Matrix([[0, h], [h, 0]])
    assert pol(A, sp.zeros(2, 1), -1, [x, y]) == x * y - 1
    s2 = sp.sqrt(2)
    Q = sp.Matrix([[1 / s2, 1 / s2], [-1 / s2, 1 / s2]])
    D = sp.diag(-h, h)
    assert sp.simplify(Q.T * Q) == sp.eye(2) and sp.simplify(Q.T * A * Q) == D
    z1, z2 = sp.symbols('z1 z2')
    sub = Q * sp.Matrix([z1, z2])
    assert sp.simplify(sub[0] * sub[1] - 1 - (z2**2 / 2 - z1**2 / 2 - 1)) == 0
    R['c_xy_A'], R['c_xy_Q'] = L(A), L(Q)
    R['c_xy_ev'] = r'-\tfrac12,\ \tfrac12'

    # centri: tre esempi
    ex_a = (sp.eye(2), sp.Matrix([1, 0]), 0)        # x^2+y^2+2x
    assert A.shape == (2, 2)
    R['c_e1_x0'] = vec(*centro(ex_a[0], ex_a[1]))
    assert list(centro(*ex_a[:2])) == [-1, 0]
    A2 = sp.Matrix([[1, -1], [-1, 1]])
    b2 = sp.Matrix([0, -1])          # x^2+y^2-2xy-2y-1
    assert pol(A2, b2, -1, [x, y]) == sp.expand(x**2 + y**2 - 2 * x * y - 2 * y - 1)
    assert sp.Matrix.hstack(A2, -b2).rank() == 2 and A2.rank() == 1   # nessun centro
    b3 = sp.Matrix([1, -1])          # x^2+y^2-2xy+2x-2y-3
    assert pol(A2, b3, -3, [x, y]) == sp.expand(x**2 + y**2 - 2 * x * y + 2 * x - 2 * y - 3)
    assert sp.Matrix.hstack(A2, -b3).rank() == 1                       # retta di centri x-y=-1
    assert sp.expand((x - y + 1)**2 - 4) == pol(A2, b3, -3, [x, y])
    R['c_e2_b'], R['c_e3_b'] = vec(*b2), vec(*b3)
    R['c_A2'] = L(A2)

    # vertice e asse della parabola (x-y)^2+x+2y=0
    Ap = sp.Matrix([[1, -1], [-1, 1]]); bp = sp.Matrix([h, 1])
    assert pol(Ap, bp, 0, [x, y]) == sp.expand((x - y)**2 + x + 2 * y)
    u1 = sp.Matrix([1, -1]) / s2          # lambda=2
    u2 = sp.Matrix([1, 1]) / s2           # nucleo
    assert Ap * u1 == 2 * u1 and Ap * u2 == sp.zeros(2, 1)
    assert (bp.T * u2)[0] != 0            # non a centro
    asse = sp.simplify((u1.T * sp.Matrix([x, y]))[0] + (u1.T * bp)[0] / 2)
    assert sp.simplify(asse * s2 - (x - y - sp.Rational(1, 4))) == 0
    sol = sp.solve([x - y - sp.Rational(1, 4), pol(Ap, bp, 0, [x, y])], [x, y], dict=True)[0]
    assert sol[x] == sp.Rational(7, 48) and sol[y] == -sp.Rational(5, 48)
    R['c_par_A'], R['c_par_b'] = L(Ap), vec(*bp)
    R['c_par_V'] = vec(sol[x], sol[y])

    # ellissoide 57x^2+43y^2+48xy+50z^2=900
    Ae = sp.Matrix([[57, 24, 0], [24, 43, 0], [0, 0, 50]])
    assert pol(Ae, sp.zeros(3, 1), -900, [x, y, z]) == sp.expand(57 * x**2 + 43 * y**2 + 48 * x * y + 50 * z**2 - 900)
    ev = Ae.eigenvals()
    assert ev == {25: 1, 50: 1, 75: 1}
    sa = [sp.sqrt(sp.Rational(900, l)) for l in (25, 50, 75)]
    assert sa == [6, 3 * s2, 2 * sp.sqrt(3)]
    R['c_el_A'] = L(Ae)

    # ---------- Vedere 1: 2x^2+2xy+2y^2-2x+2y-4=0 ----------
    A = sp.Matrix([[2, 1], [1, 2]]); b = sp.Matrix([-1, 1]); c = -4
    assert pol(A, b, c, [x, y]) == sp.expand(2 * x**2 + 2 * x * y + 2 * y**2 - 2 * x + 2 * y - 4)
    x0 = centro(A, b)
    assert list(x0) == [1, -1]
    ct = ctilde(A, b, c, x0)
    assert ct == -6
    Q = sp.Matrix([[1 / s2, 1 / s2], [-1 / s2, 1 / s2]])
    assert sp.simplify(Q.T * Q) == sp.eye(2) and sp.simplify(Q.T * A * Q) == sp.diag(1, 3)
    assert A.eigenvals() == {1: 1, 3: 1}
    R['v_A'], R['v_b'], R['v_Ainv'] = L(A), vec(*b), L(A.inv())
    R['v_x0'], R['v_ct'], R['v_Q'] = vec(*x0), lt(ct), L(Q)
    R['v_sa1'], R['v_sa2'] = r'\sqrt6', r'\sqrt2'
    assert sp.sqrt(6) == sp.sqrt(-ct / 1) and sp.sqrt(2) == sp.sqrt(-ct / 3)
    R['v_k2'] = lt(sp.Rational(3, 6))
    # controllo: il punto x0 + sqrt6 (1,-1)/sqrt2 sta sulla conica
    pt = x0 + sp.sqrt(6) * Q[:, 0]
    assert sp.simplify(P(A, b, c, pt)) == 0
    pt2 = x0 + sp.sqrt(2) * Q[:, 1]
    assert sp.simplify(P(A, b, c, pt2)) == 0
    R['v_pt'] = vec(*pt.applyfunc(sp.simplify))

    # ---------- Vedere 2: x^2-2y^2+z^2+2x=0 ----------
    A = sp.diag(1, -2, 1); b = sp.Matrix([1, 0, 0]); c = 0
    assert pol(A, b, c, [x, y, z]) == sp.expand(x**2 - 2 * y**2 + z**2 + 2 * x)
    x0 = centro(A, b)
    assert list(x0) == [-1, 0, 0]
    ct = ctilde(A, b, c, x0)
    assert ct == -1
    R['v2_A'], R['v2_b'], R['v2_Ainv'] = L(A), vec(*b), L(A.inv())
    R['v2_x0'], R['v2_ct'] = vec(*x0), lt(ct)

    # ---------- Esercizi ----------
    # 16.0.1
    A = sp.Matrix([[3, -1], [-1, 1]]); b = sp.Matrix([2, -3]); c = 5
    assert pol(A, b, c, [x, y]) == sp.expand(3 * x**2 - 2 * x * y + y**2 + 4 * x - 6 * y + 5)
    R['e01_A'], R['e01_b'] = L(A), vec(*b)

    # 16.1.1: 2x^2+2xy+3y^2-8x-14y+18 = 0
    A = sp.Matrix([[2, 1], [1, 3]]); b = sp.Matrix([-4, -7]); c = 18
    assert pol(A, b, c, [x, y]) == sp.expand(2 * x**2 + 2 * x * y + 3 * y**2 - 8 * x - 14 * y + 18)
    x0 = centro(A, b)
    assert list(x0) == [1, 2]
    ct = ctilde(A, b, c, x0)
    assert ct == 0 and A.det() == 5 and A.eigenvals().keys() and all(l > 0 for l in A.eigenvals())
    R['e11_A'], R['e11_b'], R['e11_Ainv'], R['e11_x0'] = L(A), vec(*b), L(A.inv() * 5), vec(*x0)
    assert A.inv() * 5 == sp.Matrix([[3, -1], [-1, 2]])
    assert P(A, b, c, x0) == 0

    # 16.1.2: xy-2x-y-1=0
    A = sp.Matrix([[0, h], [h, 0]]); b = sp.Matrix([-1, -h]); c = -1
    assert pol(A, b, c, [x, y]) == x * y - 2 * x - y - 1
    x0 = centro(A, b)
    assert list(x0) == [1, 2]
    ct = ctilde(A, b, c, x0)
    assert ct == -3
    R['e12_A'], R['e12_b'], R['e12_x0'] = L(A), vec(*b), vec(*x0)

    # 16.1.3: x^2+4y^2-z^2-2x+8y+1=0
    A = sp.diag(1, 4, -1); b = sp.Matrix([-1, 4, 0]); c = 1
    assert pol(A, b, c, [x, y, z]) == sp.expand(x**2 + 4 * y**2 - z**2 - 2 * x + 8 * y + 1)
    x0 = centro(A, b)
    assert list(x0) == [1, -1, 0]
    ct = ctilde(A, b, c, x0)
    assert ct == -4
    R['e13_b'], R['e13_x0'] = vec(*b), vec(*x0)

    # 16.2.1: 5x^2-4xy+8y^2=36
    A = sp.Matrix([[5, -2], [-2, 8]])
    assert pol(A, sp.zeros(2, 1), -36, [x, y]) == sp.expand(5 * x**2 - 4 * x * y + 8 * y**2 - 36)
    assert A.eigenvals() == {4: 1, 9: 1}
    v4, v9 = sp.Matrix([2, 1]), sp.Matrix([1, -2])
    assert A * v4 == 4 * v4 and A * v9 == 9 * v9 and (v4.T * v9)[0] == 0
    assert sp.sqrt(sp.Rational(36, 4)) == 3 and sp.sqrt(sp.Rational(36, 9)) == 2
    R['e21_A'], R['e21_v4'], R['e21_v9'] = L(A), vec(*v4), vec(*v9)
    R['e21_char'] = r'\lambda^2-13\lambda+36=(\lambda-4)(\lambda-9)'
    assert sp.expand((sp.Symbol('l') - 4) * (sp.Symbol('l') - 9)) == sp.Symbol('l')**2 - 13 * sp.Symbol('l') + 36
    assert A.trace() == 13 and A.det() == 36

    # 16.2.2: (x+2y)^2 + x - 2y = 0
    A = sp.Matrix([[1, 2], [2, 4]]); b = sp.Matrix([h, -1])
    assert pol(A, b, 0, [x, y]) == sp.expand((x + 2 * y)**2 + x - 2 * y)
    assert A.eigenvals() == {5: 1, 0: 1}
    k = sp.Matrix([2, -1])
    assert A * k == sp.zeros(2, 1) and (b.T * k)[0] == 2
    u = sp.Matrix([1, 2]) / sp.sqrt(5)
    assert sp.simplify(A * u - 5 * u) == sp.zeros(2, 1)
    asse = sp.simplify(sp.sqrt(5) * ((u.T * sp.Matrix([x, y]))[0] + (u.T * b)[0] / 5))
    assert sp.simplify(asse - (x + 2 * y - sp.Rational(3, 10))) == 0
    sol = sp.solve([x + 2 * y - sp.Rational(3, 10), pol(A, b, 0, [x, y])], [x, y], dict=True)[0]
    assert sol[x] == sp.Rational(21, 200) and sol[y] == sp.Rational(39, 400)
    # l'asse e' simmetria: la riflessione rispetto all'asse (direzione k) conserva p
    Vv = sp.Matrix([sol[x], sol[y]])
    Rf = sp.eye(2) - 2 * (u * u.T)          # riflessione che inverte la componente lungo u
    X = sp.Matrix([x, y])
    Xr = Vv + Rf * (X - Vv)
    assert sp.simplify(P(A, b, 0, Xr) - P(A, b, 0, X)) == 0
    R['e22_A'], R['e22_b'], R['e22_k'] = L(A), vec(*b), vec(*k)
    R['e22_V'] = vec(sol[x], sol[y])

    # 16.3.1: x^2+2kxy+y^2=1
    kk = sp.Symbol('k')
    Ak = sp.Matrix([[1, kk], [kk, 1]])
    assert sorted(Ak.eigenvals().keys(), key=str) == sorted([1 - kk, 1 + kk], key=str)
    assert sp.factor(Ak.det()) == sp.factor(1 - kk**2)
    for kv, nome in ((0, 'ell'), (2, 'iperb')):
        assert (1 - kv**2 > 0) == (nome == 'ell')
    R['e31_A'] = L(Ak)

    # F: p_k = 2x^2+2xy+2y^2+k z^2-2x+2y+2z-3
    def pk(kv):
        A = sp.Matrix([[2, 1, 0], [1, 2, 0], [0, 0, kv]]); b = sp.Matrix([-1, 1, 1])
        return A, b, -3
    kk = sp.Symbol('k')
    assert pol(*pk(kk), [x, y, z]) == sp.expand(2 * x**2 + 2 * x * y + 2 * y**2 + kk * z**2 - 2 * x + 2 * y + 2 * z - 3)
    A, b, c = pk(kk)
    R['eF_A'], R['eF_b'] = L(A), vec(*b)
    assert sorted(A.eigenvals().keys(), key=str) == sorted([1, 3, kk], key=str)
    # (a) centro iff k != 0
    A0, b0, c0 = pk(0)
    assert sp.Matrix.hstack(A0, -b0).rank() == 3 and A0.rank() == 2          # non a centro
    ker0 = A0.nullspace()[0]
    assert list(ker0) == [0, 0, 1] and (b0.T * ker0)[0] == 1
    # (b) k=1
    A1, b1, c1 = pk(1)
    x01 = centro(A1, b1)
    assert list(x01) == [1, -1, -1]
    ct1 = ctilde(A1, b1, c1, x01)
    assert ct1 == -6
    assert A1.eigenvals() == {1: 2, 3: 1}
    assert [sp.sqrt(-ct1 / l) for l in (1, 3, 1)] == [sp.sqrt(6), sp.sqrt(2), sp.sqrt(6)]
    R['eF_x01'], R['eF_ct1'] = vec(*x01), lt(ct1)
    R['eF_A1inv'] = L(A1.inv())
    # (c) k=-1
    Am, bm, cm = pk(-1)
    x0m = centro(Am, bm)
    assert list(x0m) == [1, -1, 1]
    ctm = ctilde(Am, bm, cm, x0m)
    assert ctm == -4
    assert Am.eigenvals() == {1: 1, 3: 1, -1: 1}
    R['eF_x0m'], R['eF_ctm'] = vec(*x0m), lt(ctm)
    # (d) k=0: lambda = 1,3,0, non a centro -> paraboloide ellittico
    assert A0.eigenvals() == {1: 1, 3: 1, 0: 1}
    # R: definita?
    assert all(l > 0 for l in A1.eigenvals()) and any(l < 0 for l in Am.eigenvals()) and any(l > 0 for l in Am.eigenvals())

    # crocette
    # c.2 criterio b ortogonale a ker: A=diag(1,1,0), b=(0,0,-1/2) paraboloide z=x^2+y^2
    Ac = sp.diag(1, 1, 0); bc = sp.Matrix([0, 0, -h])
    assert pol(Ac, bc, 0, [x, y, z]) == x**2 + y**2 - z
    assert sp.Matrix.hstack(Ac, -bc).rank() == 3 and Ac.rank() == 2
    # c.5: x^2+2y^2+2z=0, A=diag(1,2,0), b=(0,0,1): b non ortogonale al nucleo e3 -> non a centro
    Ad = sp.diag(1, 2, 0); bd = sp.Matrix([0, 0, 1])
    assert pol(Ad, bd, 0, [x, y, z]) == x**2 + 2 * y**2 + 2 * z and (bd.T * Ad.nullspace()[0])[0] != 0
    assert sp.Matrix.hstack(Ad, -bd).rank() == 3
    # c.2 x^2-4y^2=0 ; c.3 x^2+2y=0 ; c.4 x^2+y^2-z^2+1=0
    assert sp.factor(x**2 - 4 * y**2) == (x - 2 * y) * (x + 2 * y)
    Ac3 = sp.diag(1, 0); bc3 = sp.Matrix([0, 1])
    assert pol(Ac3, bc3, 0, [x, y]) == x**2 + 2 * y and sp.Matrix.hstack(Ac3, -bc3).rank() == 2
    Ac4 = sp.diag(1, 1, -1)
    assert centro(Ac4, sp.zeros(3, 1)) == sp.zeros(3, 1) and ctilde(Ac4, sp.zeros(3, 1), 1, sp.zeros(3, 1)) == 1
    # e.1 (x+y)^2=1 ; e.3 (x-1)^2+2(y+3)^2=0
    Ae1 = sp.Matrix([[1, 1], [1, 1]])
    assert pol(Ae1, sp.zeros(2, 1), -1, [x, y]) == sp.expand((x + y)**2 - 1)
    Ae3 = sp.diag(1, 2); be3 = sp.Matrix([-1, 6])
    assert pol(Ae3, be3, 19, [x, y]) == sp.expand((x - 1)**2 + 2 * (y + 3)**2)
    x03 = centro(Ae3, be3)
    assert list(x03) == [1, -3] and ctilde(Ae3, be3, 19, x03) == 0
    R['e3_b'], R['e3_x0'] = vec(*be3), vec(*x03)
    return R
