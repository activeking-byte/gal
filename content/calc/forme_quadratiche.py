"""Tappa 14: forme quadratiche, criterio di Sylvester, segnatura."""
import sympy as sp
from util import L, aug, vec

lam = sp.Symbol('lambda')
x, y, z = sp.symbols('x y z')


def forma(A, vars_):
    """Q(x) = <Ax,x> sviluppata."""
    v = sp.Matrix(vars_)
    return sp.expand((v.T * A * v)[0])


def minori(A):
    return [sp.Matrix(A)[:k, :k].det() for k in range(1, A.rows + 1)]


def numev(A):
    """Autovalori numerici (reali, tolleranza 1e-9; zero esatto reso 0)."""
    out = []
    for e in A.eigenvals(multiple=True):
        v = sp.N(e, 30)
        assert abs(sp.im(v)) < 1e-12
        v = sp.re(v)
        out.append(sp.Integer(0) if abs(v) < 1e-12 else v)
    return out


def classifica(A):
    """Classificazione tramite gli autovalori (Teorema 4)."""
    ev = numev(A)
    pos = sum(1 for e in ev if e > 0)
    neg = sum(1 for e in ev if e < 0)
    zer = len(ev) - pos - neg
    if neg == 0 and zer == 0:
        return 'dp'
    if pos == 0 and zer == 0:
        return 'dn'
    if neg == 0:
        return 'sp'
    if pos == 0:
        return 'sn'
    return 'ind'


def cartesio(A):
    """(n+, n-, n0) con la regola di Cartesio su p(lambda)=det(A-lambda I); verifica con gli autovalori."""
    A = sp.Matrix(A)
    p = sp.Poly((A - lam * sp.eye(A.rows)).det(), lam)

    def cambi(poly):
        c = [e for e in poly.all_coeffs() if e != 0]
        return sum(1 for a, b in zip(c, c[1:]) if a * b < 0)
    npos = cambi(p)
    nneg = cambi(sp.Poly(p.as_expr().subs(lam, -lam), lam))
    n0 = 0
    while p.eval(0) == 0:
        p = sp.Poly(sp.cancel(p.as_expr() / lam), lam)
        n0 += 1
    ev = numev(A)
    assert npos == sum(1 for e in ev if e > 0)
    assert nneg == sum(1 for e in ev if e < 0)
    assert n0 == sum(1 for e in ev if e == 0)
    return npos, nneg, n0


def calc():
    R = {}

    # ---------------- Capire ----------------
    # forma quadratica <-> matrice simmetrica
    A = sp.Matrix([[2, 2], [2, 3]])
    Q = forma(A, [x, y])
    assert Q == 2 * x**2 + 4 * x * y + 3 * y**2
    R['c_A'] = L(A)
    R['c_Q'] = r'2x^2+4xy+3y^2'
    # coefficiente di x_j x_k = 2 a_jk
    A3 = sp.Matrix([[1, sp.Rational(1, 2), 1], [sp.Rational(1, 2), 1, 0], [1, 0, 1]])
    assert forma(A3, [x, y, z]) == x**2 + y**2 + z**2 + x * y + 2 * x * z
    R['c_A3'] = L(A3)

    # esempi di classificazione (teoria)
    esempi = {
        'a': (sp.diag(1, 2, 3), 'dp'),
        'b': (sp.diag(2, 0, 3), 'sp'),
        'c': (sp.Matrix([[1, 1], [1, 1]]), 'sp'),
        'd': (sp.Matrix([[1, 1], [1, 2]]), 'dp'),
        'e': (sp.Matrix([[0, sp.Rational(1, 2)], [sp.Rational(1, 2), 0]]), 'ind'),
        'f': (sp.Matrix([[1, 2], [2, 2]]), 'ind'),
    }
    for k, (M, cl) in esempi.items():
        assert classifica(M) == cl
        R['ex_' + k] = L(M)
    assert forma(esempi['a'][0], [x, y, z]) == x**2 + 2 * y**2 + 3 * z**2
    assert forma(esempi['b'][0], [x, y, z]) == 2 * x**2 + 3 * z**2
    assert esempi['b'][0] * sp.Matrix([0, 1, 0]) == sp.zeros(3, 1)
    assert forma(esempi['c'][0], [x, y]) == sp.expand((x + y)**2)
    assert forma(esempi['d'][0], [x, y]) == sp.expand((x + y)**2 + y**2)
    assert forma(esempi['e'][0], [x, y]) == x * y
    assert forma(esempi['f'][0], [x, y]) == sp.expand((x + 2 * y)**2 - 2 * y**2)

    # qq: elementi diagonali positivi ma indefinita
    Bq = sp.Matrix([[1, 2], [2, 1]])
    assert classifica(Bq) == 'ind' and Bq.det() == -3
    assert sorted(Bq.eigenvals().keys()) == [-1, 3]
    R['q_B'] = L(Bq)
    R['q_Bf'] = r'x^2+4xy+y^2'
    assert forma(Bq, [x, y]) == x**2 + 4 * x * y + y**2
    assert forma(Bq, [x, y]).subs({x: 1, y: -1}) == -2

    # qq: caso 2x2
    C1 = sp.Matrix([[2, 1], [1, 2]]); C2 = sp.Matrix([[4, 2], [2, 1]])
    assert C1.det() == 3 and C1.trace() == 4 and classifica(C1) == 'dp'
    assert C2.det() == 0 and C2.trace() == 5 and classifica(C2) == 'sp'
    assert sorted(C2.eigenvals().keys()) == [0, 5]
    R['q_C1'], R['q_C2'] = L(C1), L(C2)

    # Sylvester: controesempio degli appunti
    K = sp.Matrix([[1, 1, 0], [1, 1, 0], [0, 0, -1]])
    assert minori(K) == [1, 0, 0] and classifica(K) == 'ind'
    assert forma(K, [x, y, z]) == sp.expand((x + y)**2 - z**2)
    R['s_K'] = L(K)
    # esempio con tutti i minori non nulli ma ne' (a) ne' (b)
    E = sp.Matrix([[1, sp.Rational(1, 2), 0], [sp.Rational(1, 2), 1, 1], [0, 1, 1]])
    assert minori(E) == [1, sp.Rational(3, 4), sp.Rational(-1, 4)] and classifica(E) == 'ind'
    R['s_E'] = L(E)
    R['s_E2'], R['s_E3'] = sp.latex(minori(E)[1]), sp.latex(minori(E)[2])
    # forma definita negativa
    N = sp.Matrix([[-1, sp.Rational(1, 2), 0], [sp.Rational(1, 2), -1, 1], [0, 1, -3]])
    mn = minori(N)
    assert mn[0] < 0 and mn[1] > 0 and mn[2] < 0 and classifica(N) == 'dn'
    R['s_N'] = L(N)
    R['s_N1'], R['s_N2'], R['s_N3'] = (sp.latex(m) for m in mn)

    # Cartesio: matrice 3x3 della teoria (esempio degli appunti)
    assert cartesio(A3) == (2, 1, 0)
    pA3 = sp.expand((A3 - lam * sp.eye(3)).det())
    assert sp.expand(pA3) == sp.expand(-lam**3 + 3 * lam**2 - sp.Rational(7, 4) * lam - sp.Rational(1, 4))
    R['c3_p'] = sp.latex(pA3)
    cf = sp.Poly(pA3, lam).all_coeffs()
    assert [sp.sign(c) for c in cf] == [-1, 1, -1, -1]
    R['c3_p'] = sp.latex(pA3)
    pA3m = sp.expand(pA3.subs(lam, -lam))
    assert [sp.sign(c) for c in sp.Poly(pA3m, lam).all_coeffs()] == [1, 1, 1, -1]
    R['c3_pm'] = sp.latex(pA3m)
    R['c3_Q'] = r'x^2+y^2+z^2+xy+2xz'

    # ---------------- Vedere ----------------
    # Esempio 1: Q = 2xy + 2xz + 2yz
    V = sp.Matrix([[0, 1, 1], [1, 0, 1], [1, 1, 0]])
    assert forma(V, [x, y, z]) == 2 * x * y + 2 * x * z + 2 * y * z
    mv = minori(V)
    assert mv == [0, -1, 2]
    R['v_A'] = L(V)
    R['v_Q'] = r'2xy+2xz+2yz'
    R['v_D1'], R['v_D2'], R['v_D3'] = (sp.latex(m) for m in mv)
    pv = sp.expand((V - lam * sp.eye(3)).det())
    assert pv == -lam**3 + 3 * lam + 2
    assert sp.expand(pv + (lam - 2) * (lam + 1)**2) == 0
    R['v_p'] = sp.latex(pv)
    R['v_pm'] = sp.latex(sp.expand(pv.subs(lam, -lam)))
    assert sp.expand(pv.subs(lam, -lam)) == lam**3 - 3 * lam + 2
    assert cartesio(V) == (1, 2, 0)
    R['v_sig'] = r'(1,\,2,\,0)'
    R['v_Qp'] = sp.latex(forma(V, [x, y, z]).subs({x: 1, y: 1, z: 1}))   # 6
    R['v_Qm'] = sp.latex(forma(V, [x, y, z]).subs({x: 1, y: -1, z: 0}))  # -2
    assert forma(V, [x, y, z]).subs({x: 1, y: 1, z: 1}) == 6
    assert forma(V, [x, y, z]).subs({x: 1, y: -1, z: 0}) == -2
    # base ortonormale di autovettori e forma canonica
    u1 = sp.Matrix([1, 1, 1]) / sp.sqrt(3)
    u2 = sp.Matrix([1, -1, 0]) / sp.sqrt(2)
    u3 = sp.Matrix([1, 1, -2]) / sp.sqrt(6)
    Sv = sp.Matrix.hstack(u1, u2, u3)
    assert sp.simplify(Sv.T * Sv - sp.eye(3)) == sp.zeros(3)
    assert sp.simplify(Sv.T * V * Sv - sp.diag(2, -1, -1)) == sp.zeros(3)
    R['v_D'] = L(sp.diag(2, -1, -1))
    R['v_Qy'] = r'2y_1^2-y_2^2-y_3^2'

    # Esempio 2 (tocca a te): Q = 2x^2+2y^2+2z^2-2xy-2yz
    T = sp.Matrix([[2, -1, 0], [-1, 2, -1], [0, -1, 2]])
    assert forma(T, [x, y, z]) == 2 * x**2 + 2 * y**2 + 2 * z**2 - 2 * x * y - 2 * y * z
    mt = minori(T)
    assert mt == [2, 3, 4]
    R['t_Q'] = r'2x^2+2y^2+2z^2-2xy-2yz'
    R['t_A'] = L(T)
    R['t_D1'], R['t_D2'], R['t_D3'] = (sp.latex(m) for m in mt)
    assert classifica(T) == 'dp'
    ev = sorted(T.eigenvals().keys(), key=lambda e: float(e))
    assert ev == [2 - sp.sqrt(2), 2, 2 + sp.sqrt(2)]
    R['t_ev'] = r'2-\sqrt2,\ 2,\ 2+\sqrt2'
    pt = sp.expand((T - lam * sp.eye(3)).det())
    assert pt == -lam**3 + 6 * lam**2 - 10 * lam + 4
    assert cartesio(T) == (3, 0, 0)
    R['t_p'] = sp.latex(pt)

    # ---------------- Allenarsi ----------------
    # 14.0.1
    A01 = sp.Matrix([[3, -2, 3], [-2, 5, 1], [3, 1, -1]])
    assert forma(A01, [x, y, z]) == 3 * x**2 - 4 * x * y + 5 * y**2 + 6 * x * z - z**2 + 2 * y * z
    R['e01_Q'] = r'3x^2-4xy+5y^2+6xz-z^2+2yz'
    R['e01_A'] = L(A01)

    # 14.1.1
    A11 = sp.Matrix([[2, 3], [3, 1]])
    assert A11.det() == -7 and classifica(A11) == 'ind'
    R['e11_A'] = L(A11)
    R['e11_Q'] = r'2x^2+6xy+y^2'
    assert forma(A11, [x, y]) == 2 * x**2 + 6 * x * y + y**2
    assert forma(A11, [x, y]).subs({x: 1, y: -1}) == -3
    R['e11_det'] = sp.latex(A11.det())
    R['e11_ev'] = r'\frac{3\pm\sqrt{37}}{2}'
    assert sorted(A11.eigenvals().keys(), key=float) == sorted([(3 - sp.sqrt(37)) / 2, (3 + sp.sqrt(37)) / 2], key=float)

    # 14.1.2
    A12 = sp.Matrix([[2, 1, 0], [1, 3, 1], [0, 1, 2]])
    m12 = minori(A12)
    assert m12 == [2, 5, 8] and classifica(A12) == 'dp'
    R['e12_A'] = L(A12)
    R['e12_Q'] = r'2x^2+3y^2+2z^2+2xy+2yz'
    assert forma(A12, [x, y, z]) == 2 * x**2 + 3 * y**2 + 2 * z**2 + 2 * x * y + 2 * y * z
    R['e12_D1'], R['e12_D2'], R['e12_D3'] = (sp.latex(m) for m in m12)
    R['e12_D2calc'] = r'2\cdot3-1\cdot1'
    assert 2 * 3 - 1 * 1 == 5
    R['e12_D3calc'] = r'2(3\cdot2-1)-1(1\cdot2-0)'
    assert 2 * (3 * 2 - 1) - 1 * (1 * 2 - 0) == 8

    # 14.1.3 definita negativa
    A13 = sp.Matrix([[-1, -1], [-1, -3]])
    assert classifica(A13) == 'dn' and A13.det() == 2
    assert forma(A13, [x, y]) == -x**2 - 2 * x * y - 3 * y**2
    R['e13_Q'] = r'-x^2-2xy-3y^2'
    R['e13_A'], R['e13_mA'] = L(A13), L(-A13)
    R['e13_det'] = sp.latex(A13.det())
    assert (-A13).det() == 2 and classifica(-A13) == 'dp'
    assert forma(-A13, [x, y]) == sp.expand((x + y)**2 + 2 * y**2)
    R['e13_mQ'] = r'x^2+2xy+3y^2=(x+y)^2+2y^2'

    # 14.2.1: A_k = [[k,2],[2,k]]
    k = sp.Symbol('k')
    Ak = sp.Matrix([[k, 2], [2, k]])
    assert sp.expand(Ak.det()) == k**2 - 4
    assert sorted(Ak.eigenvals().keys(), key=lambda e: sp.default_sort_key(e)) == sorted([k - 2, k + 2], key=sp.default_sort_key)
    for kv, cl in [(3, 'dp'), (2, 'sp'), (0, 'ind'), (1, 'ind'), (-2, 'sn'), (-3, 'dn'), (sp.Rational(-3, 2), 'ind')]:
        assert classifica(Ak.subs(k, kv)) == cl, kv
    R['e21_A'] = L(Ak)
    R['e21_Q'] = r'kx^2+4xy+ky^2'
    assert forma(Ak, [x, y]) == k * x**2 + 4 * x * y + k * y**2
    R['e21_det'] = r'k^2-4'

    # 14.2.2: A_k = [[1,1,0],[1,2,1],[0,1,k]]
    B = sp.Matrix([[1, 1, 0], [1, 2, 1], [0, 1, k]])
    assert minori(B) == [1, 1, k - 1] or [sp.expand(m) for m in minori(B)] == [1, 1, k - 1]
    for kv, cl in [(2, 'dp'), (3, 'dp'), (0, 'ind'), (-5, 'ind'), (sp.Rational(1, 2), 'ind'), (1, 'sp')]:
        assert classifica(B.subs(k, kv)) == cl, kv
    B1 = B.subs(k, 1)
    assert sorted(B1.eigenvals().keys()) == [0, 1, 3]
    pB1 = sp.expand((B1 - lam * sp.eye(3)).det())
    assert pB1 == -lam**3 + 4 * lam**2 - 3 * lam
    assert cartesio(B1) == (2, 0, 1)
    R['e22_A'] = L(B)
    R['e22_A1'] = L(B1)
    R['e22_Q'] = r'x^2+2y^2+kz^2+2xy+2yz'
    assert forma(B, [x, y, z]) == x**2 + 2 * y**2 + k * z**2 + 2 * x * y + 2 * y * z
    R['e22_D3'] = r'k-1'
    R['e22_p1'] = sp.latex(pB1)
    R['e22_ev1'] = r'0,\,1,\,3'

    # 14.3.1: A = [[0,1,0],[1,0,2],[0,2,0]]
    A31 = sp.Matrix([[0, 1, 0], [1, 0, 2], [0, 2, 0]])
    assert forma(A31, [x, y, z]) == 2 * x * y + 4 * y * z
    p31 = sp.expand((A31 - lam * sp.eye(3)).det())
    assert p31 == -lam**3 + 5 * lam
    assert cartesio(A31) == (1, 1, 1)
    assert sorted(A31.eigenvals().keys(), key=float) == [-sp.sqrt(5), 0, sp.sqrt(5)]
    R['e31_Q'] = r'2xy+4yz'
    R['e31_A'] = L(A31)
    R['e31_p'] = sp.latex(p31)
    R['e31_pm'] = sp.latex(sp.expand(p31.subs(lam, -lam)))
    assert sp.expand(p31.subs(lam, -lam)) == lam**3 - 5 * lam
    R['e31_ev'] = r'\sqrt5,\ 0,\ -\sqrt5'
    R['e31_sig'] = r'(1,\,1,\,1)'
    # vettore con Q>0, Q<0, Q=0 non nullo
    Qf = lambda v: forma(A31, [x, y, z]).subs(dict(zip([x, y, z], v)))
    assert Qf((1, 1, 0)) == 2 and Qf((1, -1, 0)) == -2 and Qf((1, 0, 0)) == 0
    assert Qf((2, 0, -1)) == 0   # non tutti i vettori non nulli con Q=0 sono nel nucleo
    nk = A31.nullspace()
    assert len(nk) == 1 and A31 * sp.Matrix([2, 0, -1]) == sp.zeros(3, 1)
    R['e31_ker'] = vec(2, 0, -1)

    # 14.F.1: A_k = [[1,k,0],[k,1,0],[0,0,2]]
    F = sp.Matrix([[1, k, 0], [k, 1, 0], [0, 0, 2]])
    assert [sp.expand(m) for m in minori(F)] == [1, 1 - k**2, 2 - 2 * k**2]
    assert sorted(F.eigenvals().keys(), key=sp.default_sort_key) == sorted([2, 1 + k, 1 - k], key=sp.default_sort_key)
    for kv, cl in [(0, 'dp'), (sp.Rational(1, 2), 'dp'), (-sp.Rational(1, 2), 'dp'), (1, 'sp'), (-1, 'sp'),
                   (3, 'ind'), (-2, 'ind'), (2, 'ind')]:
        assert classifica(F.subs(k, kv)) == cl, kv
    R['eF_A'] = L(F)
    R['eF_Q'] = r'x^2+2kxy+y^2+2z^2'
    assert forma(F, [x, y, z]) == x**2 + 2 * k * x * y + y**2 + 2 * z**2
    R['eF_D2'], R['eF_D3'] = r'1-k^2', r'2(1-k^2)'
    F3 = F.subs(k, 3)
    assert cartesio(F3) == (2, 1, 0)
    assert sorted(F3.eigenvals().keys()) == [-2, 2, 4]
    pF3 = sp.expand((F3 - lam * sp.eye(3)).det())
    assert pF3 == -lam**3 + 4 * lam**2 + 4 * lam - 16
    R['eF_A3'] = L(F3)
    R['eF_p3'] = sp.latex(pF3)
    assert [sp.sign(c) for c in sp.Poly(pF3, lam).all_coeffs()] == [-1, 1, 1, -1]
    R['eF_ev3'] = r'-2,\ 2,\ 4'
    R['eF_sig3'] = r'(2,\,1,\,0)'
    F1 = F.subs(k, 1)
    assert forma(F1, [x, y, z]) == sp.expand((x + y)**2 + 2 * z**2)
    assert sorted(F1.eigenvals().keys()) == [0, 2]
    assert cartesio(F1) == (2, 0, 1)
    pF3m = sp.expand(pF3.subs(lam, -lam))
    assert [sp.sign(c) for c in sp.Poly(pF3m, lam).all_coeffs()] == [1, 1, -1, -1]
    R['eF_p3m'] = sp.latex(pF3m)
    R['eF_sig1'] = r'(2,\,0,\,1)'
    R['eF_A1'] = L(F1)
    R['eF_Q1'] = r'(x+y)^2+2z^2'
    # zeri di Q per k=1
    assert F1.nullspace()[0].T == sp.Matrix([[-1, 1, 0]]) or F1.nullspace()[0].T == sp.Matrix([[1, -1, 0]])
    R['eF_ker'] = vec(1, -1, 0)
    # base ortonormale
    s2 = sp.sqrt(2)
    S1 = sp.Matrix([[1 / s2, 0, 1 / s2], [1 / s2, 0, -1 / s2], [0, 1, 0]])
    assert sp.simplify(S1.T * S1 - sp.eye(3)) == sp.zeros(3)
    assert sp.simplify(S1.T * F1 * S1 - sp.diag(2, 2, 0)) == sp.zeros(3)
    R['eF_S1'] = L(S1)
    R['eF_D1m'] = L(sp.diag(2, 2, 0))
    R['eF_Qy'] = r'2y_1^2+2y_2^2'

    # 14.R.1 ripasso t13: A = [[5,2],[2,2]]
    Rr = sp.Matrix([[5, 2], [2, 2]])
    assert forma(Rr, [x, y]) == 5 * x**2 + 4 * x * y + 2 * y**2
    s5 = sp.sqrt(5)
    SR = sp.Matrix([[2 / s5, 1 / s5], [1 / s5, -2 / s5]])
    assert sp.simplify(SR.T * SR - sp.eye(2)) == sp.zeros(2)
    assert sp.simplify(SR.T * Rr * SR - sp.diag(6, 1)) == sp.zeros(2)
    assert sorted(Rr.eigenvals().keys()) == [1, 6] and classifica(Rr) == 'dp'
    assert Rr * sp.Matrix([2, 1]) == 6 * sp.Matrix([2, 1]) and Rr * sp.Matrix([1, -2]) == sp.Matrix([1, -2])
    R['eR_Q'] = r'5x^2+4xy+2y^2'
    R['eR_A'] = L(Rr)
    R['eR_S'] = L(SR)
    R['eR_D'] = L(sp.diag(6, 1))
    R['eR_p'] = sp.latex(sp.expand((Rr - lam * sp.eye(2)).det()))
    assert sp.expand((Rr - lam * sp.eye(2)).det()) == lam**2 - 7 * lam + 6
    R['eR_Qy'] = r'6y_1^2+y_2^2'

    # Crocette
    Mc1 = sp.Matrix([[1, 3], [3, 4]])
    assert forma(Mc1, [x, y]) == x**2 + 6 * x * y + 4 * y**2
    R['m1_Q'] = r'x^2+6xy+4y^2'
    R['m1_a'], R['m1_b'], R['m1_c'], R['m1_d'] = (L(sp.Matrix(m)) for m in
        ([[1, 6], [6, 4]], [[1, 3], [3, 4]], [[1, 3], [0, 4]], [[1, 6], [0, 4]]))
    # c3: p(lambda) = -l^3 + 7 l - 6 -> (2,1,0)
    pc3 = -lam**3 + 7 * lam - 6
    Mc3 = sp.diag(1, 2, -3)
    assert sp.expand((Mc3 - lam * sp.eye(3)).det()) == pc3 and cartesio(Mc3) == (2, 1, 0)
    R['m3_p'] = sp.latex(pc3)
    pc3m = sp.expand(pc3.subs(lam, -lam))
    assert pc3m == lam**3 - 7 * lam - 6 and [sp.sign(c) for c in sp.Poly(pc3m, lam).all_coeffs() if c != 0] == [1, -1, -1]
    R['m3_pm'] = sp.latex(pc3m)
    # c5
    assert classifica(sp.Matrix([[1, 2], [2, 1]])) == 'ind'
    R['m5_A'] = L(sp.Matrix([[1, 2], [2, 1]]))

    # Esempi Parte C
    assert classifica(sp.Matrix([[1, 2], [2, 1]])) == 'ind'
    assert forma(sp.Matrix([[1, 2], [2, 1]]), [x, y]).subs({x: 1, y: -1}) == -2
    Ce2 = sp.Matrix([[1, 1, 1], [1, 1, 1], [1, 1, 1]])
    assert forma(Ce2, [x, y, z]) == sp.expand((x + y + z)**2) and classifica(Ce2) == 'sp'
    assert sorted(Ce2.eigenvals(multiple=True)) == [0, 0, 3]
    R['e2_A'] = L(Ce2)
    Ce3 = sp.diag(1, 1, -1)
    assert minori(Ce3) == [1, 1, -1] and classifica(Ce3) == 'ind'
    R['e3_A'] = L(Ce3)
    return R
