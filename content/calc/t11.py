"""Tappa 11: criterio di diagonalizzabilità, S e D, potenze, traccia, invarianza del polinomio caratteristico."""
import sympy as sp
from util import L, vec

lam = sp.Symbol('lambda')


def pc(A):
    """p_A(lambda) = det(A - lambda I)."""
    A = sp.Matrix(A)
    return sp.expand((A - lam * sp.eye(A.rows)).det())


def fl(A):
    """Polinomio caratteristico nella forma (r1 - lambda)^m1 ... (verificata)."""
    A = sp.Matrix(A)
    rr = sp.roots(sp.Poly(pc(A), lam))
    assert sum(rr.values()) == A.rows
    prod = sp.Integer(1)
    out = []
    for r in sorted(rr, key=lambda x: (-x if x.is_real else 0)):
        prod *= (r - lam)**rr[r]
        f = r'(%s-\lambda)' % sp.latex(r)
        out.append(f if rr[r] == 1 else f + '^{%d}' % rr[r])
    assert sp.expand(prod - pc(A)) == 0
    return ''.join(out)


def mg(A, l):
    A = sp.Matrix(A)
    return A.rows - (A - l * sp.eye(A.rows)).rank()


def ma(A, l):
    return sp.roots(sp.Poly(pc(A), lam)).get(l, 0)


def diag_ok(A):
    """Diagonalizzabile su C: ogni autovalore regolare."""
    A = sp.Matrix(A)
    return all(mg(A, l) == m for l, m in sp.roots(sp.Poly(pc(A), lam)).items())


def check_SD(A, S, D):
    A, S, D = sp.Matrix(A), sp.Matrix(S), sp.Matrix(D)
    assert S.det() != 0
    assert A * S == S * D
    assert S.inv() * A * S == D
    assert A == S * D * S.inv()


def calc():
    R = {}
    I2, I3 = sp.eye(2), sp.eye(3)

    # ---------- Capire ----------
    # rotazione di 90 gradi
    Ar = sp.Matrix([[0, -1], [1, 0]])
    assert pc(Ar) == lam**2 + 1
    assert sp.roots(sp.Poly(pc(Ar), lam)) == {sp.I: 1, -sp.I: 1}
    Sr = sp.Matrix([[1, 1], [-sp.I, sp.I]]); Dr = sp.diag(sp.I, -sp.I)
    check_SD(Ar, Sr, Dr)
    assert sp.real_roots(sp.Poly(pc(Ar), lam)) == []
    R['c_rotA'], R['c_rotS'], R['c_rotD'] = L(Ar), L(Sr), L(Dr)
    R['c_rotv1'], R['c_rotv2'] = vec(1, -sp.I), vec(1, sp.I)
    R['c_rotAmI'] = L(Ar - sp.I * I2)

    # n autovalori distinti: triangolare
    At = sp.Matrix([[1, 4, 2], [0, -2, 5], [0, 0, 3]])
    assert sorted(sp.roots(sp.Poly(pc(At), lam))) == [-2, 1, 3] and diag_ok(At)
    R['c_triA'] = L(At)

    # esempio con il Lemma: stesso autovalore sullo stesso autospazio (controesempio senza ipotesi)
    Id3 = sp.eye(3)
    assert mg(Id3, 1) == 3 and ma(Id3, 1) == 3

    # 2x2: p = l^2 - tr l + det
    A2 = sp.Matrix([[5, 2], [-1, 2]])
    assert A2.trace() == 7 and A2.det() == 12
    assert pc(A2) == lam**2 - 7 * lam + 12 and sp.factor(pc(A2)) == (lam - 3) * (lam - 4)
    R['c_A2'] = L(A2)

    # potenze: Fibonacci (facoltativo)
    F = sp.Matrix([[1, 1], [1, 0]])
    assert pc(F) == lam**2 - lam - 1
    l1, l2 = (1 + sp.sqrt(5)) / 2, (1 - sp.sqrt(5)) / 2
    assert sp.simplify(l1 * l2 + 1) == 0 and sp.simplify(l1 + l2 - 1) == 0
    for k in range(1, 21):
        assert sp.simplify(((l1**k - l2**k) / sp.sqrt(5)) - (F**(k - 1))[0, 0]) == 0
    assert (F**9)[0, 0] == 55
    R['c_fibA'] = L(F)
    R['c_fibF10'] = '55'
    R['c_fibF10m'] = L(F**9)

    # similitudine: A e B = S^{-1} A S hanno lo stesso p
    Aa = sp.Matrix([[1, 2], [3, 4]]); Sa = sp.Matrix([[1, 1], [0, 1]])
    Ba = Sa.inv() * Aa * Sa
    assert Ba == sp.Matrix([[-2, -4], [3, 7]])
    assert pc(Aa) == pc(Ba) == lam**2 - 5 * lam - 2
    assert Aa.trace() == Ba.trace() == 5 and Aa.det() == Ba.det() == -2
    R['c_Aa'], R['c_Sa'], R['c_Ba'] = L(Aa), L(Sa), L(Ba)
    R['c_pa'] = sp.latex(pc(Aa))

    # Oss. C: stesso polinomio caratteristico, non simili
    J = sp.Matrix([[1, 1], [0, 1]])
    assert pc(I2) == pc(J) == sp.expand((1 - lam)**2)
    assert diag_ok(I2) and not diag_ok(J) and mg(J, 1) == 1
    R['c_I2'], R['c_J'] = L(I2), L(J)

    # ---------- Vedere 1 ----------
    A = sp.Matrix([[5, 0, -2], [4, 1, -2], [4, 0, -1]])
    assert sp.expand(pc(A) + (lam - 3) * (lam - 1)**2) == 0
    assert ma(A, 3) == 1 and ma(A, 1) == 2
    assert mg(A, 3) == 1 and mg(A, 1) == 2 and diag_ok(A)
    AmI = A - I3
    assert AmI.rank() == 1
    R['v_A'], R['v_p'], R['v_AmI'] = L(A), fl(A), L(AmI)
    R['v_Am3I'] = L(A - 3 * I3)
    # veri passaggi a scala per A-3I = [[2,0,-2],[4,-2,-2],[4,0,-4]]
    M3 = A - 3 * I3
    assert M3 == sp.Matrix([[2, 0, -2], [4, -2, -2], [4, 0, -4]])
    M3s = sp.Matrix([[2, 0, -2], [0, -2, 2], [0, 0, 0]])  # R2->R2-2R1, R3->R3-2R1
    assert M3s == sp.Matrix([[2, 0, -2], [4 - 4, -2 - 0, -2 + 4], [4 - 4, 0, -4 + 4]])
    assert M3.rank() == 2
    R['v_Am3Is'] = L(M3s)
    v3 = sp.Matrix([1, 1, 1]); assert (A - 3 * I3) * v3 == sp.zeros(3, 1)
    w1, w2 = sp.Matrix([0, 1, 0]), sp.Matrix([1, 0, 2])
    for w in (w1, w2):
        assert AmI * w == sp.zeros(3, 1)
    assert sp.Matrix.hstack(w1, w2).rank() == 2
    R['v_v3'], R['v_w1'], R['v_w2'] = vec(*v3), vec(*w1), vec(*w2)
    S = sp.Matrix.hstack(v3, w1, w2); D = sp.diag(3, 1, 1)
    check_SD(A, S, D)
    assert S.det() == 1
    R['v_S'], R['v_D'], R['v_Si'] = L(S), L(D), L(S.inv())
    R['v_AS'] = L(A * S)
    A5 = S * D**5 * S.inv()
    assert A5 == A**5
    R['v_D5'], R['v_A5'] = L(D**5), L(A5)
    assert A.trace() == 5 and A.det() == 3
    R['v_tr'], R['v_det'] = sp.latex(A.trace()), sp.latex(A.det())
    # altra scelta, base ordinata diversamente
    S2 = sp.Matrix.hstack(w1, v3, w2); D2 = sp.diag(1, 3, 1)
    check_SD(A, S2, D2)
    R['v_S2'], R['v_D2'] = L(S2), L(D2)

    # ---------- Vedere 2 (tocca a te): non diagonalizzabile ----------
    B = sp.Matrix([[2, 1, 0], [0, 2, 0], [0, 1, 3]])
    assert sp.expand(pc(B) - (2 - lam)**2 * (3 - lam)) == 0
    assert ma(B, 2) == 2 and ma(B, 3) == 1
    BmI = B - 2 * I3
    assert BmI == sp.Matrix([[0, 1, 0], [0, 0, 0], [0, 1, 1]]) and BmI.rank() == 2
    assert mg(B, 2) == 1 and not diag_ok(B)
    assert B.trace() == 7 and B.det() == 12
    R['w_A'], R['w_p'], R['w_AmI'] = L(B), fl(B), L(BmI)
    R['w_AmIs'] = L(sp.Matrix([[0, 1, 0], [0, 1, 1], [0, 0, 0]]))
    assert BmI.nullspace()[0] == sp.Matrix([1, 0, 0])
    R['w_k'] = vec(1, 0, 0)

    # ---------- Esercizi ----------
    # 11.0.1: da traccia e determinante agli autovalori
    A01 = sp.Matrix([[1, 2], [3, 0]])
    assert A01.trace() == 1 and A01.det() == -6 and pc(A01) == lam**2 - lam - 6
    assert sorted(sp.roots(sp.Poly(pc(A01), lam))) == [-2, 3]
    R['e01_A'], R['e01_p'] = L(A01), sp.latex(pc(A01))

    # 11.1.1: molteplicità geometrica
    A11 = sp.Matrix([[2, 1, 0], [0, 2, 0], [0, 0, 5]])
    assert ma(A11, 2) == 2 and ma(A11, 5) == 1 and mg(A11, 2) == 1 and not diag_ok(A11)
    R['e11_A'], R['e11_AmI'] = L(A11), L(A11 - 2 * I3)
    R['e11_p'] = fl(A11)

    # 11.1.2: S e D per una 2x2
    A12 = sp.Matrix([[1, 2], [2, -2]])
    assert pc(A12) == lam**2 + lam - 6 and sorted(sp.roots(sp.Poly(pc(A12), lam))) == [-3, 2]
    u2, u3 = sp.Matrix([2, 1]), sp.Matrix([1, -2])
    assert A12 * u2 == 2 * u2 and A12 * u3 == -3 * u3
    S12 = sp.Matrix.hstack(u2, u3); D12 = sp.diag(2, -3)
    check_SD(A12, S12, D12)
    R['e12_A'], R['e12_p'], R['e12_S'], R['e12_D'] = L(A12), sp.latex(pc(A12)), L(S12), L(D12)
    R['e12_Am2I'], R['e12_Ap3I'] = L(A12 - 2 * I2), L(A12 + 3 * I2)
    R['e12_u2'], R['e12_u3'] = vec(*u2), vec(*u3)
    R['e12_Si'] = L(S12.inv())
    assert S12.inv() == sp.Matrix([[sp.Rational(2, 5), sp.Rational(1, 5)], [sp.Rational(1, 5), -sp.Rational(2, 5)]])

    # 11.1.3: potenze
    A13 = sp.Matrix([[3, -1], [2, 0]])
    assert pc(A13) == lam**2 - 3 * lam + 2
    p1, p2 = sp.Matrix([1, 2]), sp.Matrix([1, 1])
    S13 = sp.Matrix.hstack(p1, p2); D13 = sp.diag(1, 2)
    check_SD(A13, S13, D13)
    n = sp.Symbol('n')
    Ageneral = sp.Matrix([[-1 + 2**(n + 1), 1 - 2**n], [-2 + 2**(n + 1), 2 - 2**n]])
    for k in range(0, 8):
        assert Ageneral.subs(n, k) == A13**k, k
    A10 = A13**10
    assert A10 == sp.Matrix([[2047, -1023], [2046, -1022]]) and A10[0, 0] == 2047
    R['e13_A'], R['e13_S'], R['e13_Si'], R['e13_D'] = L(A13), L(S13), L(S13.inv()), L(D13)
    R['e13_Dn'] = L(sp.diag(1, 2**n))
    R['e13_An'] = L(Ageneral)
    R['e13_A10'] = L(A10)
    R['e13_p'] = sp.latex(pc(A13))
    assert S13.inv() == sp.Matrix([[-1, 1], [2, -1]])

    # 11.2.1: parametro k
    k = sp.Symbol('k')
    A21 = sp.Matrix([[k, 1, 0], [0, 1, 0], [0, 0, k]])
    assert sp.expand(pc(A21) - (1 - lam) * (k - lam)**2) == 0
    for kv in range(-3, 6):
        Ak = A21.subs(k, kv)
        assert diag_ok(Ak) == (kv != 1), kv
    assert mg(A21.subs(k, 1), 1) == 2 and mg(A21.subs(k, 2), 2) == 2
    R['e21_A'] = L(A21)
    R['e21_AmkI'] = L(A21 - k * I3)
    R['e21_A1mI'] = L(A21.subs(k, 1) - I3)
    R['e21_p'] = r'(1-\lambda)(k-\lambda)^2'

    # 11.2.2: reale/complesso
    A22 = sp.Matrix([[1, k], [-1, 1]])
    assert sp.expand(pc(A22) - ((1 - lam)**2 + k)) == 0
    assert diag_ok(A22.subs(k, 0)) is False
    for kv in (-4, -1, 1, 4, 9):
        Ak = A22.subs(k, kv)
        assert diag_ok(Ak)
        rr = sp.roots(sp.Poly(pc(Ak), lam))
        assert all(sp.im(x) == 0 for x in rr) == (kv < 0)
    R['e22_A'] = L(A22)
    R['e22_p'] = r'(1-\lambda)^2+k'
    R['e22_A0'] = L(A22.subs(k, 0))
    R['e22_A0mI'] = L(A22.subs(k, 0) - I2)
    assert (A22.subs(k, 0) - I2).rank() == 1

    # 11.3.1: inversa
    A31 = sp.Matrix([[4, 1], [2, 3]])
    assert pc(A31) == lam**2 - 7 * lam + 10
    q1, q2 = sp.Matrix([1, -2]), sp.Matrix([1, 1])
    S31 = sp.Matrix.hstack(q1, q2); D31 = sp.diag(2, 5)
    check_SD(A31, S31, D31)
    Ai = A31.inv()
    assert Ai == sp.Matrix([[sp.Rational(3, 10), -sp.Rational(1, 10)], [-sp.Rational(1, 5), sp.Rational(2, 5)]])
    assert Ai == S31 * D31.inv() * S31.inv()
    assert sorted(sp.roots(sp.Poly(pc(Ai), lam))) == [sp.Rational(1, 5), sp.Rational(1, 2)]
    R['e31_A'], R['e31_S'], R['e31_D'], R['e31_Ai'] = L(A31), L(S31), L(D31), L(Ai)
    R['e31_Di'] = L(D31.inv())
    R['e31_det'] = sp.latex(A31.det())
    R['e31_p'] = sp.latex(pc(A31))

    # 11.F.1: A_k = [[2,0,1],[0,3,0],[k,0,2]]
    AF = sp.Matrix([[2, 0, 1], [0, 3, 0], [k, 0, 2]])
    assert sp.expand(pc(AF) - (3 - lam) * ((2 - lam)**2 - k)) == 0
    for kv in range(-4, 10):
        Ak = AF.subs(k, kv)
        okR = diag_ok(Ak) and all(sp.im(x) == 0 for x in sp.roots(sp.Poly(pc(Ak), lam)))
        assert okR == (kv > 0), kv
        assert diag_ok(Ak) == (kv != 0), kv
    A1 = AF.subs(k, 1)
    assert mg(A1, 3) == 2 and ma(A1, 3) == 2
    A0 = AF.subs(k, 0)
    assert mg(A0, 2) == 1 and ma(A0, 2) == 2
    R['eF_A'] = L(AF)
    R['eF_p'] = r'(3-\lambda)\big((2-\lambda)^2-k\big)'
    R['eF_A0'], R['eF_A0mI'] = L(A0), L(A0 - 2 * I3)
    R['eF_A1'], R['eF_A1m3I'] = L(A1), L(A1 - 3 * I3)
    assert (A1 - 3 * I3).rank() == 1
    # k = 4
    A4 = AF.subs(k, 4)
    assert sorted(sp.roots(sp.Poly(pc(A4), lam))) == [0, 3, 4]
    R['eF_A4'] = L(A4)
    assert sp.expand(pc(A4) - (4 - lam) * (3 - lam) * (-lam)) == 0
    R['eF_p4'] = r'(4-\lambda)(3-\lambda)(-\lambda)'
    ev = {0: sp.Matrix([1, 0, -2]), 3: sp.Matrix([0, 1, 0]), 4: sp.Matrix([1, 0, 2])}
    for l, v in ev.items():
        assert A4 * v == l * v
    SF = sp.Matrix.hstack(ev[4], ev[3], ev[0]); DF = sp.diag(4, 3, 0)
    check_SD(A4, SF, DF)
    R['eF_S'], R['eF_D'] = L(SF), L(DF)
    for l in (4, 3, 0):
        R['eF_u%d' % l] = vec(*ev[l])
    R['eF_A4m4I'], R['eF_A4m3I'], R['eF_A4'] = L(A4 - 4 * I3), L(A4 - 3 * I3), L(A4)
    R['eF_A4m0'] = L(A4)
    assert A4.trace() == 7 and A4.det() == 0 and sum(ev.keys()) == 7
    assert SF.det() == sp.Matrix.hstack(ev[4], ev[3], ev[0]).det()
    R['eF_detS'] = sp.latex(SF.det())

    # 11.R.1: Binet
    assert A13.det() == 2 and (A13**10).det() == 1024
    R['eR_det'] = sp.latex(A13.det())

    # ---------- Esempi Parte C ----------
    Ac = sp.Matrix([[2, 0, 0], [1, 1, 0], [1, 0, 1]])
    assert ma(Ac, 1) == 2 and mg(Ac, 1) == 2 and diag_ok(Ac) and Ac != sp.diag(*Ac.diagonal())
    R['ec_A'], R['ec_AmI'] = L(Ac), L(Ac - I3)
    # autovettori: lambda=2: (1,1,1); lambda=1: (0,1,0),(0,0,1)
    assert Ac * sp.Matrix([1, 1, 1]) == 2 * sp.Matrix([1, 1, 1])
    assert Ac * sp.Matrix([0, 1, 0]) == sp.Matrix([0, 1, 0]) and Ac * sp.Matrix([0, 0, 1]) == sp.Matrix([0, 0, 1])
    Sc = sp.Matrix([[1, 0, 0], [1, 1, 0], [1, 0, 1]])
    check_SD(Ac, Sc, sp.diag(2, 1, 1))
    R['ec_S'] = L(Sc)
    return R
