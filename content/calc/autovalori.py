"""Tappa 10: autovalori, autovettori, autospazi, polinomio caratteristico, molteplicita."""
import sympy as sp
from util import L, vec

lam = sp.Symbol('lambda')


def pc(A):
    A = sp.Matrix(A)
    return sp.expand((A - lam * sp.eye(A.rows)).det())


def kerbasis(M):
    """Base del nucleo con vettori a componenti intere (ultimo elemento non nullo positivo)."""
    out = []
    for v in sp.Matrix(M).nullspace():
        v = v * sp.ilcm(*[sp.fraction(e)[1] for e in v])
        k = [e for e in v if e != 0][-1]
        out.append(v if k > 0 else -v)
    return out


def autospazio(A, ev):
    A = sp.Matrix(A)
    n = A.rows
    M = A - ev * sp.eye(n)
    B = kerbasis(M)
    assert len(B) == n - M.rank()
    for b in B:
        assert A * b == ev * b
    return M, B


def mult_alg(A, ev):
    return sp.roots(pc(A), lam).get(ev, 0)


def Lp(expr):
    return sp.latex(expr)


def calc():
    R = {}

    # esempio d'apertura: direzioni che A non fa girare, e potenze
    A0 = sp.Matrix([[2, 1], [1, 2]]); v0 = sp.Matrix([1, 1]); w0 = sp.Matrix([1, -1]); u0 = sp.Matrix([1, 0])
    assert A0 * v0 == 3 * v0 and A0 * w0 == w0 and A0 * u0 == sp.Matrix([2, 1])
    x0 = sp.Matrix([2, 0]); assert x0 == v0 + w0
    p10 = A0 ** 10 * x0
    assert p10 == 3 ** 10 * v0 + w0 and list(p10) == [59050, 59048]
    R['c_pot10'] = r'(%d,\,%d)' % tuple(p10)


    # ---- Capire
    # proiezione (x,y,z) -> (x,y,0)
    P = sp.diag(1, 1, 0)
    _, b0 = autospazio(P, 0)
    _, b1 = autospazio(P, 1)
    assert b0 == [sp.Matrix([0, 0, 1])] and len(b1) == 2
    R['c_P'] = L(P)

    # rotazione di 90 gradi: nessun autovalore reale, autovalori +-i su C
    Rot = sp.Matrix([[0, -1], [1, 0]])
    assert pc(Rot) == lam**2 + 1
    assert sp.roots(pc(Rot), lam) == {sp.I: 1, -sp.I: 1}
    xi = sp.Matrix([1, -sp.I])
    assert Rot * xi == sp.I * xi
    R['c_Rot'] = L(Rot)
    R['c_Rot_x'] = vec(1, -sp.I)
    R['c_Rot_Ax'] = vec(sp.I, 1)

    # gli autovalori non sono invarianti per MEG
    Mg = sp.Matrix([[1, 1], [1, 1]])
    Mr = sp.Matrix([[1, 1], [0, 0]])
    assert pc(Mg) == lam**2 - 2 * lam and pc(Mr) == lam**2 - lam
    assert set(sp.roots(pc(Mg), lam)) == {0, 2} and set(sp.roots(pc(Mr), lam)) == {0, 1}
    R['c_Mg'], R['c_Mr'] = L(Mg), L(Mr)

    # autospazio mai banale: lambda non autovalore => ker(A-lambda I)={0}
    Ab = sp.Matrix([[2, 1], [0, 3]])
    assert (Ab - sp.eye(2)).rank() == 2
    R['c_Ab'], R['c_AbI'] = L(Ab), L(Ab - sp.eye(2))

    # triangolare
    Tt = sp.Matrix([[2, 7, -1], [0, 5, 3], [0, 0, -4]])
    assert set(sp.roots(pc(Tt), lam)) == {2, 5, -4}
    R['c_T'] = L(Tt)

    # autovalore irregolare 2x2
    J = sp.Matrix([[1, 1], [0, 1]])
    assert pc(J) == sp.expand((lam - 1)**2) and mult_alg(J, 1) == 2
    Mj, Bj = autospazio(J, 1)
    assert Bj == [sp.Matrix([1, 0])] and Mj.rank() == 1
    R['c_J'], R['c_JI'], R['c_Jk'] = L(J), L(Mj), vec(1, 0)

    # ---- Vedere 1 (svolto)
    A = sp.Matrix([[1, 1, 0], [0, 1, 0], [1, 1, 3]])
    assert pc(A) == sp.expand((1 - lam)**2 * (3 - lam))
    assert sp.roots(pc(A), lam) == {1: 2, 3: 1}
    R['v_A'] = L(A)
    R['v_AmI'] = L(A - lam * sp.eye(3))
    # sviluppo di Laplace secondo la seconda riga: (1-l) * det [[1-l,0],[1,3-l]]
    minore = sp.Matrix([[1 - lam, 0], [1, 3 - lam]])
    assert sp.expand((A - lam * sp.eye(3)).det()) == sp.expand((1 - lam) * minore.det())
    R['v_minore'] = L(minore)
    M1, B1 = autospazio(A, 1)
    assert B1 == [sp.Matrix([-2, 0, 1])] and M1.rank() == 2
    R['v_A1'] = L(M1)
    M1r = sp.Matrix([[1, 1, 2], [0, 1, 0], [0, 0, 0]])
    # M1r si ottiene da M1 con R1<->R3 e poi R2<->R3
    P13 = sp.Matrix([[0, 0, 1], [0, 1, 0], [1, 0, 0]])
    P23 = sp.Matrix([[1, 0, 0], [0, 0, 1], [0, 1, 0]])
    assert P23 * P13 * M1 == M1r
    R['v_A1r'] = L(M1r)
    R['v_k1'] = vec(*B1[0])
    R['v_Ak1'] = vec(*(A * B1[0]))
    M3, B3 = autospazio(A, 3)
    assert B3 == [sp.Matrix([0, 0, 1])] and M3.rank() == 2
    R['v_A3'] = L(M3)
    R['v_A3r'] = L(M3.rref()[0])
    assert M3.rref()[0] == sp.Matrix([[1, 0, 0], [0, 1, 0], [0, 0, 0]])
    R['v_k3'] = vec(*B3[0])
    R['v_Ak3'] = vec(*(A * B3[0]))
    assert mult_alg(A, 1) == 2 and len(B1) == 1 and mult_alg(A, 3) == 1 and len(B3) == 1
    detA = A.det()
    assert detA == 3

    # ---- Vedere 2 (tocca a te)
    B = sp.Matrix([[4, 0, 1], [2, 3, 2], [1, 0, 4]])
    assert pc(B) == sp.expand((3 - lam)**2 * (5 - lam))
    assert sp.roots(pc(B), lam) == {3: 2, 5: 1}
    R['v2_B'] = L(B)
    R['v2_BmI'] = L(B - lam * sp.eye(3))
    mi = sp.Matrix([[4 - lam, 1], [1, 4 - lam]])
    assert sp.expand((B - lam * sp.eye(3)).det()) == sp.expand((3 - lam) * mi.det())
    assert sp.expand(mi.det()) == sp.expand((3 - lam) * (5 - lam))
    R['v2_minore'] = L(mi)
    N3, K3 = autospazio(B, 3)
    assert N3.rank() == 1 and K3 == [sp.Matrix([0, 1, 0]), sp.Matrix([-1, 0, 1])]
    R['v2_B3'] = L(N3)
    R['v2_k3a'], R['v2_k3b'] = vec(*K3[0]), vec(*K3[1])
    N5, K5 = autospazio(B, 5)
    assert N5.rank() == 2 and K5 == [sp.Matrix([1, 2, 1])]
    assert N5.rref()[0] == sp.Matrix([[1, 0, -1], [0, 1, -2], [0, 0, 0]])
    R['v2_B5'] = L(N5)
    R['v2_B5r'] = L(N5.rref()[0])
    R['v2_k5'] = vec(*K5[0])

    # ---- Esercizi
    # 10.0.1 triangolare
    T = sp.Matrix([[3, 5, -1], [0, -2, 7], [0, 0, 4]])
    assert set(sp.roots(pc(T), lam)) == {3, -2, 4}
    R['e01_T'] = L(T)

    # 10.0.2 v autovettore di M
    M = sp.Matrix([[4, -2], [1, 1]])
    v = sp.Matrix([2, 1])
    assert M * v == 3 * v
    w = sp.Matrix([1, 1])
    assert M * w == 2 * w
    R['e02_M'], R['e02_v'], R['e02_Mv'] = L(M), vec(*v), vec(*(M * v))

    # 10.1.1 autovalori 2x2
    M2 = sp.Matrix([[5, 2], [3, 4]])
    assert pc(M2) == lam**2 - 9 * lam + 14 and set(sp.roots(pc(M2), lam)) == {2, 7}
    R['e11_M'] = L(M2)

    # 10.1.2 dimensione di un autospazio
    A12 = sp.Matrix([[2, 0, 1], [0, 3, 0], [1, 0, 2]])
    assert pc(A12) == sp.expand((3 - lam)**2 * (1 - lam))
    N12, K12 = autospazio(A12, 3)
    assert N12.rank() == 1 and len(K12) == 2
    R['e12_A'], R['e12_N'] = L(A12), L(N12)

    # 10.1.3 lambda = 0
    A13 = sp.Matrix([[1, 2, 3], [2, 4, 6], [0, 1, 1]])
    assert A13.det() == 0 and A13.rank() == 2
    N13, K13 = autospazio(A13, 0)
    assert K13 == [sp.Matrix([-1, -1, 1])]
    R['e13_A'], R['e13_k'] = L(A13), vec(*K13[0])

    # 10.2.1 autovalori e autospazi, 3x3 irregolare
    A21 = sp.Matrix([[0, 1, 0], [-1, 2, 0], [1, -1, 3]])
    assert pc(A21) == sp.expand((1 - lam)**2 * (3 - lam))
    N211, K211 = autospazio(A21, 1)
    N213, K213 = autospazio(A21, 3)
    assert K211 == [sp.Matrix([1, 1, 0])] and K213 == [sp.Matrix([0, 0, 1])]
    assert N211.rank() == 2 and N213.rank() == 2
    R['e21_A'] = L(A21)
    R['e21_N1'], R['e21_N3'] = L(N211), L(N213)
    R['e21_k1'], R['e21_k3'] = vec(*K211[0]), vec(*K213[0])
    minore21 = sp.Matrix([[2 - lam, 0], [-1, 3 - lam]])
    # sviluppo secondo la terza colonna: (3-l) * det [[-l,1],[-1,2-l]]
    m21 = sp.Matrix([[-lam, 1], [-1, 2 - lam]])
    assert sp.expand((A21 - lam * sp.eye(3)).det()) == sp.expand((3 - lam) * m21.det())
    assert sp.expand(m21.det()) == sp.expand((1 - lam)**2)
    R['e21_m'] = L(m21)

    # 10.2.2 parametro: lambda=2 autovalore di [[1,k],[2,3]]
    k = sp.Symbol('k')
    Ak = sp.Matrix([[1, k], [2, 3]])
    d2 = (Ak - 2 * sp.eye(2)).det()
    assert sp.expand(d2) == -1 - 2 * k and sp.solve(d2, k) == [sp.Rational(-1, 2)]
    A22 = Ak.subs(k, sp.Rational(-1, 2))
    assert pc(A22) == sp.expand((lam - 2)**2)
    assert (A22 - 2 * sp.eye(2)).rank() == 1
    R['e22_A'], R['e22_A2'] = L(Ak), L(A22)
    R['e22_AmI'] = L(A22 - 2 * sp.eye(2))

    # 10.3.1 parametro, autovalore regolare
    kk = sp.Symbol('k')
    A31 = sp.Matrix([[2, kk, 1], [0, 2, 0], [0, 0, 3]])
    assert pc(A31) == sp.expand((2 - lam)**2 * (3 - lam))
    N31 = A31 - 2 * sp.eye(3)
    assert N31.subs(kk, 0).rank() == 1 and N31.subs(kk, 5).rank() == 2
    assert N31.subs(kk, 1).rank() == 2
    R['e31_A'], R['e31_N'] = L(A31), L(N31)
    R['e31_N0'] = L(N31.subs(kk, 0))

    # 10.F.1
    AF = sp.Matrix([[1, kk, 0], [0, 1, 0], [1, 1, 3]])
    assert pc(AF) == sp.expand((1 - lam)**2 * (3 - lam))
    mF = sp.Matrix([[1 - lam, 0], [1, 3 - lam]])
    assert sp.expand((AF - lam * sp.eye(3)).det()) == sp.expand((1 - lam) * mF.det())
    NF = AF - sp.eye(3)
    assert NF.subs(kk, 3).rank() == 2 and NF.subs(kk, -2).rank() == 2 and NF.subs(kk, 0).rank() == 1
    NF3 = AF - 3 * sp.eye(3)
    assert NF3.subs(kk, 0).rank() == 2 and NF3.subs(kk, 7).rank() == 2
    R['eF_A'], R['eF_N'], R['eF_m'] = L(AF), L(NF), L(mF)
    AF0 = AF.subs(kk, 0)
    NF0 = AF0 - sp.eye(3)
    KF1 = [sp.Matrix([-1, 1, 0]), sp.Matrix([-2, 0, 1])]
    for b in KF1:
        assert NF0 * b == sp.zeros(3, 1)
    assert len(kerbasis(NF0)) == 2
    NF03 = AF0 - 3 * sp.eye(3)
    KF3 = [sp.Matrix([0, 0, 1])]
    assert NF03 * KF3[0] == sp.zeros(3, 1) and NF03.rank() == 2
    S = sp.Matrix.hstack(KF1[0], KF1[1], KF3[0])
    D = sp.diag(1, 1, 3)
    assert S.det() != 0 and S.inv() * AF0 * S == D
    assert AF0.det() == 3
    R['eF_A0'], R['eF_N0'], R['eF_N03'] = L(AF0), L(NF0), L(NF03)
    R['eF_k1a'], R['eF_k1b'], R['eF_k3'] = vec(*KF1[0]), vec(*KF1[1]), vec(*KF3[0])
    R['eF_S'], R['eF_D'], R['eF_Si'] = L(S), L(D), L(S.inv())
    R['eF_detS'] = sp.latex(S.det())

    # 10.R.1 ripasso (tappa 9): det e Binet
    assert A.det() == 3 and (A * A).det() == 9 and A.det()**2 == 9
    R['eR_detA'] = sp.latex(detA)

    # 10.e.1 / 10.e.2 / 10.e.3
    A3 = sp.Matrix([[1, 2], [2, 4]])
    assert pc(A3) == lam**2 - 5 * lam and set(sp.roots(pc(A3), lam)) == {0, 5}
    _, K0 = autospazio(A3, 0)
    _, K5b = autospazio(A3, 5)
    assert K0 == [sp.Matrix([-2, 1])] and K5b == [sp.Matrix([1, 2])]
    R['e3_A'], R['e3_k0'], R['e3_k5'] = L(A3), vec(*K0[0]), vec(*K5b[0])

    # c.4: dim autospazio = n - r
    assert 5 - 3 == 2
    return R
