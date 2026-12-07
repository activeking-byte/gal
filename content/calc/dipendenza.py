"""Tappa 6: dipendenza lineare, basi, rango, rango piu nullita."""
import sympy as sp
from util import L, aug, vec, is_echelon

x, y, z = sp.symbols('x y z')


def ero(A, ops):
    """Applica operazioni di riga [(tipo, i, j, c)] (0-indicizzate): 'add' Ri -> Ri + c Rj, 'swap' Ri <-> Rj."""
    A = sp.Matrix(A)
    for op in ops:
        if op[0] == 'add':
            _, i, j, c = op
            A[i, :] = A[i, :] + c * A[j, :]
        else:
            _, i, j = op
            r = A[i, :].copy(); A[i, :] = A[j, :]; A[j, :] = r
    return A


def pivots(U):
    return [next(j for j in range(U.cols) if U[i, j] != 0) for i in range(U.rows) if any(e != 0 for e in U.row(i))]


def prim(v):
    """Vettore intero primitivo (per le basi del nucleo)."""
    v = sp.Matrix(v)
    m = sp.ilcm(*[sp.fraction(e)[1] for e in v])
    v = v * m
    g = sp.igcd(*[int(e) for e in v])
    return v / g


def calc():
    R = {}

    # ------------------------------------------------------------ CAPIRE
    # Definizione: tre vettori di R^3 dipendenti
    u1, u2, u3 = sp.Matrix([1, 2, 0]), sp.Matrix([2, 1, -1]), sp.Matrix([4, 5, -1])
    assert 2 * u1 + 1 * u2 - 1 * u3 == sp.zeros(3, 1)
    assert sp.Matrix.hstack(u1, u2).rank() == 2
    R['c_u1'], R['c_u2'], R['c_u3'] = vec(*u1), vec(*u2), vec(*u3)

    # Corollario: due vettori
    a1, a2, a3 = sp.Matrix([2, 1, 3]), sp.Matrix([6, 3, 9]), sp.Matrix([3, 1, 2])
    assert a2 == 3 * a1
    assert sp.Matrix.hstack(a1, a3).rank() == 2
    R['c_a1'], R['c_a2'], R['c_a3'] = vec(*a1), vec(*a2), vec(*a3)

    # Indipendenza in K^m via rango: v1, v2, v3 in R^4 con v3 = 2 v1 + v2
    w1, w2, w3 = sp.Matrix([1, 0, 2, 1]), sp.Matrix([0, 1, 1, 1]), sp.Matrix([2, 1, 5, 3])
    assert w3 == 2 * w1 + w2
    Aw = sp.Matrix.hstack(w1, w2, w3)
    Uw = ero(Aw, [('add', 2, 0, -2), ('add', 3, 0, -1), ('add', 2, 1, -1), ('add', 3, 1, -1)])
    assert Uw == sp.Matrix([[1, 0, 2], [0, 1, 1], [0, 0, 0], [0, 0, 0]]) and is_echelon(Uw)
    assert Aw.rank() == 2 == Uw.rank() < 3
    R['c_w1'], R['c_w2'], R['c_w3'] = vec(*w1), vec(*w2), vec(*w3)
    R['c_Aw'], R['c_Uw'] = L(Aw), L(Uw)

    # Base del nucleo: A 2x4
    Ak = sp.Matrix([[1, 1, 0, 2], [1, 1, 1, 3]])
    Uk = ero(Ak, [('add', 1, 0, -1)])
    assert Uk == sp.Matrix([[1, 1, 0, 2], [0, 0, 1, 1]]) and pivots(Uk) == [0, 2]
    k1, k2 = sp.Matrix([-1, 1, 0, 0]), sp.Matrix([-2, 0, -1, 1])   # x2=1,x4=0 ; x2=0,x4=1
    assert Ak * k1 == sp.zeros(2, 1) and Ak * k2 == sp.zeros(2, 1)
    assert len(Ak.nullspace()) == 2 and Ak.rank() == 2 and Ak.cols - Ak.rank() == 2
    assert sp.Matrix.hstack(k1, k2).rank() == 2
    R['c_Ak'], R['c_Uk'], R['c_k1'], R['c_k2'] = L(Ak), L(Uk), vec(*k1), vec(*k2)

    # Colonne pivot: bisogna prendere le colonne di A, non di U
    Ap = sp.Matrix([[1, 2, 0], [1, 2, 1], [1, 2, 2]])
    Up = ero(Ap, [('add', 1, 0, -1), ('add', 2, 0, -1), ('add', 2, 1, -2)])
    assert Up == sp.Matrix([[1, 2, 0], [0, 0, 1], [0, 0, 0]]) and pivots(Up) == [0, 2]
    p1, p3 = Ap[:, 0], Ap[:, 2]
    assert Ap.rank() == 2
    # (1,0,0) e (0,1,0)... le colonne pivot di U NON stanno in Col(A):
    assert sp.Matrix.hstack(Ap, sp.Matrix([1, 0, 0])).rank() == 3
    assert sp.Matrix.hstack(Ap, Up[:, 2]).rank() == 3       # (0,1,0)
    R['c_Ap'], R['c_Up'], R['c_p1'], R['c_p3'] = L(Ap), L(Up), vec(*p1), vec(*p3)
    R['c_e1'], R['c_e2'] = vec(1, 0, 0), vec(0, 1, 0)

    # Col(A) e Row(A)
    Ac = sp.Matrix([[1, 2, 0, 3], [2, 4, 1, 4]])
    assert Ac.rank() == 2 and Ac.T.rank() == 2
    R['c_Ac'] = L(Ac)
    Ar = sp.Matrix([[1, 3, 5], [2, 6, 10]])
    assert Ar.rank() == 1
    R['c_Ar'] = L(Ar)

    # Rango di una mappa: L(x,y,z)=(x+y, x+z, y-z)  (la riga 3 = riga1 - riga2)
    Lm = sp.Matrix([[1, 1, 0], [1, 0, 1], [0, 1, -1]])
    assert Lm.rank() == 2 and Lm.cols - Lm.rank() == 1
    Um = ero(Lm, [('add', 1, 0, -1), ('add', 2, 1, 1)])
    assert Um == sp.Matrix([[1, 1, 0], [0, -1, 1], [0, 0, 0]]) and is_echelon(Um)
    R['c_Lm'], R['c_Um'] = L(Lm), L(Um)
    kv = prim(Lm.nullspace()[0])
    if kv[0] < 0:
        kv = -kv
    assert kv == sp.Matrix([1, -1, -1]) and Lm * kv == sp.zeros(3, 1)
    R['c_kv'] = vec(*kv)

    # Esempio rango+nullita: A 3x4 di rango 3
    Ar3 = sp.Matrix([[1, 1, 1, 1], [1, 2, 2, 2], [1, 2, 3, 3]])
    Ur3 = ero(Ar3, [('add', 1, 0, -1), ('add', 2, 0, -1), ('add', 2, 1, -1)])
    assert Ur3 == sp.Matrix([[1, 1, 1, 1], [0, 1, 1, 1], [0, 0, 1, 1]])
    assert Ar3.rank() == 3 and Ar3.cols - Ar3.rank() == 1
    R['c_Ar3'], R['c_Ur3'] = L(Ar3), L(Ur3)

    # ------------------------------------------------------------ VEDERE 1: L: P2 -> R^3
    # L(p) = (p(1), p'(1), 2p(0)+p'(0))
    t = sp.symbols('t')
    cols = []
    for k in range(3):
        p = t ** k
        cols.append(sp.Matrix([p.subs(t, 1), sp.diff(p, t).subs(t, 1), 2 * p.subs(t, 0) + sp.diff(p, t).subs(t, 0)]))
    A = sp.Matrix.hstack(*cols)
    assert A == sp.Matrix([[1, 1, 1], [0, 1, 2], [2, 1, 0]])
    R['v_A'] = L(A)
    for k in range(3):
        R['v_L%d' % k] = vec(*cols[k])
    U = ero(A, [('add', 2, 0, -2), ('add', 2, 1, 1)])
    assert U == sp.Matrix([[1, 1, 1], [0, 1, 2], [0, 0, 0]]) and is_echelon(U) and pivots(U) == [0, 1]
    assert A.rank() == 2
    R['v_Ar1'] = L(ero(A, [('add', 2, 0, -2)]))
    R['v_U'] = L(U)
    assert cols[2] == 2 * cols[1] - cols[0]
    A2 = sp.Matrix.hstack(cols[0], cols[1])
    R['v_A2'] = L(A2)
    uu = sp.Matrix([1, -1, 3])
    sol = A2.gauss_jordan_solve(uu)[0]
    assert sol == sp.Matrix([2, -1]) and A2 * sol == uu
    Au = sp.Matrix.hstack(A2, uu)
    assert Au.rank() == 2 == A2.rank()
    Au_r = ero(Au, [('add', 2, 0, -2), ('add', 2, 1, 1)])
    assert Au_r == sp.Matrix([[1, 1, 1], [0, 1, -1], [0, 0, 0]])
    R['v_u'], R['v_Au'], R['v_Aur'] = vec(*uu), aug(A2, uu), aug(Au_r[:, :2], Au_r[:, 2])
    ww = sp.Matrix([1, 0, 0])
    Aw_ = sp.Matrix.hstack(A2, ww)
    assert Aw_.rank() == 3
    Aw_r = ero(Aw_, [('add', 2, 0, -2), ('add', 2, 1, 1)])
    assert Aw_r == sp.Matrix([[1, 1, 1], [0, 1, 0], [0, 0, -2]])
    R['v_w'], R['v_Aw'], R['v_Awr'] = vec(*ww), aug(A2, ww), aug(Aw_r[:, :2], Aw_r[:, 2])
    # nucleo
    kk = A.nullspace()
    assert len(kk) == 1
    kk = prim(kk[0])
    assert kk == sp.Matrix([1, -2, 1]) and A * kk == sp.zeros(3, 1)
    R['v_k'] = vec(*kk)
    # polinomio 1 - 2x + x^2 = (x-1)^2
    q = 1 - 2 * t + t ** 2
    assert sp.expand((t - 1) ** 2) == q
    assert (q.subs(t, 1), sp.diff(q, t).subs(t, 1), 2 * q.subs(t, 0) + sp.diff(q, t).subs(t, 0)) == (0, 0, 0)
    assert A.rank() + len(A.nullspace()) == A.cols == 3

    # ------------------------------------------------------------ VEDERE 2: equazione cartesiana di un piano
    r0, uv, vv = sp.Matrix([1, -1, 2]), sp.Matrix([1, 2, 1]), sp.Matrix([0, 1, -1])
    Ap2 = sp.Matrix.hstack(uv, vv)
    assert Ap2.rank() == 2
    b = sp.Matrix([x, y, z]) - r0
    M = sp.Matrix.hstack(Ap2, b)
    M1 = ero(M, [('add', 1, 0, -2), ('add', 2, 0, -1)])
    M2 = ero(M1, [('add', 2, 1, 1)])
    assert sp.simplify(M2[2, 2] - (-3 * x + y + z + 2)) == 0
    assert M2[2, 0] == 0 and M2[2, 1] == 0
    R['v2_r0'], R['v2_u'], R['v2_v'] = vec(*r0), vec(*uv), vec(*vv)
    R['v2_A'] = L(Ap2)
    R['v2_b'] = L(b)
    R['v2_M'] = aug(Ap2, b)
    R['v2_M1'] = aug(M1[:, :2], M1[:, 2])
    R['v2_M2'] = aug(M2[:, :2], M2[:, 2])
    R['v2_eq'] = r'-3x+y+z=-2'
    R['v2_eq2'] = r'3x-y-z=2'
    # verifica: r0, r0+u, r0+v, r0+u+v soddisfano l'equazione
    for P in (r0, r0 + uv, r0 + vv, r0 + 2 * uv - 5 * vv):
        assert -3 * P[0] + P[1] + P[2] == -2
    # metodo 1: ker(A^T)
    nT = prim(Ap2.T.nullspace()[0])
    assert list(nT) in ([-3, 1, 1], [3, -1, -1])
    R['v2_AT'] = L(Ap2.T)
    # punto di prova
    Pt = sp.Matrix([2, 1, 4])
    assert -3 * Pt[0] + Pt[1] + Pt[2] == -1 != -2     # non appartiene
    Pt2 = r0 + 2 * uv - 5 * vv
    R['v2_P'], R['v2_P2'] = vec(*Pt), vec(*Pt2)
    assert sp.Matrix.hstack(Ap2, Pt - r0).rank() == 3
    assert sp.Matrix.hstack(Ap2, Pt2 - r0).rank() == 2

    # ------------------------------------------------------------ ALLENARSI
    # 06.0.1 multiplo
    m1, m2 = sp.Matrix([1, 2, -1]), sp.Matrix([3, 6, -3])
    assert m2 == 3 * m1
    R['e01_a'], R['e01_b'] = vec(*m1), vec(*m2)

    # 06.1.1 rango di tre vettori in R^3 con v3 = 2 v1 + 3 v2
    f1, f2 = sp.Matrix([1, 2, 0]), sp.Matrix([0, 1, 1])
    f3 = 2 * f1 + 3 * f2
    assert f3 == sp.Matrix([2, 7, 3])
    Af = sp.Matrix.hstack(f1, f2, f3)
    # controllo riga per riga
    Af1 = ero(Af, [('add', 1, 0, -2)])
    assert Af1 == sp.Matrix([[1, 0, 2], [0, 1, 3], [0, 1, 3]])
    Af2 = ero(Af1, [('add', 2, 1, -1)])
    assert Af2 == sp.Matrix([[1, 0, 2], [0, 1, 3], [0, 0, 0]]) and is_echelon(Af2)
    assert Af.rank() == 2
    R['e11_f1'], R['e11_f2'], R['e11_f3'] = vec(*f1), vec(*f2), vec(*f3)
    R['e11_A'], R['e11_A1'], R['e11_A2'] = L(Af), L(Af1), L(Af2)

    # 06.1.2 base di uno span in R^4: pivot columns
    s1, s2, s3, s4 = sp.Matrix([1, 0, 2, 1]), sp.Matrix([0, 1, 1, -1]), sp.Matrix([1, 1, 3, 0]), sp.Matrix([2, 1, 0, 1])
    assert s3 == s1 + s2
    As = sp.Matrix.hstack(s1, s2, s3, s4)
    As1 = ero(As, [('add', 2, 0, -2), ('add', 3, 0, -1)])
    As2 = ero(As1, [('add', 2, 1, -1), ('add', 3, 1, 1)])
    As3 = ero(As2, [('add', 3, 2, 1)])
    assert As1 == sp.Matrix([[1, 0, 1, 2], [0, 1, 1, 1], [0, 1, 1, -4], [0, -1, -1, -1]])
    assert As2 == sp.Matrix([[1, 0, 1, 2], [0, 1, 1, 1], [0, 0, 0, -5], [0, 0, 0, 0]])
    assert is_echelon(As2) and pivots(As2) == [0, 1, 3] and As.rank() == 3
    R['e12_s1'], R['e12_s2'], R['e12_s3'], R['e12_s4'] = vec(*s1), vec(*s2), vec(*s3), vec(*s4)
    R['e12_A'], R['e12_A1'], R['e12_A2'] = L(As), L(As1), L(As2)

    # 06.1.3 polinomi in P2: q1 = 1 + x, q2 = x + x^2, q3 = 1 + x^2: coordinate e rango
    Q = sp.Matrix([[1, 0, 1], [1, 1, 0], [0, 1, 1]])       # colonne = coordinate (1,x,x^2)
    Q1 = ero(Q, [('add', 1, 0, -1)])
    assert Q1 == sp.Matrix([[1, 0, 1], [0, 1, -1], [0, 1, 1]])
    assert Q.rank() == 3 and Q.det() == 2
    Q2b = ero(Q1, [('add', 2, 1, -1)])
    assert Q2b == sp.Matrix([[1, 0, 1], [0, 1, -1], [0, 0, 2]]) and is_echelon(Q2b)
    R['e13_Q'], R['e13_Q1'], R['e13_Q2'] = L(Q), L(Q1), L(Q2b)

    # 06.2.1 nucleo di una matrice 3x5 e rango+nullita
    An = sp.Matrix([[1, 2, 1, 0, 1], [2, 4, 3, 1, 0], [1, 2, 2, 1, -1]])
    An1 = ero(An, [('add', 1, 0, -2), ('add', 2, 0, -1)])
    An2 = ero(An1, [('add', 2, 1, -1)])
    assert An1 == sp.Matrix([[1, 2, 1, 0, 1], [0, 0, 1, 1, -2], [0, 0, 1, 1, -2]])
    assert An2 == sp.Matrix([[1, 2, 1, 0, 1], [0, 0, 1, 1, -2], [0, 0, 0, 0, 0]]) and is_echelon(An2)
    assert An.rank() == 2 and pivots(An2) == [0, 2]
    # libere x2=s, x4=t, x5=u: x3 = -t + 2u ; x1 = -2s - x3 - x5 = -2s + t - 2u - u = -2s + t - 3u
    n1, n2, n3 = sp.Matrix([-2, 1, 0, 0, 0]), sp.Matrix([1, 0, -1, 1, 0]), sp.Matrix([-3, 0, 2, 0, 1])
    for nv in (n1, n2, n3):
        assert An * nv == sp.zeros(3, 1)
    assert sp.Matrix.hstack(n1, n2, n3).rank() == 3 and len(An.nullspace()) == 3
    R['e21_A'], R['e21_A1'], R['e21_A2'] = L(An), L(An1), L(An2)
    R['e21_n1'], R['e21_n2'], R['e21_n3'] = vec(*n1), vec(*n2), vec(*n3)

    # 06.2.2 L: P2 -> R^2, L(p) = (p(0)+p(1), p'(1))
    cc = []
    for k in range(3):
        p = t ** k
        cc.append(sp.Matrix([p.subs(t, 0) + p.subs(t, 1), sp.diff(p, t).subs(t, 1)]))
    AL = sp.Matrix.hstack(*cc)
    assert AL == sp.Matrix([[2, 1, 1], [0, 1, 2]]) and is_echelon(AL)
    assert AL.rank() == 2 and len(AL.nullspace()) == 1
    qk = 1 - 4 * t + 2 * t ** 2
    assert (qk.subs(t, 0) + qk.subs(t, 1), sp.diff(qk, t).subs(t, 1)) == (0, 0)
    R['e22_A'] = L(AL)
    R['e22_c0'], R['e22_c1'], R['e22_c2'] = vec(*cc[0]), vec(*cc[1]), vec(*cc[2])
    R['e22_kv'] = vec(1, -4, 2)
    assert AL * sp.Matrix([1, -4, 2]) == sp.zeros(2, 1)

    # 06.3.1 parametro: v1=(1,0,1), v2=(1,1,2), v3=(0,1,k)
    kpar = sp.symbols('k')
    Ak3 = sp.Matrix([[1, 1, 0], [0, 1, 1], [1, 2, kpar]])
    assert sp.expand(Ak3.det() - (kpar - 1)) == 0
    A31 = Ak3.subs(kpar, 1)
    assert A31.rank() == 2
    A30 = Ak3.subs(kpar, 0)
    assert A30.rank() == 3
    S1 = ero(Ak3, [('add', 2, 0, -1)])
    S2 = ero(S1, [('add', 2, 1, -1)])
    assert sp.simplify(S2 - sp.Matrix([[1, 1, 0], [0, 1, 1], [0, 0, kpar - 1]])) == sp.zeros(3, 3)
    R['e31_A'] = L(Ak3)
    R['e31_S1'], R['e31_S2'] = L(S1), L(S2)
    R['e31_A1'] = L(A31)
    # per k=1: v3 = (0,1,1); colonne v1=(1,0,1), v2=(1,1,2), v3=(0,1,1): v2 = v1 + v3
    assert A31[:, 1] == A31[:, 0] + A31[:, 2]

    # 06.F.1  L: R^4 -> R^3
    AF = sp.Matrix([[1, 2, 0, 1], [0, 1, 1, -1], [1, 3, 1, 0]])
    AF1 = ero(AF, [('add', 2, 0, -1)])
    AF2 = ero(AF1, [('add', 2, 1, -1)])
    assert AF1 == sp.Matrix([[1, 2, 0, 1], [0, 1, 1, -1], [0, 1, 1, -1]])
    assert AF2 == sp.Matrix([[1, 2, 0, 1], [0, 1, 1, -1], [0, 0, 0, 0]]) and is_echelon(AF2)
    assert AF.rank() == 2 and pivots(AF2) == [0, 1]
    kF1, kF2 = sp.Matrix([2, -1, 1, 0]), sp.Matrix([-3, 1, 0, 1])
    assert AF * kF1 == sp.zeros(3, 1) and AF * kF2 == sp.zeros(3, 1)
    assert sp.Matrix.hstack(kF1, kF2).rank() == 2 and len(AF.nullspace()) == 2
    cF1, cF2 = AF[:, 0], AF[:, 1]
    assert cF1 == sp.Matrix([1, 0, 1]) and cF2 == sp.Matrix([2, 1, 3])
    # equazione cartesiana dell'immagine: x + y - z = 0
    for c in range(4):
        assert AF[0, c] + AF[1, c] - AF[2, c] == 0
    nF = prim(AF.T.nullspace()[0])
    assert list(nF) in ([1, 1, -1], [-1, -1, 1])
    AFT = AF.T
    R['eF_A'], R['eF_A1'], R['eF_A2'] = L(AF), L(AF1), L(AF2)
    R['eF_k1'], R['eF_k2'] = vec(*kF1), vec(*kF2)
    R['eF_c1'], R['eF_c2'] = vec(*cF1), vec(*cF2)
    R['eF_AT'] = L(AFT)
    # (d) b = (1,2,k) in im(L) <=> k = 3
    kk_ = sp.symbols('kk')
    bF = sp.Matrix([1, 2, kk_])
    assert sp.solve(bF[0] + bF[1] - bF[2], kk_) == [3]
    bF3 = sp.Matrix([1, 2, 3])
    pF = sp.Matrix([-3, 2, 0, 0])
    assert AF * pF == bF3
    R['eF_b'] = vec(1, 2, 3)
    R['eF_p'] = vec(*pF)
    AFb = sp.Matrix.hstack(AF, bF3)
    AFb1 = ero(AFb, [('add', 2, 0, -1)])
    AFb2 = ero(AFb1, [('add', 2, 1, -1)])
    assert AFb2 == sp.Matrix([[1, 2, 0, 1, 1], [0, 1, 1, -1, 2], [0, 0, 0, 0, 0]])
    assert AFb.rank() == 2 == AF.rank()
    R['eF_Ab'], R['eF_Ab2'] = aug(AF, bF3), aug(AFb2[:, :4], AFb2[:, 4])
    bF4 = sp.Matrix([1, 2, 4])
    assert sp.Matrix.hstack(AF, bF4).rank() == 3
    R['eF_b4'] = vec(1, 2, 4)
    # soluzioni generali: p + s k1 + t k2 ; verifica
    for s_ in (0, 1, -2):
        for t_ in (0, 3):
            assert AF * (pF + s_ * kF1 + t_ * kF2) == bF3
    assert AF.rank() + len(AF.nullspace()) == AF.cols == 4

    # 06.R.1  ripasso tappa 5: rango invariante per cambio di base
    AR = sp.Matrix([[1, 2], [2, 4]])
    SR = sp.Matrix([[1, 1], [2, 3]])
    assert SR.rank() == 2 and SR.det() == 1
    SRi = SR.inv()
    assert SRi == sp.Matrix([[3, -1], [-2, 1]])
    AR_t = SRi * AR * SR
    ARS = AR * SR
    assert ARS == sp.Matrix([[5, 7], [10, 14]])
    assert AR_t == sp.Matrix([[5, 7], [0, 0]])
    R['eR_A'], R['eR_S'], R['eR_Si'] = L(AR), L(SR), L(SRi)
    R['eR_AS'], R['eR_At'] = L(ARS), L(AR_t)
    assert AR_t.rank() == 1 and AR.rank() == 1
    kR = prim(AR.nullspace()[0])
    kRt = prim(AR_t.nullspace()[0])
    assert SR * kRt == kR or SR * kRt == -kR
    R['eR_k'], R['eR_kt'] = vec(*kR), vec(*kRt)

    return R
