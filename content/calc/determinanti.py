"""Tappa 9: determinanti, Laplace, Binet, Cramer, Kronecker, matrici simili, determinante come area."""
import itertools
import sympy as sp
from util import L, aug, vec


def D(M):
    """Determinante scritto con le barre verticali."""
    M = sp.Matrix(M)
    righe = [' & '.join(sp.latex(e) for e in M.row(i)) for i in range(M.rows)]
    return r'\begin{vmatrix}' + r' \\ '.join(righe) + r'\end{vmatrix}'


def minor(M, i, j):
    """Minore complementare (indici da 1)."""
    M = sp.Matrix(M)
    return M.minor_submatrix(i - 1, j - 1)


def cof(M, i, j):
    return (-1) ** (i + j) * minor(M, i, j).det()


def cofmat(M):
    M = sp.Matrix(M)
    return sp.Matrix(M.rows, M.cols, lambda i, j: cof(M, i + 1, j + 1))


def pr(x):
    """Numero tra parentesi se negativo."""
    return '(%s)' % sp.latex(x) if x < 0 else sp.latex(x)


def calc():
    R = {}

    # ---------- Capire ----------
    # 2x2
    M2 = sp.Matrix([[3, 1], [2, 4]])
    assert M2.det() == 10 and 3 * 4 - 1 * 2 == 10
    R['c_M2'], R['c_dM2'] = D(M2), sp.latex(M2.det())

    # calcolo con il MEG
    E0 = sp.Matrix([[0, 1, 2], [2, 4, 2], [1, 3, 5]])
    E1 = E0.copy(); E1.row_swap(0, 1)                  # R1 <-> R2   (segno -)
    E2 = E1.copy(); E2[0, :] = E1[0, :] / 2            # R1 -> 1/2 R1  (det E1 = 2 det E2)
    E3 = E2.copy(); E3[2, :] = E2[2, :] - E2[0, :]     # R3 -> R3 - R1
    E4 = E3.copy(); E4[2, :] = E3[2, :] - E3[1, :]     # R3 -> R3 - R2
    assert E1.det() == -E0.det() and E1.det() == 2 * E2.det() and E2.det() == E3.det() == E4.det()
    assert E4 == sp.Matrix([[1, 2, 1], [0, 1, 2], [0, 0, 2]]) and E4.det() == 2
    assert E0.det() == -4 and E0.det() == -2 * E4.det()
    for k, M in enumerate([E0, E1, E2, E3, E4]):
        R['c_E%d' % k] = D(M)
    R['c_dE'] = sp.latex(E0.det())
    R['c_pE'] = r'1\cdot1\cdot2=2'

    # det(lambda A) = lambda^n det A
    A3 = sp.Matrix([[1, 2, 0], [0, 1, 3], [2, 0, 1]])
    assert A3.det() == 13 and (2 * A3).det() == 8 * 13 == 104
    R['c_A3'], R['c_dA3'], R['c_d2A3'] = L(A3), '13', '104'

    # det(A+B) != det A + det B
    assert sp.eye(2).det() + sp.eye(2).det() == 2 and (sp.eye(2) + sp.eye(2)).det() == 4

    # Sarrus
    SA = sp.Matrix([[1, 2, 0], [3, 1, 2], [0, 2, 1]])
    a, b, c = SA[0, :]
    d, e, f = SA[1, :]
    g, h, i = SA[2, :]
    plus = [a * e * i, b * f * g, c * d * h]
    minus = [c * e * g, b * d * i, a * f * h]
    assert sum(plus) - sum(minus) == SA.det() == -9
    R['c_SA'] = D(SA)
    R['c_sarr'] = '+'.join(str(x) for x in plus) + '-' + '-'.join(str(x) for x in minus) + '=' + str(SA.det())

    # trasposta e colonne
    T = sp.Matrix([[1, 2, 3], [0, 2, 0], [3, 2, 1]])
    assert T.det() == T.T.det() == -16
    R['c_T'], R['c_dT'] = D(T), sp.latex(T.det())

    # colonna multipla di un'altra
    Pm = sp.Matrix([[1, 3, 2], [2, 6, 5], [4, 12, 1]])
    assert Pm[:, 1] == 3 * Pm[:, 0] and Pm.det() == 0
    R['c_Pm'] = D(Pm)

    # cofattore
    LA = sp.Matrix([[1, 2, 3], [4, 5, 6], [7, 8, 10]])
    assert LA.det() == -3
    mn = minor(LA, 2, 1)
    assert mn == sp.Matrix([[2, 3], [8, 10]]) and mn.det() == -4 and cof(LA, 2, 1) == 4
    R['c_LA'], R['c_LA21'], R['c_mLA21'], R['c_CLA21'] = L(LA), L(mn), sp.latex(mn.det()), sp.latex(cof(LA, 2, 1))
    # scacchiera dei segni
    R['c_segni'] = r'\begin{bmatrix}+&-&+\\ -&+&-\\ +&-&+\end{bmatrix}'
    assert all((-1) ** (r + s) == (1 if r + s in (0, 2, 4) else -1) for r in range(3) for s in range(3))

    # sviluppo di Laplace con molti zeri (4x4), lungo la seconda colonna
    Q = sp.Matrix([[1, 0, 2, 0], [3, 1, 0, 0], [0, 2, 1, 4], [1, 0, 0, 2]])
    detQ = Q.det()
    C22, C32 = cof(Q, 2, 2), cof(Q, 3, 2)
    assert Q[0, 1] == 0 and Q[3, 1] == 0
    assert Q[1, 1] * C22 + Q[2, 1] * C32 == detQ                      # colonna 2
    assert sum(Q[1, j] * cof(Q, 2, j + 1) for j in range(4)) == detQ  # riga 2 (anche vale)
    R['c_Q'], R['c_dQ'] = D(Q), sp.latex(detQ)
    R['c_C22'], R['c_C32'] = sp.latex(C22), sp.latex(C32)
    R['c_Q22'], R['c_Q32'] = D(minor(Q, 2, 2)), D(minor(Q, 3, 2))
    R['c_dQ22'], R['c_dQ32'] = sp.latex(minor(Q, 2, 2).det()), sp.latex(minor(Q, 3, 2).det())

    # Binet: BA^{-1} = C
    Bm = sp.Matrix([[1, 2, 3], [0, 4, 5], [0, 0, 6]])
    Cm = sp.Matrix([[1, 0, 0], [1, 2, 0], [1, 2, 3]])
    Am = Cm.inv() * Bm
    assert Bm * Am.inv() == Cm
    assert Bm.det() == 24 and Cm.det() == 6 and Am.det() == 4
    R['c_Bb'], R['c_Cb'] = L(Bm), L(Cm)
    R['c_dBb'], R['c_dCb'], R['c_dAb'] = '24', '6', '4'

    # q: A e A^{-1}: det
    Fib = sp.Matrix([[1, 1], [1, 0]])
    F5 = Fib ** 5
    assert F5 == sp.Matrix([[8, 5], [5, 3]]) and F5.det() == (Fib.det()) ** 5 == -1
    R['c_Fib'], R['c_F5'] = L(Fib), L(F5)

    # simili: I e [[1,1],[0,1]] stesso det ma non simili
    U = sp.Matrix([[1, 1], [0, 1]])
    assert U.det() == 1 == sp.eye(2).det()
    S0 = sp.Matrix([[1, 2], [3, 5]])
    assert S0.inv() * sp.eye(2) * S0 == sp.eye(2)   # la sola matrice simile a I e I
    R['c_U'] = L(U)

    # Kronecker: controesempio sull'ipotesi "tutti" gli orlati
    K1 = sp.Matrix([[1, 2, 0], [3, 6, 1]])
    assert K1[0, 0] == 1
    o12 = K1[:, [0, 1]].det()
    o13 = K1[:, [0, 2]].det()
    assert o12 == 0 and o13 == 1 and K1.rank() == 2
    R['c_K1'], R['c_o12'], R['c_o13'] = L(K1), D(K1[:, [0, 1]]), D(K1[:, [0, 2]])

    # Area: parallelogramma e triangolo
    u, v = sp.Matrix([4, 1]), sp.Matrix([1, 3])
    Puv = sp.Matrix.hstack(u, v)
    assert Puv.det() == 11
    Pp, Qp, Rp = sp.Matrix([0, 1]), sp.Matrix([4, 2]), sp.Matrix([1, 4])
    assert Qp - Pp == u and Rp - Pp == v
    assert sp.Rational(1, 2) * abs(Puv.det()) == sp.Rational(11, 2)
    R['c_u'], R['c_v'], R['c_Puv'] = vec(*u), vec(*v), D(Puv)
    R['c_dPuv'] = '11'
    R['c_areaT'] = r'\frac{11}{2}'
    # v ottenuto ruotando u in senso antiorario (11>0): verifica con il prodotto u1 v2 - u2 v1 e l'angolo
    assert u[0] * v[1] - u[1] * v[0] > 0
    Pvu = sp.Matrix.hstack(v, u)
    assert Pvu.det() == -11
    R['c_Pvu'], R['c_dPvu'] = D(Pvu), '-11'

    # endomorfismo: det indipendente dalla base (come in tappa 5)
    Ae = sp.Matrix([[3, 1], [1, 3]])
    Se = sp.Matrix([[1, 1], [1, -1]])
    At = Se.inv() * Ae * Se
    assert At == sp.diag(4, 2) and Ae.det() == At.det() == 8
    R['c_Ae'], R['c_Se'], R['c_At'] = L(Ae), L(Se), L(At)
    R['c_dAe'] = '8'

    # ellisse: immagine del disco unitario con diag(a,b)
    assert sp.diag(3, 2).det() == 6 and sp.pi * 6 == 6 * sp.pi
    R['c_ell'] = r'6\pi'

    # ---------- Vedere: esempio svolto ----------
    V = sp.Matrix([[2, 1, 1], [1, 2, 0], [0, 1, 1]])
    assert V.det() == 4
    V1 = V.copy(); V1.row_swap(0, 1)
    V2 = V1.copy(); V2[1, :] = V1[1, :] - 2 * V1[0, :]
    V3 = V2.copy(); V3.row_swap(1, 2)
    V4 = V3.copy(); V4[2, :] = V3[2, :] + 3 * V3[1, :]
    assert V1.det() == -4 and V2.det() == -4 and V3.det() == 4 and V4.det() == 4
    assert V4 == sp.Matrix([[1, 2, 0], [0, 1, 1], [0, 0, 4]]) and V4[0, 0] * V4[1, 1] * V4[2, 2] == 4
    R['v_A'] = L(V)
    for k, M in enumerate([V, V1, V2, V3, V4]):
        R['v_M%d' % k] = D(M)
    R['v_dA'] = '4'
    # cofattori e inversa
    Cv = cofmat(V)
    Vinv = Cv.T / V.det()
    assert V * Vinv == sp.eye(3) and Vinv == V.inv()
    # verifica di A C^T = det(A) I
    assert V * Cv.T == 4 * sp.eye(3)
    R['v_C'], R['v_CT'], R['v_Ainv'] = L(Cv), L(Cv.T), L(Vinv)
    R['v_ACT'] = L(V * Cv.T)
    # alcuni cofattori scritti per esteso
    R['v_C11'] = D(minor(V, 1, 1)); R['v_c11'] = sp.latex(cof(V, 1, 1))
    R['v_C12'] = D(minor(V, 1, 2)); R['v_c12'] = sp.latex(cof(V, 1, 2))
    R['v_C13'] = D(minor(V, 1, 3)); R['v_c13'] = sp.latex(cof(V, 1, 3))
    assert V[0, :].dot(Cv[0, :]) == 4          # sviluppo lungo la riga 1
    assert V[0, :].dot(Cv[1, :]) == 0          # riga 1 per cofattori della riga 2
    R['v_sv1'] = '+'.join('%s\\cdot%s' % (pr(V[0, j]), pr(Cv[0, j])) for j in range(3)) + '=' + sp.latex(V.det())
    R['v_sv2'] = '+'.join('%s\\cdot%s' % (pr(V[0, j]), pr(Cv[1, j])) for j in range(3)) + '=0'
    assert V[0, 0] * Cv[0, 0] + V[0, 1] * Cv[0, 1] + V[0, 2] * Cv[0, 2] == 4
    # Cramer: A x = b con x = (1,1,2)
    xs = sp.Matrix([1, 1, 2])
    bv = V * xs
    assert list(bv) == [5, 3, 3]
    Dl = []
    for j in range(3):
        Aj = V.copy(); Aj[:, j] = bv
        Dl.append(Aj.det())
        R['v_A%d' % (j + 1)] = D(Aj)
        R['v_d%d' % (j + 1)] = sp.latex(Aj.det())
    assert Dl == [4, 4, 8] and [d / V.det() for d in Dl] == list(xs)
    R['v_b'], R['v_x'] = vec(*bv), vec(*xs)
    R['v_sistema'] = r'\begin{cases}2x+y+z=%s\\ x+2y=%s\\ y+z=%s\end{cases}' % tuple(bv)
    # verifica di A^{-1} b
    assert Vinv * bv == xs

    # Tocca a te: Kronecker
    W = sp.Matrix([[1, 2, 3, 4], [2, 1, 0, -1], [3, 3, 3, 3]])
    assert W.rank() == 2 and W[2, :] == W[0, :] + W[1, :]
    delta = W[:2, :2].det()
    assert delta == -3
    ori = [W[:, [0, 1, j]].det() for j in (2, 3)]
    assert ori == [0, 0]
    R['w_M'] = L(W)
    R['w_delta'] = D(W[:2, :2]); R['w_dd'] = sp.latex(delta)
    R['w_o1'] = D(W[:, [0, 1, 2]]); R['w_o2'] = D(W[:, [0, 1, 3]])
    R['w_base'] = r'\left\{%s,\;%s\right\}' % (vec(*W[:, 0]), vec(*W[:, 1]))
    assert sp.Matrix.hstack(W[:, 0], W[:, 1]).rank() == 2
    assert all(sp.Matrix.hstack(W[:, 0], W[:, 1], W[:, j]).rank() == 2 for j in (2, 3))

    # ---------- Allenarsi ----------
    # 09.0.1 Sarrus
    N0 = sp.Matrix([[2, 0, 1], [1, 3, 2], [1, 1, 4]])
    assert N0.det() == 18
    R['e01_M'] = L(N0)
    R['e01_sol'] = '2\\cdot3\\cdot4+0\\cdot2\\cdot1+1\\cdot1\\cdot1-1\\cdot3\\cdot1-0\\cdot1\\cdot4-2\\cdot2\\cdot1=25-7=18'
    assert 2 * 3 * 4 + 0 * 2 * 1 + 1 * 1 * 1 - 1 * 3 * 1 - 0 * 1 * 4 - 2 * 2 * 1 == 18
    R['e01_d2'] = D(sp.Matrix([[3, -2], [5, 4]]))
    assert sp.Matrix([[3, -2], [5, 4]]).det() == 22

    # 09.1.1 MEG 4x4
    N1 = sp.Matrix([[0, 2, 1, 3], [1, 1, 0, 2], [2, 0, 1, 1], [1, 3, 2, 0]])
    G1 = N1.copy(); G1.row_swap(0, 1)
    G2 = G1.copy(); G2[2, :] = G1[2, :] - 2 * G1[0, :]; G2[3, :] = G1[3, :] - G1[0, :]
    # G2 = [[1,1,0,2],[0,2,1,3],[0,-2,1,-3],[0,2,2,-2]]
    G3 = G2.copy(); G3[2, :] = G2[2, :] + G2[1, :]; G3[3, :] = G2[3, :] - G2[1, :]
    # G3 = [[1,1,0,2],[0,2,1,3],[0,0,2,0],[0,0,1,-5]]
    G4 = G3.copy(); G4[3, :] = G3[3, :] - sp.Rational(1, 2) * G3[2, :]
    assert G1.det() == -N1.det() and G2.det() == G1.det() and G3.det() == G1.det() and G4.det() == G1.det()
    assert G2 == sp.Matrix([[1, 1, 0, 2], [0, 2, 1, 3], [0, -2, 1, -3], [0, 2, 2, -2]])
    assert G3 == sp.Matrix([[1, 1, 0, 2], [0, 2, 1, 3], [0, 0, 2, 0], [0, 0, 1, -5]])
    assert G4 == sp.Matrix([[1, 1, 0, 2], [0, 2, 1, 3], [0, 0, 2, 0], [0, 0, 0, -5]])
    assert G4.is_upper and G4.det() == 1 * 2 * 2 * (-5) == -20 and N1.det() == 20
    R['e11_M'] = L(N1)
    for k, M in enumerate([N1, G1, G2, G3, G4]):
        R['e11_G%d' % k] = D(M)
    R['e11_d'] = '20'

    # 09.1.2 parametro
    k = sp.Symbol('k')
    Bk = sp.Matrix([[1, 2, 1], [2, k, 2], [1, 1, k]])
    dk = sp.factor(Bk.det())
    assert dk == (k - 1) * (k - 4) and sp.solve(Bk.det(), k) in ([1, 4], [4, 1])
    for kv in (1, 4):
        assert Bk.subs(k, kv).rank() < 3
    assert Bk.subs(k, 0).rank() == 3
    R['e12_M'] = L(Bk)
    R['e12_sar'] = sp.latex(sp.expand(Bk.det()))
    R['e12_fat'] = r'(k-1)(k-4)'
    assert sp.expand((k - 1) * (k - 4)) == sp.expand(Bk.det())
    assert sp.expand(Bk.det()) == k ** 2 - 5 * k + 4

    # 09.1.3 cofattore e sviluppo
    N3 = sp.Matrix([[2, 1, 0, 3], [1, 0, 2, 1], [0, 1, 1, 4], [3, 1, 0, 2]])
    c23 = cof(N3, 2, 3)
    m23 = minor(N3, 2, 3)
    assert c23 == -m23.det()
    assert sum(N3[:, 2][r] * cof(N3, r + 1, 3) for r in range(4)) == N3.det()
    R['e13_M'], R['e13_m'], R['e13_dm'], R['e13_c'] = L(N3), L(m23), sp.latex(m23.det()), sp.latex(c23)
    R['e13_det'] = sp.latex(N3.det())
    # sviluppo lungo la colonna 3 (entrate 0,2,1,0)
    R['e13_sv'] = '2\\cdot%s+1\\cdot%s=%s' % (pr(cof(N3, 2, 3)), pr(cof(N3, 3, 3)), N3.det())
    assert 2 * cof(N3, 2, 3) + 1 * cof(N3, 3, 3) == N3.det()
    R['e13_c33'] = sp.latex(cof(N3, 3, 3))

    # 09.2.1 inversa con cofattori
    N4 = sp.Matrix([[1, 2, 1], [0, 1, 2], [1, 0, 3]])
    assert N4.det() == 6
    C4 = cofmat(N4)
    Ni = C4.T / N4.det()
    assert Ni == N4.inv() and N4 * Ni == sp.eye(3)
    R['e21_M'], R['e21_C'], R['e21_CT'], R['e21_inv'] = L(N4), L(C4), L(C4.T), L(Ni)
    R['e21_d'] = '6'
    assert Ni[0, 0] == sp.Rational(1, 2)
    R['e21_x'] = sp.latex(Ni[0, 0])

    # 09.2.2 Cramer
    N5 = sp.Matrix([[1, 1, 0], [2, 1, -1], [0, 1, 3]])
    x5 = sp.Matrix([1, 2, -1])
    b5 = N5 * x5
    assert N5.det() == -2 and list(b5) == [3, 5, -1]
    ds = []
    for j in range(3):
        Aj = N5.copy(); Aj[:, j] = b5
        ds.append(Aj.det())
        R['e22_A%d' % (j + 1)] = D(Aj)
        R['e22_d%d' % (j + 1)] = sp.latex(Aj.det())
    assert [d / N5.det() for d in ds] == list(x5)
    R['e22_sis'] = r'\begin{cases}x+y=%s\\ 2x+y-z=%s\\ y+3z=%s\end{cases}' % tuple(b5)
    R['e22_D'] = D(N5)
    R['e22_dd'] = '-2'
    R['e22_sol'] = vec(*x5)

    # 09.3.1 Binet / simili
    Ab = sp.diag(3, 1, 1, 1)
    Sb = sp.Matrix([[1, 1, 0, 0], [0, 1, 1, 0], [0, 0, 1, 1], [0, 0, 0, 1]])
    Bb = Sb.inv() * sp.diag(-2, 1, 1, 1) * Sb          # simile a diag(-2,1,1,1): det -2
    assert Ab.det() == 3 and Bb.det() == -2
    val = (2 * Ab.inv() * Bb.T * Ab ** 2).det()
    assert val == 2 ** 4 * sp.Rational(1, 3) * (-2) * 9 == -96
    R['e31_val'] = '-96'
    R['e31_calc'] = r'2^4\cdot\frac13\cdot(-2)\cdot3^2=-96'

    # 09.F.1
    kk = sp.Symbol('k')
    Fk = sp.Matrix([[1, 1, kk], [1, kk, 1], [kk, 1, 1]])
    dF = sp.factor(Fk.det())
    assert sp.expand(Fk.det()) == sp.expand(-(kk - 1) ** 2 * (kk + 2))
    R['eF_M'] = L(Fk)
    R['eF_det'] = r'-(k-1)^2(k+2)'
    R['eF_sar'] = sp.latex(sp.expand(Fk.det()))
    F0 = Fk.subs(kk, 0)
    assert F0.det() == -2
    xF = sp.Matrix([1, 2, 1])
    bF = F0 * xF
    assert list(bF) == [3, 2, 3]
    R['eF_A0'], R['eF_b'], R['eF_x'] = L(F0), vec(*bF), vec(*xF)
    R['eF_d0'] = '-2'
    dsF = []
    for j in range(3):
        Aj = F0.copy(); Aj[:, j] = bF
        dsF.append(Aj.det())
        R['eF_A%d' % (j + 1)] = D(Aj)
        R['eF_d%d' % (j + 1)] = sp.latex(Aj.det())
    assert [d / F0.det() for d in dsF] == list(xF)
    # k = 1: rango 1; k = -2: rango 2
    F1 = Fk.subs(kk, 1); F2 = Fk.subs(kk, -2)
    assert F1.rank() == 1 and F2.rank() == 2
    R['eF_A1m'], R['eF_A2m'] = L(F1), L(F2)
    ker2 = F2.nullspace()
    assert len(ker2) == 1 and ker2[0] == sp.Matrix([1, 1, 1])
    R['eF_k2'] = vec(1, 1, 1)
    assert F2 * sp.Matrix([1, 1, 1]) == sp.zeros(3, 1)
    im2 = [F2[:, 0], F2[:, 1]]
    assert sp.Matrix.hstack(*im2).rank() == 2 and sp.Matrix.hstack(*im2, F2[:, 2]).rank() == 2
    dl = F2[:2, :2].det()
    R['eF_delta'], R['eF_dd'] = D(F2[:2, :2]), sp.latex(dl)
    assert dl == -3 and dl != 0
    R['eF_im'] = r'\left\{%s,\;%s\right\}' % (vec(*im2[0]), vec(*im2[1]))
    R['eF_ort'] = L(F2)
    R['eF_o3'] = D(F2)
    # somma delle righe = 0 per k=-2: colonna 3 = -col1 - col2
    assert F2[:, 2] == -F2[:, 0] - F2[:, 1]
    # dettagli nucleo k = 1: x+y+z=0 (due parametri)
    assert F1.nullspace().__len__() == 2
    # (d) endomorfismo: det di qualsiasi rappresentante di L_{A_0}
    R['eF_di'] = r'-\frac12'
    assert F0.inv().det() == sp.Rational(-1, 2)

    # 09.R.1 ripasso tappa 5
    Rr = sp.Matrix([[1, 2], [3, 2]])
    Sr = sp.Matrix([[1, 1], [1, -1]])
    Rt = Sr.inv() * Rr * Sr
    assert Rt == sp.Matrix([[4, 0], [-1, -1]]) and Rr.det() == Rt.det() == -4
    R['eR_A'], R['eR_S'], R['eR_Si'], R['eR_AS'], R['eR_At'] = L(Rr), L(Sr), L(Sr.inv()), L(Rr * Sr), L(Rt)
    R['eR_d'] = '-4'
    R['eR_dS'], R['eR_dSi'] = '-2', r'-\frac12'
    assert Sr.det() == -2 and Sr.inv().det() == sp.Rational(-1, 2)

    # ---------- Crocette ----------
    # c1: det(3A) con A 3x3, det A = 2  -> 54
    assert 3 ** 3 * 2 == 54 and 3 * 2 == 6 and 3 ** 2 * 2 == 18 and 3 ** 4 * 2 == 162
    # c2: det(A B^{-1}) con det A = 3, det B = -2
    assert sp.Rational(3, 1) / (-2) == sp.Rational(-3, 2) and 3 * (-2) == -6

    # quattro regole su una stessa matrice 2x2 (esempi della definizione)
    RA = sp.Matrix([[3, 1], [2, 5]])
    RS = sp.Matrix([[2, 5], [3, 1]])                  # righe scambiate
    RM = sp.Matrix([[6, 2], [2, 5]])                  # prima riga per 2
    RH = sp.Matrix([[7, 11], [2, 5]])                 # R1 -> R1 + 2R2
    RT = sp.Matrix([[3, 1], [0, 5]])                  # triangolare alta
    assert RA.det() == 13 and RS.det() == -13 and RM.det() == 26 and RH.det() == 13 and RT.det() == 15
    for k, M in (('A', RA), ('S', RS), ('M', RM), ('H', RH), ('T', RT)):
        R['c_r' + k], R['c_r' + k + 'd'] = D(M), sp.latex(M.det())
    # c3: cofattore C_12 di una matrice 3x3
    Mc = sp.Matrix([[1, 2, 3], [0, 4, 5], [1, 0, 6]])
    assert cof(Mc, 1, 2) == 5 and minor(Mc, 1, 2).det() == -5 and cof(Mc, 2, 1) == -12 and cof(Mc, 1, 1) == 24
    R['c3_M'] = L(Mc)
    # c4: Kronecker 3x4, un minore non nullo di ordine 2 e i due orlati nulli -> rango 2
    # c5: simili -> stesso determinante
    return R
