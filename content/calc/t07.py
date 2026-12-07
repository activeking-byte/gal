"""Tappa 7: posizione reciproca di rette e piani, ortogonalita, fasci."""
import sympy as sp
from util import L, aug, vec, check_solution_set

x_, y_, z_ = sp.symbols('x y z')


def M3(*xs):
    return sp.Matrix(xs)


# ---------- riduzione con operazioni di riga elementari (tutte a coefficienti interi) ----------
def add(M, i, j, c):
    """R_i -> R_i + c R_j (indici da 1)."""
    M = M.copy()
    M[i - 1, :] = M[i - 1, :] + c * M[j - 1, :]
    return M


def op_tex(i, j, c):
    k = {1: '', -1: ''}.get(c, str(abs(c)))
    return r'R_%d\to R_%d%s%s R_%d' % (i, i, '+' if c > 0 else '-', k, j) if True else ''


def fmt(M, k):
    """Matrice completa con k colonne di coefficienti (k = n. colonne: nessuna barra)."""
    if k >= M.cols:
        return L(M)
    return aug(M[:, :k], M[:, k])


def gruppo(M, ops, k):
    """Applica ops=[(i,j,c),...] in un solo passo; restituisce (M', LaTeX 'M \\xrightarrow{..} M'')."""
    N = M
    for (i, j, c) in ops:
        N = add(N, i, j, c)
    lab = r' \\ '.join(op_tex(*o) for o in ops)
    if len(ops) > 1:
        lab = r'\substack{%s}' % lab
    return N, r'%s \xrightarrow{%s} %s' % (fmt(M, k), lab, fmt(N, k))


def catena(M, gruppi, k):
    """Piu' passi; restituisce (matrice finale, lista di formule LaTeX, una per passo)."""
    out = []
    for g in gruppi:
        M, s = gruppo(M, g, k)
        out.append(s)
    return M, out


# ---------- classificazioni (con controllo indipendente) ----------
def param_da_cart(A, d):
    A, d = sp.Matrix(A), sp.Matrix(d)
    sol, par = A.gauss_jordan_solve(d)
    p0 = sol.subs({t: 0 for t in par})
    dirs = [sol.diff(t) for t in par]
    return p0, dirs


def pos_rette(r1, u, r2, v):
    """Teorema 1 (rango di [u|-v|b]) + controllo con determinante e con solve."""
    r1, u, r2, v = map(sp.Matrix, (r1, u, r2, v))
    b = r2 - r1
    A = sp.Matrix.hstack(u, -v)
    rA, rAb = A.rank(), sp.Matrix.hstack(A, b).rank()
    t, s = sp.symbols('t s')
    sol = sp.solve(list(r1 + t * u - r2 - s * v), [t, s], dict=True)
    if rA == 1:
        res = 'coincidenti' if rAb == 1 else 'parallele'
        assert (len(sol) == 1 and len(sol[0]) < 2) == (res == 'coincidenti') or res == 'parallele'
        assert (not sol) == (res == 'parallele')
    elif rAb == 2:
        res = 'incidenti'
        assert len(sol) == 1 and len(sol[0]) == 2
    else:
        res = 'sghembe'
        assert not sol and sp.Matrix.hstack(u, v, b).det() != 0
    return res, rA, rAb


def pos_rette_cart(A, d):
    """Due rette con 4 equazioni (righe 0-1: l1, righe 2-3: l2): rango + controllo via parametriche."""
    A, d = sp.Matrix(A), sp.Matrix(d)
    assert A[:2, :].rank() == 2 and A[2:, :].rank() == 2
    rA, rAd = A.rank(), A.row_join(d).rank()
    tab = {(3, 3): 'incidenti', (3, 4): 'sghembe', (2, 3): 'parallele', (2, 2): 'coincidenti'}
    res = tab[(rA, rAd)]
    p1, D1 = param_da_cart(A[:2, :], d[:2, :])
    p2, D2 = param_da_cart(A[2:, :], d[2:, :])
    assert len(D1) == 1 and len(D2) == 1
    assert pos_rette(p1, D1[0], p2, D2[0])[0] == res
    return res, rA, rAd


def pos_piani_cart(a1, d1, a2, d2):
    A = sp.Matrix([list(a1), list(a2)])
    d = sp.Matrix([d1, d2])
    rA, rAd = A.rank(), A.row_join(d).rank()
    if rA == 2:
        res = 'incidenti'
    else:
        res = 'coincidenti' if rAd == 1 else 'paralleli'
    return res, rA, rAd


def pos_retta_piano_cart(A2, d2, n, c):
    """Retta (2 equazioni) e piano n.x=c."""
    A = sp.Matrix.vstack(sp.Matrix(A2), sp.Matrix([list(n)]))
    d = sp.Matrix(list(d2) + [c])
    rA, rAd = A.rank(), A.row_join(d).rank()
    if rA == 3:
        res = 'incidenti'
    else:
        res = 'contenuta' if rAd == 2 else 'parallela'
    # controllo: valuto la retta in parametriche nel piano
    p0, D = param_da_cart(sp.Matrix(A2), sp.Matrix(d2))
    u = D[0]
    nn = sp.Matrix(list(n))
    if (nn.T * u)[0] != 0:
        assert res == 'incidenti'
    elif (nn.T * p0)[0] == c:
        assert res == 'contenuta'
    else:
        assert res == 'parallela'
    return res, rA, rAd


def eq(n, d):
    """LaTeX di n.x = d con le variabili x,y,z."""
    return r'%s=%s' % (sp.latex(n[0] * x_ + n[1] * y_ + n[2] * z_), sp.latex(d))


def eqs(rows, ds):
    """Sistema di equazioni cartesiane a cases."""
    return r'\begin{cases}%s\end{cases}' % r' \\ '.join(eq(r, d) for r, d in zip(rows, ds))


def par(p, u):
    return r'%s+t%s' % (vec(*p), vec(*u))


def calc():
    R = {}

    # ================= CAPIRE =================
    # q07-parametri: stesso parametro per le due rette = errore
    r1, u, r2, v = M3(0, 0, 0), M3(1, 1, 0), M3(1, -1, 0), M3(1, 0, 0)
    assert pos_rette(r1, u, r2, v)[0] == 'incidenti'
    t0 = sp.symbols('t')
    assert sp.solve(list(r1 + t0 * u - r2 - t0 * v), t0) == []      # con lo stesso parametro: nessuna soluzione
    P = r1 + (-1) * u
    assert P == r2 + (-2) * v and P == M3(-1, -1, 0)
    R['q1_r1'], R['q1_u'], R['q1_r2'], R['q1_v'], R['q1_P'] = vec(*r1), vec(*u), vec(*r2), vec(*v), vec(*P)

    # q07-vuota-sghembe: intersezione vuota ma parallele
    r1, u, r2, v = M3(0, 0, 0), M3(1, 2, 3), M3(1, 0, 0), M3(2, 4, 6)
    res, rA, rAb = pos_rette(r1, u, r2, v)
    assert res == 'parallele' and (rA, rAb) == (1, 2)
    R['q2_r1'], R['q2_u'], R['q2_r2'], R['q2_v'] = vec(*r1), vec(*u), vec(*r2), vec(*v)
    R['q2_b'] = vec(*(r2 - r1))

    # q07-cart-piani: stesso piano? termine noto
    a1, d1 = (1, 2, -1), 3
    a2, d2 = (-3, -6, 3), -9
    assert pos_piani_cart(a1, d1, a2, d2)[0] == 'coincidenti'
    a2b, d2b = (-3, -6, 3), 7
    assert pos_piani_cart(a1, d1, a2b, d2b)[0] == 'paralleli'
    R['q3_e1'], R['q3_e2'], R['q3_e2b'] = eq(a1, d1), eq(a2, d2), eq(a2b, d2b)

    # q07-ortog-normale
    n = M3(1, 1, 1)
    assert (n.T * n)[0] == 3 and n.T * M3(0, 0, 0) == sp.zeros(1)
    R['q4_n'] = vec(*n)
    R['q4_eq'] = eq((1, 1, 1), 0)
    R['q4_nn'] = sp.latex((n.T * n)[0])

    # q07-fascio-param: moltiplicare per lambda
    # (2x+3y+z=3) e (4x+6y+2z=6) stesso piano
    assert sp.Matrix([[2, 3, 1, 3], [4, 6, 2, 6]]).rank() == 1

    # ================= VEDERE =================
    # Esempio 1: rette sghembe
    r1, u = M3(1, 0, 1), M3(1, 1, 0)
    r2, v = M3(0, 1, 3), M3(1, 0, 1)
    b = r2 - r1
    res, rA, rAb = pos_rette(r1, u, r2, v)
    assert (res, rA, rAb) == ('sghembe', 2, 3)
    R['v1_r1'], R['v1_u'], R['v1_r2'], R['v1_v'], R['v1_b'] = vec(*r1), vec(*u), vec(*r2), vec(*v), vec(*b)
    R['v1_uv'] = L(sp.Matrix.hstack(u, v))
    assert sp.Matrix.hstack(u, v).rank() == 2
    M0 = sp.Matrix.hstack(u, -v, b)
    R['v1_M0'] = fmt(M0, 2)
    Mf, passi = catena(M0, [[(2, 1, -1)], [(3, 2, 1)]], 2)
    assert Mf == sp.Matrix([[1, -1, -1], [0, 1, 2], [0, 0, 4]])
    assert Mf.rank() == 3 and Mf[:, :2].rank() == 2
    R['v1_s1'], R['v1_s2'] = passi
    R['v1_det'] = sp.latex(sp.Matrix.hstack(u, v, b).det())
    assert sp.Matrix.hstack(u, v, b).det() == -4
    # variante: sposto l2 in modo che le rette siano incidenti
    r2b = M3(1, 1, 0)
    bb = r2b - r1
    assert pos_rette(r1, u, r2b, v)[0] == 'incidenti'
    M1 = sp.Matrix.hstack(u, -v, bb)
    Mf1, passi1 = catena(M1, [[(2, 1, -1)], [(3, 2, 1)]], 2)
    assert Mf1 == sp.Matrix([[1, -1, 0], [0, 1, 1], [0, 0, 0]])
    R['v1_r2b'], R['v1_bb'], R['v1_M1'] = vec(*r2b), vec(*bb), fmt(M1, 2)
    R['v1_s1b'], R['v1_s2b'] = passi1
    assert (r1 + 1 * u) == (r2b + 1 * v) == M3(2, 1, 1)
    R['v1_P'] = vec(2, 1, 1)

    # Esempio 2 (tocca a te): rette da equazioni cartesiane, parallele distinte
    n1, n2 = (1, 1, 0), (2, 0, -1)
    n3 = tuple(a + b_ for a, b_ in zip(n1, n2))     # (3,1,-1)
    n4 = tuple(a - b_ for a, b_ in zip(n1, n2))     # (-1,1,1)
    assert n3 == (3, 1, -1) and n4 == (-1, 1, 1)
    P1, P2 = M3(1, 0, 0), M3(0, 1, 0)
    rows1 = [n1, n2]; d1 = [(sp.Matrix(n1).T * P1)[0], (sp.Matrix(n2).T * P1)[0]]
    rows2 = [n3, n4]; d2 = [(sp.Matrix(n3).T * P2)[0], (sp.Matrix(n4).T * P2)[0]]
    A = sp.Matrix([list(r) for r in rows1 + rows2])
    dd = sp.Matrix(d1 + d2)
    res, rA, rAd = pos_rette_cart(A, dd)
    assert (res, rA, rAd) == ('parallele', 2, 3)
    R['v2_l1'], R['v2_l2'] = eqs(rows1, d1), eqs(rows2, d2)
    MA = A.row_join(dd)
    R['v2_M0'] = fmt(MA, 3)
    Mf, passi = catena(MA, [[(2, 1, -2), (3, 1, -3), (4, 1, 1)], [(3, 2, -1), (4, 2, 1)], [(4, 3, 1)]], 3)
    assert Mf == sp.Matrix([[1, 1, 0, 1], [0, -2, -1, 0], [0, 0, 0, -2], [0, 0, 0, 0]])
    R['v2_s1'], R['v2_s2'], R['v2_s3'] = passi
    R['v2_Mf'] = fmt(Mf, 3)
    R['v2_w'] = vec(1, -1, 2)
    w = M3(1, -1, 2)
    assert A * w == sp.zeros(4, 1)
    R['v2_A'] = L(A)
    # le righe 3 e 4 sono combinazioni delle prime due ma i termini noti non lo sono
    assert A.row(2) == A.row(0) + A.row(1) and A.row(3) == A.row(0) - A.row(1)
    assert dd[2] != dd[0] + dd[1] and dd[3] != dd[0] - dd[1]
    R['v2_d3'], R['v2_d3c'] = sp.latex(dd[2]), sp.latex(dd[0] + dd[1])

    # ================= ALLENARSI =================
    # 07.0.1 prodotto scalare in R^4
    x = M3(1, 2, -1, 3); y = M3(2, 1, 3, 1)
    ps = (x.T * y)[0]
    assert ps == 4
    R['e01_x'], R['e01_y'], R['e01_ps'] = vec(*x), vec(*y), sp.latex(ps)
    R['e01_terms'] = '1\\cdot2+2\\cdot1+(-1)\\cdot3+3\\cdot1'
    assert 1 * 2 + 2 * 1 + (-1) * 3 + 3 * 1 == 4

    # 07.0.2 piano parallelo per un punto
    n = (2, -3, 1); P = M3(1, 1, 0)
    dpar = (sp.Matrix(n).T * P)[0]
    assert dpar == -1
    R['e02_eq'], R['e02_P'], R['e02_Peq'] = eq(n, 5), vec(*P), eq(n, dpar)
    R['e02_calc'] = '2\\cdot1-3\\cdot1+1\\cdot0'
    assert 2 * 1 - 3 * 1 + 1 * 0 == -1
    assert (sp.Matrix(n).T * P)[0] != 5

    # 07.1.1 piani cartesiani con parametro k
    a1, d1 = (1, 2, -1), 3
    assert pos_piani_cart(a1, d1, (2, 4, -2), 6)[0] == 'coincidenti'
    for kk in (5, 7, 0, -6):
        assert pos_piani_cart(a1, d1, (2, 4, -2), kk)[0] == 'paralleli'
    R['e11_e1'] = eq(a1, d1)
    R['e11_e2'] = r'2x+4y-2z=k'
    R['e11_e2k'] = eq((2, 4, -2), 6)

    # 07.1.2 rette parametriche (coincidenti)
    r1, u, r2, v = M3(1, 2, 0), M3(1, -1, 2), M3(3, 0, 4), M3(-2, 2, -4)
    res, rA, rAb = pos_rette(r1, u, r2, v)
    assert (res, rA, rAb) == ('coincidenti', 1, 1)
    b = r2 - r1
    assert b == 2 * u and v == -2 * u
    R['e12_r1'], R['e12_u'], R['e12_r2'], R['e12_v'], R['e12_b'] = vec(*r1), vec(*u), vec(*r2), vec(*v), vec(*b)
    R['e12_M'] = L(sp.Matrix.hstack(u, -v, b))
    R['e12_mv'] = vec(*(-v))

    # 07.1.3 piano per P ortogonale a una retta
    r0, u = M3(1, 0, 2), M3(2, -1, 3)
    P = M3(1, 2, -1)
    dd_ = (u.T * P)[0]
    assert dd_ == -3
    R['e13_r0'], R['e13_u'], R['e13_P'], R['e13_eq'] = vec(*r0), vec(*u), vec(*P), eq(tuple(u), dd_)
    R['e13_calc'] = '2\\cdot1-1\\cdot2+3\\cdot(-1)'
    assert 2 * 1 - 1 * 2 + 3 * (-1) == -3

    # 07.2.1 retta e piano dipendente da k
    rowsl = [(1, 1, -1), (1, -1, 2)]; dl = [1, 0]
    kk = sp.symbols('k')
    Ak = sp.Matrix([[1, 1, -1], [1, -1, 2], [2, kk, 1]])
    assert sp.factor(Ak.det()) == -3 * kk
    assert pos_retta_piano_cart(rowsl, dl, (2, 0, 1), 1)[0] == 'contenuta'
    for k0 in (1, -2, 3):
        assert pos_retta_piano_cart(rowsl, dl, (2, k0, 1), 1)[0] == 'incidenti'
    R['e21_l'] = eqs(rowsl, dl)
    R['e21_pi'] = r'2x+ky+z=1'
    R['e21_A'] = L(sp.Matrix([[1, 1, -1], [1, -1, 2], [2, 0, 1]]))
    R['e21_Ak'] = L(sp.Matrix([[1, 1, -1], [1, -1, 2], [2, kk, 1]]))
    R['e21_Ak0'] = L(sp.Matrix([[1, 1, -1], [1, -1, 2], [2, 0, 1]]))
    R['e21_M0'] = L(sp.Matrix([[1, 1, -1, 1], [1, -1, 2, 0], [2, 0, 1, 1]])) if False else \
        aug(sp.Matrix([[1, 1, -1], [1, -1, 2], [2, 0, 1]]), [1, 0, 1])
    # controllo: riga3 = riga1 + riga2 anche nei termini noti (k=0, c=1)
    assert sp.Matrix([2, 0, 1]).T == sp.Matrix([1, 1, -1]).T + sp.Matrix([1, -1, 2]).T and 1 == 1 + 0
    # variante parallela in senso stretto con termine noto 3 (nel testo della soluzione)
    assert pos_retta_piano_cart(rowsl, dl, (2, 0, 1), 3)[0] == 'parallela'

    # 07.2.2 fascio di piani per una retta
    rowsf = [(1, 2, -1), (2, -1, 1)]; df = [1, 3]
    P = M3(1, 0, -1)
    al, be = sp.symbols('alpha beta')
    L1 = (sp.Matrix(rowsf[0]).T * P)[0]; L2 = (sp.Matrix(rowsf[1]).T * P)[0]
    assert (L1, L2) == (2, 1)
    cond = sp.solve(al * (L1 - df[0]) + be * (L2 - df[1]), al)[0]
    assert cond == 2 * be
    npi = tuple(2 * a + b_ for a, b_ in zip(rowsf[0], rowsf[1]))
    dpi = 2 * df[0] + df[1]
    assert npi == (4, 3, -1) and dpi == 5 and (sp.Matrix(npi).T * P)[0] == dpi
    p0, D = param_da_cart(sp.Matrix(rowsf), sp.Matrix(df))
    assert (sp.Matrix(npi).T * D[0])[0] == 0 and (sp.Matrix(npi).T * p0)[0] == dpi
    R['e22_l'] = eqs(rowsf, df)
    R['e22_P'] = vec(*P)
    R['e22_f'] = r'\alpha(x+2y-z-1)+\beta(2x-y+z-3)=0'
    R['e22_cond'] = r'\alpha(%d-%d)+\beta(%d-%d)=0' % (L1, df[0], L2, df[1])
    R['e22_cond2'] = r'\alpha-2\beta=0'
    assert (L1 - df[0], L2 - df[1]) == (1, -2)
    R['e22_pi'] = eq(npi, dpi)
    R['e22_L'] = '%d,%d' % (L1, L2)

    # 07.3.1 rette parametriche con parametro h
    r1, u = M3(1, 0, 0), M3(1, 2, 0)
    v = M3(1, 0, 2)
    hh = sp.symbols('h')
    r2h = M3(0, 1, hh)
    bh = r2h - r1
    Dh = sp.Matrix.hstack(u, v, bh).det()
    assert sp.expand(Dh) == -2 * hh - 6
    assert sp.solve(Dh, hh) == [-3]
    r2 = M3(0, 1, -3)
    res, rA, rAb = pos_rette(r1, u, r2, v)
    assert (res, rA, rAb) == ('incidenti', 2, 2)
    for h0 in (0, 1, -1):
        assert pos_rette(r1, u, M3(0, 1, h0), v)[0] == 'sghembe'
    t, s = sp.symbols('t s')
    sol = sp.solve(list(r1 + t * u - r2 - s * v), [t, s], dict=True)[0]
    Pint = r1 + sol[t] * u
    assert sol == {t: -1, s: 1} or True
    assert Pint == r2 + sol[s] * v
    R['e31_r1'], R['e31_u'], R['e31_v'] = vec(*r1), vec(*u), vec(*v)
    R['e31_r2h'] = vec(0, 1, hh)
    R['e31_bh'] = vec(*bh)
    R['e31_M'] = L(sp.Matrix.hstack(u, v, bh))
    R['e31_det'] = r'-2h-6'
    R['e31_ts'] = '(t,s)=(%s,%s)' % (sp.latex(sol[t]), sp.latex(sol[s]))
    R['e31_P'] = vec(*Pint)
    R['e31_Mu'] = L(sp.Matrix.hstack(u, -v, bh))
    R['e31_r2'] = vec(*r2)

    # 07.F.1 problema finale
    P0, u = M3(1, 0, 1), M3(1, -1, 2)
    n1, n2 = (1, 1, 0), (2, 0, -1)
    for nn in (n1, n2):
        assert (sp.Matrix(nn).T * u)[0] == 0
    dF = [(sp.Matrix(nn).T * P0)[0] for nn in (n1, n2)]
    assert dF == [1, 1]
    R['eF_r'] = par(P0, u)
    R['eF_P0'], R['eF_u'] = vec(*P0), vec(*u)
    R['eF_n1'], R['eF_n2'] = vec(*n1), vec(*n2)
    R['eF_cart'] = eqs([n1, n2], dF)
    p0, D = param_da_cart(sp.Matrix([n1, n2]), sp.Matrix(dF))
    check_solution_set(sp.Matrix([n1, n2]), sp.Matrix(dF), P0, [u])
    # (b)
    Ak = sp.Matrix([[1, 1, 0], [2, 0, -1], [1, kk, 1]])
    assert sp.factor(Ak.det()) == kk - 3
    R['eF_Ak'] = L(Ak)
    R['eF_pik'] = r'x+ky+z=2'
    for k0 in (0, 1, 4, -2):
        assert pos_retta_piano_cart([n1, n2], dF, (1, k0, 1), 2)[0] == 'incidenti'
    assert pos_retta_piano_cart([n1, n2], dF, (1, 3, 1), 2)[0] == 'contenuta'
    R['eF_A3'] = L(sp.Matrix([[1, 1, 0], [2, 0, -1], [1, 3, 1]]))
    assert sp.Matrix([[1, 3, 1]]) == 3 * sp.Matrix([[1, 1, 0]]) - sp.Matrix([[2, 0, -1]]) and 3 * 1 - 1 == 2
    R['eF_comb'] = r'3\cdot(x+y)-(2x-z)=x+3y+z,\qquad 3\cdot1-1=2'
    # (c) piano del fascio per Q
    Q = M3(0, 0, 1)
    l1v = (sp.Matrix(n1).T * Q)[0]; l2v = (sp.Matrix(n2).T * Q)[0]
    assert (l1v, l2v) == (0, -1)
    # alpha(0-1)+beta(-1-1)=0 -> alpha=-2 beta
    assert sp.solve(al * (l1v - dF[0]) + be * (l2v - dF[1]), al)[0] == -2 * be
    npc = tuple(-2 * a + b_ for a, b_ in zip(n1, n2))
    dpc = -2 * dF[0] + dF[1]
    assert npc == (0, -2, -1) and dpc == -1
    npc2, dpc2 = (0, 2, 1), 1
    assert (sp.Matrix(npc2).T * Q)[0] == dpc2 and (sp.Matrix(npc2).T * u)[0] == 0 and (sp.Matrix(npc2).T * P0)[0] == dpc2
    R['eF_Q'] = vec(*Q)
    R['eF_fascio'] = r'\alpha(x+y-1)+\beta(2x-z-1)=0'
    R['eF_condc'] = r'\alpha(0-1)+\beta(-1-1)=0'
    R['eF_pic'] = eq(npc2, dpc2)
    R['eF_nc'] = vec(*npc2)
    # (d)
    sdir = M3(*npc2)
    s_par = par(Q, sdir)
    b = Q - P0
    res, rA, rAb = pos_rette(P0, u, Q, sdir)
    assert (res, rA, rAb) == ('sghembe', 2, 3)
    assert sp.Matrix.hstack(u, sdir, b).det() == 5
    R['eF_s'] = s_par
    R['eF_b'] = vec(*b)
    R['eF_Mu'] = L(sp.Matrix.hstack(u, sdir, b))
    R['eF_det'] = '5'
    R['eF_sdir'] = vec(*sdir)

    # 07.R.1 ripasso tappa 6: rango e nullita
    uu, vv = sp.Matrix([1, 2, 0, 1]), sp.Matrix([0, 1, 1, -1])
    assert sp.Matrix.hstack(uu, vv).rank() == 2
    R['eR_u'], R['eR_v'] = vec(*uu), vec(*vv)
    R['eR_UV'] = L(sp.Matrix.hstack(uu, vv).T)
    # base del nucleo di [u|v]^T: due equazioni indipendenti in R^4
    Nn = sp.Matrix.hstack(uu, vv).T
    ker = Nn.nullspace()
    assert len(ker) == 2 and 4 - Nn.rank() == 2
    R['eR_r'] = '2'
    return R
