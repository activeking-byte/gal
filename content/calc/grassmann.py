"""Tappa 8: completamento a base, intersezione e somma, somma diretta, formula di Grassmann."""
import sympy as sp
from util import L, vec

M = sp.Matrix
k = sp.symbols('k')


def pivots(*cols):
    """Indici delle colonne pivot di [c1|...|cn] (la base si estrae tenendo l'ordine)."""
    return list(M.hstack(*cols).rref()[1])


def span_basis(*vs):
    p = pivots(*vs)
    return [vs[i] for i in p]


def inter_basis(A, B):
    """Base di span(colonne di A) ∩ span(colonne di B), A e B con colonne indipendenti."""
    N = M.hstack(A, -B).nullspace()
    out = [A * n[:A.cols, :] for n in N]
    return out


def clear(v):
    v = M(v)
    d = sp.ilcm(*[sp.fraction(e)[1] for e in v])
    v = v * d
    g = sp.igcd(*[int(e) for e in v])
    v = v / g
    return v


def in_span(v, cols):
    return M.hstack(*cols).rank() == M.hstack(*cols, v).rank()


def dimsum(A, B):
    return M.hstack(A, B).rank()


def dimint(A, B):
    return A.cols + B.cols - dimsum(A, B)  # solo per colonne indipendenti


def calc():
    R = {}
    e = [M([1 if i == j else 0 for i in range(3)]) for j in range(3)]

    # ---- Capire: completamento a base in R^3
    v1, v2 = M([1, 2, 0]), M([0, 1, 1])
    C = M.hstack(v1, v2, *e)
    P = pivots(v1, v2, *e)
    assert P == [0, 1, 2]
    assert M.hstack(v1, v2, e[0]).det() != 0
    R['c_v1'], R['c_v2'], R['c_C'], R['c_Crref'] = vec(*v1), vec(*v2), L(C), L(C.rref()[0])

    # ---- Capire: intersezione di due piani di R^3
    n1, n2 = M([[1, 1, 1]]), M([[1, 0, -1]])
    d = M.vstack(n1, n2).nullspace()[0]
    d = clear(d)
    assert n1 * d == sp.zeros(1) and n2 * d == sp.zeros(1) and list(d) == [1, -2, 1]
    R['c_pd'] = vec(*d)

    # ---- Capire: unione di due rette non e' sottospazio
    r1, r2 = M([1, 1]), M([-1, 1])
    assert M.hstack(r1, r2).rank() == 2
    R['c_r1'], R['c_r2'], R['c_r12'] = vec(*r1), vec(*r2), vec(*(r1 + r2))
    assert (r1 + r2)[0] != (r1 + r2)[1] and (r1 + r2)[0] != -(r1 + r2)[1]  # (0,2) non sta in y=x ne' in y=-x

    # ---- Capire: esempio di somma in R^2 e Grassmann
    assert dimsum(M([1, 1]), M([1, -1])) == 2

    # ---- Capire: dimensione di una somma diretta esterna
    dU, dV = 2, 3
    assert dU + dV == 5
    R['c_dimUV'] = str(dU + dV)

    # ---- Capire: polinomi, base di W1+W2 (coordinate (a0,a1,a2,a3))
    # W1 = span{x^2+x, x+1}, W2 = span{x^2-1, x^3+x}
    p1, p2 = M([0, 1, 1, 0]), M([1, 1, 0, 0])
    q1, q2 = M([-1, 0, 1, 0]), M([0, 1, 0, 1])
    assert M.hstack(p1, p2).rank() == 2 and M.hstack(q1, q2).rank() == 2
    assert pivots(p1, p2, q1, q2) == [0, 1, 3]
    assert q1 == p1 - p2
    assert dimsum(M.hstack(p1, p2), M.hstack(q1, q2)) == 3

    # ---- Capire: complemento ortogonale di un piano di R^3 (appunti p. 70-73)
    o1, o2 = M([1, 0, 2]), M([0, 1, -1])
    Ao = M.hstack(o1, o2).T  # i generatori scritti come righe
    on = Ao.nullspace()
    assert len(on) == 1 and 3 - Ao.rank() == 1  # dim W^perp = n - dim W
    on = clear(on[0])
    on = on if on[0] > 0 else -on
    assert list(on) == [2, -1, -1]
    assert (o1.T * on)[0] == 0 and (o2.T * on)[0] == 0
    # equazione cartesiana di W: i coefficienti sono le coordinate di un vettore ortogonale
    xs, ys, zs = sp.symbols('x y z')
    assert sp.expand((M([xs, ys, zs]).T * on)[0] - (2 * xs - ys - zs)) == 0
    assert M.hstack(o1, o2, on).det() != 0  # W + W^perp = R^3, somma diretta
    R['o_w1'], R['o_w2'], R['o_A'], R['o_n'] = vec(*o1), vec(*o2), L(Ao), vec(*on)

    # ---- Capire: K^n + ... + K^n (m volte) isomorfo a M(n,m): (x1,..,xm) -> [x1|...|xm]
    nn, mm = 2, 3
    imgs = []
    for j in range(mm):
        for i in range(nn):
            X = [sp.zeros(nn, 1) for _ in range(mm)]
            X[j][i] = 1
            imgs.append(list(M.hstack(*X)))
    assert M(imgs).rank() == nn * mm

    # ---- Vedere 1: R^4, W1 = span{a1,a2}, W2 = span{b1,b2}
    a1, a2 = M([1, 0, 1, 2]), M([0, 1, 1, 1])
    b1, b2 = M([1, 1, 2, 3]), M([0, 0, 1, 0])
    A = M.hstack(a1, a2, b1, b2)
    assert pivots(a1, a2, b1, b2) == [0, 1, 3] and A.rank() == 3
    N = A.nullspace()
    assert len(N) == 1 and list(clear(N[0])) == [-1, -1, 1, 0]
    assert b1 == a1 + a2
    W1, W2 = M.hstack(a1, a2), M.hstack(b1, b2)
    assert len(inter_basis(W1, W2)) == 1 and clear(inter_basis(W1, W2)[0]) == b1
    for nome, v in (('a1', a1), ('a2', a2), ('b1', b1), ('b2', b2)):
        R['v_' + nome] = vec(*v)
    R['v_A'] = L(A)
    R['v_Arref'] = L(A.rref()[0])
    R['v_n'] = vec(*(-clear(N[0])))  # (1,1,-1,0)
    R['v_int'] = vec(*b1)
    assert A * (-clear(N[0])) == sp.zeros(4, 1)

    # ---- Vedere 2 (tocca a te): W1 = ker E, W2 = span{c1,c2}
    E = M([[1, 1, 0, 0], [0, 0, 1, -1]])
    g1, g2 = M([-1, 1, 0, 0]), M([0, 0, 1, 1])
    assert E * g1 == sp.zeros(2, 1) and E * g2 == sp.zeros(2, 1) and M.hstack(g1, g2).rank() == 2
    assert 4 - E.rank() == 2
    c1, c2 = M([1, -1, 1, 1]), M([1, 0, 0, 0])
    assert M.hstack(c1, c2).rank() == 2
    # s1 c1 + s2 c2 = (s1+s2, -s1, s1, s1): E * () = (s2, 0)
    s1, s2 = sp.symbols('s1 s2')
    gen = s1 * c1 + s2 * c2
    assert list(sp.simplify(E * gen)) == [s2, 0]
    assert E * c1 == sp.zeros(2, 1) and E * c2 != sp.zeros(2, 1)
    assert len(inter_basis(M.hstack(g1, g2), M.hstack(c1, c2))) == 1
    assert in_span(c1, [g1, g2]) and not in_span(c2, [g1, g2])
    assert pivots(g1, g2, c1, c2) == [0, 1, 3]
    assert dimsum(M.hstack(g1, g2), M.hstack(c1, c2)) == 3
    R['t_E'], R['t_g1'], R['t_g2'] = L(E), vec(*g1), vec(*g2)
    R['t_c1'], R['t_c2'] = vec(*c1), vec(*c2)
    R['t_gen'] = vec(*gen)
    R['t_Eg'] = vec(*(E * gen))

    # ---- 08.0.1: completamento
    f1, f2 = M([1, 0, 2]), M([0, 1, 1])
    assert pivots(f1, f2, *e) == [0, 1, 2]
    R['e01_v1'], R['e01_v2'], R['e01_C'] = vec(*f1), vec(*f2), L(M.hstack(f1, f2, *e))
    assert M.hstack(f1, f2, e[0]).det() != 0
    R['e01_Cr'] = L(M.hstack(f1, f2, *e).rref()[0])

    # ---- 08.1.1 Grassmann
    assert 3 + 4 - 5 == 2

    # ---- 08.1.2 due piani di R^3
    P1, P2 = M([[1, 2, -1]]), M([[2, -1, 1]])
    dd = clear(M.vstack(P1, P2).nullspace()[0])
    dd = dd if dd[0] > 0 else -dd
    assert list(dd) == [1, -3, -5] and P1 * dd == sp.zeros(1) and P2 * dd == sp.zeros(1)
    R['e12_d'] = vec(*dd)
    R['e12_sum'] = L(M.vstack(P1, P2))

    # ---- 08.1.3 somma diretta in R^3
    h1, h2 = M([1, 1, 0]), M([0, 1, 1])
    k1 = M([1, 0, -1])
    k2 = M([1, 0, 0])
    assert in_span(k1, [h1, h2]) and k1 == h1 - h2
    assert M.hstack(h1, h2, k2).det() != 0
    R['e13_h1'], R['e13_h2'], R['e13_k1'], R['e13_k2'] = vec(*h1), vec(*h2), vec(*k1), vec(*k2)

    # ---- 08.2.1 polinomi (gia' verificati sopra)
    R['e21_p1'], R['e21_p2'] = 'x^2+x', 'x+1'

    # ---- 08.2.2 matrici 3x3: simmetriche e triangolari alte
    def mat_vec(Mx):
        return sp.Matrix(list(Mx))
    sim = []
    alt = []
    for i in range(3):
        for j in range(3):
            if i <= j:
                X = sp.zeros(3, 3)
                X[i, j] = 1
                X[j, i] = 1
                sim.append(mat_vec(X))
                Y = sp.zeros(3, 3)
                Y[i, j] = 1
                alt.append(mat_vec(Y))
    Sm, Al = M.hstack(*sim), M.hstack(*alt)
    assert Sm.rank() == 6 and Al.rank() == 6
    assert dimsum(Sm, Al) == 9 and 6 + 6 - dimsum(Sm, Al) == 3
    assert len(inter_basis(Sm, Al)) == 3

    # ---- 08.3.1 parametro: W_k = span{(1,k,0,1),(0,1,k,0)}, W = ker{x1-x3=0, x2-2x4=0}
    Wk = M.hstack(M([1, k, 0, 1]), M([0, 1, k, 0]))
    E2 = M([[1, 0, -1, 0], [0, 1, 0, -2]])
    dt = sp.factor((E2 * Wk).det())
    assert dt == (k - 1) ** 2, dt
    W1k = Wk.subs(k, 1)
    assert (E2 * W1k).rank() == 1
    assert 4 - E2.rank() == 2
    wb = E2.nullspace()
    assert len(wb) == 2
    for kk in (0, 2, -1, 3):
        Wn = Wk.subs(k, kk)
        assert M.hstack(Wn, *wb).rank() == 4
    assert M.hstack(W1k, *wb).rank() == 3
    wb = [clear(x) for x in wb]
    R['e31_E'] = L(E2)
    R['e31_dt'] = sp.latex(dt)
    R['e31_W1'] = L(W1k)
    R['e31_wb1'], R['e31_wb2'] = vec(*wb[0]), vec(*wb[1])
    zk = inter_basis(W1k, M.hstack(*wb))
    assert len(zk) == 1
    zk = clear(zk[0])
    assert E2 * zk == sp.zeros(2, 1) and in_span(zk, [W1k[:, 0], W1k[:, 1]])
    zk = zk if zk[0] > 0 else -zk
    R['e31_z'] = vec(*zk)

    # ---- 08.F.1 Problema finale
    u1, u2 = M([1, 0, 1, 1]), M([0, 1, 1, 0])
    w1 = M([1, 2, 1, 0])
    w2 = M([1, k, 0, 1])
    Wp = M.hstack(w1, w2)
    D = M.hstack(u1, u2, w1, w2)
    dF = sp.factor(D.det())
    assert dF == -k - 1, dF
    R['eF_u1'], R['eF_u2'], R['eF_w1'] = vec(*u1), vec(*u2), vec(*w1)
    R['eF_w2'] = vec(1, k, 0, 1)
    R['eF_D'] = L(D)
    R['eF_det'] = sp.latex(dF)
    w2m = w2.subs(k, -1)
    R['eF_w2m'] = vec(*w2m)
    Fm = M.hstack(u1, u2, w1, w2m)
    assert Fm.rank() == 3
    Nf = Fm.nullspace()
    assert len(Nf) == 1
    nf = clear(Nf[0])
    # u1*t1 + u2*t2 + w1*s1 + w2m*s2 = 0
    R['eF_N'] = vec(*nf)
    inter = clear(nf[0] * u1 + nf[1] * u2)
    inter = inter if inter[0] > 0 else -inter
    assert in_span(inter, [w1, w2m]) and in_span(inter, [u1, u2])
    R['eF_int'] = vec(*inter)
    R['eF_Frref'] = L(Fm.rref()[0])
    assert pivots(u1, u2, w1, w2m) == [0, 1, 2]
    # complemento di W1+W2 in R^4 (k=-1): completare {u1,u2,w1} con e1..e4
    e4 = [M([1 if i == j else 0 for i in range(4)]) for j in range(4)]
    Cc = M.hstack(u1, u2, w1, *e4)
    pc = pivots(u1, u2, w1, *e4)
    assert pc == [0, 1, 2, 3], pc
    assert M.hstack(u1, u2, w1, e4[0]).det() != 0
    R['eF_C'] = L(Cc)
    R['eF_Crref'] = L(Cc.rref()[0])
    # per k != -1 la somma e' diretta e uguale a R^4
    for kk in (0, 1, 2):
        assert D.subs(k, kk).det() != 0
    R['eF_u1u2'] = L(M.hstack(u1, u2))

    # ---- 08.R.1 ripasso: nucleo di L(w1,w2)=w1+w2 per W1,W2 dell'esercizio 08.F.1 con k=-1
    # dim ker = dim W1 + dim W2 - dim im = 2+2-3 = 1
    assert 2 + 2 - Fm.rank() == 1

    return R
