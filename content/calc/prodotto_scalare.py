"""Tappa 12: prodotti scalari, spazi euclidei, norma, ortogonalita, Cauchy-Schwarz, basi ortogonali."""
import sympy as sp
from util import L, vec

x1, x2, x3, y1, y2, y3, k, t, X = sp.symbols('x1 x2 x3 y1 y2 y3 k t X')


def ipG(G, a, b):
    return (sp.Matrix(a).T * sp.Matrix(G) * sp.Matrix(b))[0]


def ip(a, b):
    return (sp.Matrix(a).T * sp.Matrix(b))[0]


def nrm2(a):
    return ip(a, a)


def ipint(p, q, a, b):
    return sp.integrate(sp.expand(p * q), (X, a, b))


def calc():
    R = {}
    h = sp.Rational(1, 2)

    # ---------- Capire: cinque forme bilineari su R^2 ----------
    G1 = sp.Matrix([[0, 1], [-1, 0]])           # det[x|y]
    G2 = sp.eye(2)                              # standard
    G3 = sp.Matrix([[1, h], [h, 1]])
    G4 = sp.Matrix([[1, 3], [3, 1]])
    G5 = sp.Matrix([[1, 1], [1, 1]])
    for i, G in enumerate((G1, G2, G3, G4, G5), 1):
        R['c_G%d' % i] = L(G)
    xv, yv = sp.Matrix([x1, x2]), sp.Matrix([y1, y2])
    assert sp.expand(ipG(G1, xv, yv) - (x1 * y2 - x2 * y1)) == 0          # = det[x|y]
    assert G1 != G1.T and G2 == G2.T and G3 == G3.T and G4 == G4.T and G5 == G5.T
    # G3: definita positiva
    q3 = sp.expand(ipG(G3, xv, xv))
    assert sp.expand(q3 - ((x1 + x2 / 2) ** 2 + sp.Rational(3, 4) * x2 ** 2)) == 0
    assert all(e > 0 for e in G3.eigenvals())
    R['c_f3sq'] = r'x_1^2+x_2^2+x_1x_2=\left(x_1+\tfrac12x_2\right)^2+\tfrac34x_2^2'
    # G4: non definita positiva
    a4, b4 = sp.Matrix([1, 1]), sp.Matrix([1, -1])
    assert ipG(G4, a4, a4) == 8 and ipG(G4, b4, b4) == -4
    R['c_f4a'], R['c_f4b'] = sp.latex(ipG(G4, a4, a4)), sp.latex(ipG(G4, b4, b4))
    assert any(e < 0 for e in G4.eigenvals())
    # G5: semidefinita
    assert ipG(G5, b4, b4) == 0 and b4 != sp.zeros(2, 1)
    assert all(e >= 0 for e in G5.eigenvals()) and any(e == 0 for e in G5.eigenvals())
    R['c_f5'] = sp.latex(ipG(G5, b4, b4))

    # polinomi con integrale su [0,1]: <x, x^2>, ||x||^2, ||x^2||^2, Cauchy-Schwarz
    ps, qs = X, X ** 2
    pq, pp, qq = ipint(ps, qs, 0, 1), ipint(ps, ps, 0, 1), ipint(qs, qs, 0, 1)
    assert (pq, pp, qq) == (sp.Rational(1, 4), sp.Rational(1, 3), sp.Rational(1, 5))
    assert pq ** 2 <= pp * qq and pq ** 2 != pp * qq
    R['c_pq'], R['c_pp'], R['c_qq'] = sp.latex(pq), sp.latex(pp), sp.latex(qq)
    R['c_cs_l'], R['c_cs_r'] = sp.latex(pq ** 2), sp.latex(pp * qq)
    R['c_cs_cmp'] = sp.latex(pq ** 2) + r'\le' + sp.latex(pp * qq)
    # <1, x> su [0,1] (per l'esempio dell'angolo)
    assert ipint(sp.Integer(1), X, 0, 1) == h

    # norma e distanza in R^2
    pa, pb = sp.Matrix([1, 2]), sp.Matrix([4, 6])
    assert nrm2(pb - pa) == 25
    R['c_da'], R['c_db'], R['c_dd'] = vec(*pa), vec(*pb), vec(*(pb - pa))

    # Pitagora (u perp v) e Carnot (u non perp v)
    pu, pv = sp.Matrix([1, 2, 0]), sp.Matrix([2, -1, 3])
    assert ip(pu, pv) == 0 and nrm2(pu + pv) == 19 and nrm2(pu) == 5 and nrm2(pv) == 14
    R['c_pu'], R['c_pv'], R['c_ps'] = vec(*pu), vec(*pv), vec(*(pu + pv))
    cu, cv = sp.Matrix([1, 1]), sp.Matrix([2, 0])
    assert ip(cu, cv) == 2 and nrm2(cu + cv) == 10 and nrm2(cu) == 2 and nrm2(cv) == 4
    assert nrm2(cu + cv) == nrm2(cu) + nrm2(cv) + 2 * ip(cu, cv)
    R['c_cu'], R['c_cv'], R['c_cs'] = vec(*cu), vec(*cv), vec(*(cu + cv))

    # proiezione su una retta
    pv_, pw_ = sp.Matrix([4, 1]), sp.Matrix([1, 2])
    t0 = ip(pv_, pw_) / nrm2(pw_)
    v0 = t0 * pw_
    assert t0 == sp.Rational(6, 5) and ip(pv_ - v0, pw_) == 0
    R['c_prv'], R['c_prw'], R['c_prt'] = vec(*pv_), vec(*pw_), sp.latex(t0)
    R['c_prv0'], R['c_prr'] = vec(*v0), vec(*(pv_ - v0))
    R['c_pr_ip'], R['c_pr_nw'] = sp.latex(ip(pv_, pw_)), sp.latex(nrm2(pw_))
    # minimo: ||v - t w||^2 come polinomio in t
    poly = sp.expand(nrm2(pv_ - t * pw_))
    assert sp.expand(poly - (17 - 12 * t + 5 * t ** 2)) == 0
    assert sp.solve(sp.diff(poly, t), t) == [t0]
    R['c_prpoly'] = sp.latex(sp.Poly(poly, t).as_expr())

    # angolo
    au, av = sp.Matrix([1, 1, 0]), sp.Matrix([0, 1, 1])
    cosa = ip(au, av) / (sp.sqrt(nrm2(au)) * sp.sqrt(nrm2(av)))
    assert cosa == h and sp.acos(cosa) == sp.pi / 3
    R['c_au'], R['c_av'] = vec(*au), vec(*av)

    # sistema ortogonale in R^4 (non una base)
    s1, s2, s3 = sp.Matrix([1, 1, 0, 0]), sp.Matrix([1, -1, 1, 1]), sp.Matrix([0, 0, 1, -1])
    assert ip(s1, s2) == 0 and ip(s1, s3) == 0 and ip(s2, s3) == 0
    assert sp.Matrix.hstack(s1, s2, s3).rank() == 3
    R['c_s1'], R['c_s2'], R['c_s3'] = vec(*s1), vec(*s2), vec(*s3)

    # ---------- Vedere 1: base ortogonale di R^3 ----------
    v1, v2, v3 = sp.Matrix([1, 1, 1]), sp.Matrix([1, -1, 0]), sp.Matrix([1, 1, -2])
    assert ip(v1, v2) == 0 and ip(v1, v3) == 0 and ip(v2, v3) == 0
    xx = sp.Matrix([4, 1, -2])
    for i, v in enumerate((v1, v2, v3), 1):
        R['v_v%d' % i] = vec(*v)
        R['v_n%d' % i] = sp.latex(nrm2(v))
    assert (nrm2(v1), nrm2(v2), nrm2(v3)) == (3, 2, 6)
    R['v_x'] = vec(*xx)
    cs = [ip(xx, v) / nrm2(v) for v in (v1, v2, v3)]
    assert cs == [1, sp.Rational(3, 2), sp.Rational(3, 2)]
    assert xx == cs[0] * v1 + cs[1] * v2 + cs[2] * v3
    for i in range(3):
        R['v_ip%d' % (i + 1)] = sp.latex(ip(xx, (v1, v2, v3)[i]))
        R['v_c%d' % (i + 1)] = sp.latex(cs[i])
    R['v_c'] = vec(*cs)
    R['v_comb'] = vec(*(cs[0] * v1 + cs[1] * v2 + cs[2] * v3))
    assert nrm2(xx) == 21 and sum(c ** 2 * nrm2(v) for c, v in zip(cs, (v1, v2, v3))) == 21
    R['v_nx'] = sp.latex(nrm2(xx))
    R['v_parseval'] = '+'.join('%s\\cdot%s' % (sp.latex(c ** 2), sp.latex(nrm2(v))) for c, v in zip(cs, (v1, v2, v3)))
    R['v_u1'] = r'\frac{1}{\sqrt3}' + vec(1, 1, 1)
    R['v_u2'] = r'\frac{1}{\sqrt2}' + vec(1, -1, 0)
    R['v_u3'] = r'\frac{1}{\sqrt6}' + vec(1, 1, -2)
    # coordinate rispetto alla base ortonormale: <x,u_i> = <x,v_i>/||v_i||
    cn = [ip(xx, v) / sp.sqrt(nrm2(v)) for v in (v1, v2, v3)]
    assert [sp.simplify(c) for c in cn] == [sp.sqrt(3), 3 * sp.sqrt(2) / 2, 3 * sp.sqrt(6) / 2]
    assert sp.simplify(sum(c ** 2 for c in cn) - 21) == 0
    R['v_cn'] = vec(*[sp.simplify(c) for c in cn])
    R['v_cn1'], R['v_cn2'], R['v_cn3'] = [sp.latex(sp.simplify(c)) for c in cn]

    # ---------- Vedere 2 (tocca a te): P_2 su [-1,1] ----------
    p0, p1, p2 = sp.Integer(1), X, X ** 2 - sp.Rational(1, 3)
    B = [p0, p1, p2]
    Gram = sp.Matrix(3, 3, lambda i, j: ipint(B[i], B[j], -1, 1))
    assert Gram == sp.diag(2, sp.Rational(2, 3), sp.Rational(8, 45))
    R['v2_p2'] = sp.latex(p2)
    R['v2_gram'] = L(Gram)
    R['v2_n0'], R['v2_n1'], R['v2_n2'] = [sp.latex(Gram[i, i]) for i in range(3)]
    q = 3 * X ** 2 + 2 * X + 1
    R['v2_q'] = sp.latex(q)
    ips = [ipint(q, b, -1, 1) for b in B]
    cq = [ips[i] / Gram[i, i] for i in range(3)]
    assert cq == [2, 2, 3] and sp.expand(sum(c * b for c, b in zip(cq, B)) - q) == 0
    for i in range(3):
        R['v2_i%d' % i] = sp.latex(ips[i])
        R['v2_c%d' % i] = sp.latex(cq[i])
    R['v2_c'] = vec(*cq)

    # ---------- Esercizi ----------
    # 12.0.1
    u0, w0 = sp.Matrix([1, -2, 2, 4]), sp.Matrix([3, 0, -1, 2])
    assert nrm2(u0) == 25 and ip(u0, w0) == 9 and nrm2(u0 - w0) == 21
    R['e01_u'], R['e01_w'] = vec(*u0), vec(*w0)
    R['e01_ip'], R['e01_d2'] = sp.latex(ip(u0, w0)), sp.latex(nrm2(u0 - w0))
    R['e01_sum'] = '1+4+4+16'

    # 12.1.1 tre forme
    fa = 2 * x1 * y1 + x1 * y2 + x2 * y1 + x2 * y2
    fb = x1 * y1 - x2 * y2
    fc = x1 * y1 + 2 * x1 * y2 + x2 * y2
    Ga = sp.Matrix([[2, 1], [1, 1]])
    assert sp.expand(ipG(Ga, xv, yv) - fa) == 0 and Ga == Ga.T
    assert sp.expand(sp.expand(fa.subs({y1: x1, y2: x2})) - (x1 ** 2 + (x1 + x2) ** 2)) == 0
    assert all(e > 0 for e in Ga.eigenvals())
    assert fb == fb.subs({x1: y1, x2: y2, y1: x1, y2: x2}, simultaneous=True)
    assert fb.subs({x1: 0, x2: 1, y1: 0, y2: 1}) == -1
    assert fc.subs({x1: 1, x2: 0, y1: 0, y2: 1}) == 2 and fc.subs({x1: 0, x2: 1, y1: 1, y2: 0}) == 0
    R['e11_fa'], R['e11_fb'], R['e11_fc'] = sp.latex(fa), sp.latex(fb), sp.latex(fc)
    R['e11_Ga'] = L(Ga)
    R['e11_qa'] = r'2x_1^2+2x_1x_2+x_2^2=x_1^2+(x_1+x_2)^2'

    # 12.1.2 Carnot numerico: ||u||=2, ||v||=3, <u,v>=-1
    assert 2 ** 2 + 3 ** 2 + 2 * (-1) == 11 and 2 ** 2 + 3 ** 2 - 2 * (-1) == 15

    # 12.1.3 coefficiente di Fourier
    fv, fw = sp.Matrix([1, 4, 3]), sp.Matrix([1, 2, 2])
    ft = ip(fv, fw) / nrm2(fw)
    assert ip(fv, fw) == 15 and nrm2(fw) == 9 and ft == sp.Rational(5, 3)
    assert ip(fv - ft * fw, fw) == 0
    R['e13_v'], R['e13_w'] = vec(*fv), vec(*fw)
    R['e13_ip'], R['e13_nw'], R['e13_t'] = sp.latex(ip(fv, fw)), sp.latex(nrm2(fw)), sp.latex(ft)
    R['e13_v0'], R['e13_r'] = vec(*(ft * fw)), vec(*(fv - ft * fw))

    # 12.2.1 parametro k
    Gk = sp.Matrix([[1, k], [k, 4]])
    qk = sp.expand(ipG(Gk, xv, xv))
    assert sp.expand(qk - ((x1 + k * x2) ** 2 + (4 - k ** 2) * x2 ** 2)) == 0
    assert sp.expand(Gk.det() - (2 - k) * (2 + k)) == 0
    for kv in (0, 1, sp.Rational(-3, 2), sp.Rational(19, 10)):
        assert all(e > 0 for e in Gk.subs(k, kv).eigenvals())
    for kv in (2, -2, 3):
        assert min(Gk.subs(k, kv).eigenvals()) <= 0
    R['e21_G'] = L(Gk)
    R['e21_q'] = r'x_1^2+2kx_1x_2+4x_2^2=(x_1+kx_2)^2+(4-k^2)x_2^2'
    R['e21_det'] = r'4-k^2'
    R['e21_vec'] = vec(-2, 1)
    assert ipG(Gk.subs(k, 2), [-2, 1], [-2, 1]) == 0

    # 12.2.2 base ortogonale di R^3 e coordinate
    b1, b2, b3 = sp.Matrix([1, 1, 0]), sp.Matrix([1, -1, 2]), sp.Matrix([1, -1, -1])
    assert ip(b1, b2) == 0 and ip(b1, b3) == 0 and ip(b2, b3) == 0
    xe = sp.Matrix([2, 3, 1])
    ce = [ip(xe, b) / nrm2(b) for b in (b1, b2, b3)]
    assert ce == [sp.Rational(5, 2), sp.Rational(1, 6), sp.Rational(-2, 3)]
    assert xe == ce[0] * b1 + ce[1] * b2 + ce[2] * b3
    R['e22_b1'], R['e22_b2'], R['e22_b3'], R['e22_x'] = vec(*b1), vec(*b2), vec(*b3), vec(*xe)
    for i, b in enumerate((b1, b2, b3), 1):
        R['e22_n%d' % i] = sp.latex(nrm2(b))
        R['e22_i%d' % i] = sp.latex(ip(xe, b))
        R['e22_c%d' % i] = sp.latex(ce[i - 1])
    R['e22_c'] = vec(*ce)
    R['e22_chk'] = vec(*(ce[0] * b1 + ce[1] * b2 + ce[2] * b3))

    # 12.3.1 polinomi su [0,1]
    one_x = ipint(sp.Integer(1), X, 0, 1)
    n1sq, nxsq = ipint(sp.Integer(1), sp.Integer(1), 0, 1), ipint(X, X, 0, 1)
    cosp = one_x / (sp.sqrt(n1sq) * sp.sqrt(nxsq))
    assert (one_x, n1sq, nxsq) == (h, 1, sp.Rational(1, 3))
    assert sp.simplify(cosp - sp.sqrt(3) / 2) == 0 and sp.acos(sp.sqrt(3) / 2) == sp.pi / 6
    qa = 2 - 3 * X
    assert ipint(X, qa, 0, 1) == 0 and ipint(qa, qa, 0, 1) == 1
    R['e31_x1'], R['e31_n1'], R['e31_nx'] = sp.latex(one_x), sp.latex(n1sq), sp.latex(nxsq)
    R['e31_cos'] = r'\frac{1/2}{1\cdot 1/\sqrt3}=\frac{\sqrt3}{2}'
    R['e31_q'] = sp.latex(qa)
    R['e31_xq'] = r'\int_0^1(2x-3x^2)\,dx=1-1=0'
    R['e31_nq'] = sp.latex(ipint(qa, qa, 0, 1))
    # tutti i polinomi a+bx ortogonali a x
    a_, b_ = sp.symbols('a b')
    assert sp.solve(ipint(X, a_ + b_ * X, 0, 1), a_) == [-2 * b_ / 3]
    R['e31_gen'] = r'\frac a2+\frac b3=0'

    # 12.F.1
    GF = sp.Matrix([[2, 1, 0], [1, 2, 0], [0, 0, 1]])
    xs = sp.Matrix([x1, x2, x3])
    assert GF == GF.T
    assert sp.expand(ipG(GF, xs, xs) - (x1 ** 2 + x2 ** 2 + (x1 + x2) ** 2 + x3 ** 2)) == 0
    assert all(e > 0 for e in GF.eigenvals())
    e1, e2, e3 = sp.eye(3).col(0), sp.eye(3).col(1), sp.eye(3).col(2)
    assert ipG(GF, e1, e2) == 1 and ipG(GF, e1, e1) == 2 and ipG(GF, e2, e2) == 2
    assert sp.acos(sp.Rational(1, 2)) == sp.pi / 3
    w2, w3 = sp.Matrix([1, -2, 0]), e3
    assert ipG(GF, e1, w2) == 0 and ipG(GF, e1, w3) == 0 and ipG(GF, w2, w3) == 0
    assert ipG(GF, w2, w2) == 6 and ipG(GF, w3, w3) == 1
    xF = sp.Matrix([1, 1, 1])
    cF = [ipG(GF, xF, b) / ipG(GF, b, b) for b in (e1, w2, w3)]
    assert cF == [sp.Rational(3, 2), sp.Rational(-1, 2), 1]
    assert xF == cF[0] * e1 + cF[1] * w2 + cF[2] * w3
    R['eF_G'] = L(GF)
    R['eF_q'] = r'2x_1^2+2x_1x_2+2x_2^2+x_3^2=x_1^2+x_2^2+(x_1+x_2)^2+x_3^2'
    R['eF_Ge1'], R['eF_Gw2'] = vec(*(GF * e1)), vec(*(GF * w2))
    R['eF_w2'] = vec(*w2)
    R['eF_ip1'], R['eF_ip2'], R['eF_ip3'] = [sp.latex(ipG(GF, xF, b)) for b in (e1, w2, w3)]
    R['eF_n1'], R['eF_n2'], R['eF_n3'] = [sp.latex(ipG(GF, b, b)) for b in (e1, w2, w3)]
    R['eF_c'] = vec(*cF)
    R['eF_chk'] = vec(*(cF[0] * e1 + cF[1] * w2 + cF[2] * w3))
    R['eF_Gw2v'] = vec(*(GF * w2))

    # 12.R.1 ripasso: autovalori di una simmetrica e coordinate
    AR = sp.Matrix([[2, 1], [1, 2]])
    assert AR.eigenvals() == {3: 1, 1: 1}
    r1, r2 = sp.Matrix([1, 1]), sp.Matrix([1, -1])
    assert AR * r1 == 3 * r1 and AR * r2 == r2 and ip(r1, r2) == 0
    xr = sp.Matrix([3, 1])
    cr = [ip(xr, r) / nrm2(r) for r in (r1, r2)]
    assert cr == [2, 1] and xr == cr[0] * r1 + cr[1] * r2
    R['eR_A'], R['eR_x'] = L(AR), vec(*xr)
    R['eR_c'] = vec(*cr)

    # ---------- Crocette ----------
    # 12.c.1 (B): quale e un prodotto scalare
    assert all(e > 0 for e in sp.Matrix([[3, 1], [1, 1]]).eigenvals())         # 3x1y1+x1y2+x2y1+x2y2
    assert sp.Matrix([[1, 2], [2, 1]]).det() < 0                                # x1y1+2(..)+x2y2 non def.
    assert sp.Matrix([[1, 1], [1, 1]]).det() == 0                               # semidefinita
    # 12.c.3 (A): |<v,w>| = ||v|| ||w|| => dipendenti; esempio numerico
    # 12.c.4 (C)
    # 12.c.5: coordinate in {(1,1),(1,-1)} di (3,1)
    cb = [sp.Rational(ip([3, 1], b), nrm2(b)) for b in ([1, 1], [1, -1])]
    assert cb == [2, 1] and [ip([3, 1], b) for b in ([1, 1], [1, -1])] == [4, 2]

    # ---------- Esempi Parte C ----------
    Gc = sp.Matrix([[1, -1], [-1, 2]])
    assert ipG(Gc, [1, 0], [1, 1]) == 0 and Gc == Gc.T and all(e > 0 for e in Gc.eigenvals())
    assert sp.expand(ipG(Gc, xv, xv) - ((x1 - x2) ** 2 + x2 ** 2)) == 0
    R['ec_G'] = L(Gc)
    R['ec_q'] = r'x_1^2-2x_1x_2+2x_2^2=(x_1-x_2)^2+x_2^2'
    assert sp.sqrt(nrm2([3, 0])) == sp.sqrt(nrm2([1, 0])) + sp.sqrt(nrm2([2, 0]))
    return R
