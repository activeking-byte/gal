"""Funzioni comuni agli script di verifica (SymPy).

Ogni content/calc/tNN.py espone calc() -> dict nome -> stringa LaTeX (senza delimitatori).
I valori vanno nella tappa tramite {{nome}}; le asserzioni negli script controllano che
i risultati scritti nelle soluzioni siano davvero quelli giusti.
"""
import sympy as sp


def L(x):
    """LaTeX nello stile del corso: matrici tra parentesi quadre."""
    if isinstance(x, (list, tuple)):
        x = sp.Matrix(x)
    if isinstance(x, sp.MatrixBase):
        righe = [' & '.join(sp.latex(e) for e in x.row(i)) for i in range(x.rows)]
        return r'\begin{bmatrix}' + r' \\ '.join(righe) + r'\end{bmatrix}'
    return sp.latex(x)


def aug(A, b):
    """Matrice completa [A|b] con la linea verticale."""
    A, b = sp.Matrix(A), sp.Matrix(b)
    righe = [' & '.join(sp.latex(e) for e in A.row(i)) + ' & ' + sp.latex(b[i]) for i in range(A.rows)]
    return (r'\left[\begin{array}{%s|c}' % ('c' * A.cols)) + r' \\ '.join(righe) + r'\end{array}\right]'


def vec(*xs):
    """Vettore colonna."""
    return L(sp.Matrix(xs))


def is_echelon(M):
    """Matrice a scala secondo la definizione del corso (numero di zeri iniziali crescente)."""
    M = sp.Matrix(M)
    prev = -1
    for i in range(M.rows):
        row = list(M.row(i))
        l = next((j for j, e in enumerate(row) if e != 0), M.cols)
        if l == M.cols:
            prev = M.cols
            continue
        if l <= prev:
            return False
        prev = l
    return True


def check_solution_set(A, b, p, dirs):
    """Verifica che {p + sum t_i d_i} sia esattamente l'insieme delle soluzioni di Ax=b."""
    A, b, p = sp.Matrix(A), sp.Matrix(b), sp.Matrix(p)
    assert A * p == b, 'il punto particolare non e una soluzione'
    D = sp.Matrix.hstack(*[sp.Matrix(d) for d in dirs]) if dirs else sp.zeros(A.cols, 0)
    for j in range(D.cols):
        assert A * D[:, j] == sp.zeros(A.rows, 1), 'una direzione non sta nel nucleo'
    assert D.rank() == D.cols, 'le direzioni non sono indipendenti'
    assert D.cols == A.cols - A.rank(), 'numero di parametri sbagliato'
