"""Ecuaciones de campo reducidas, con álgebra simbólica (secciones 2.2 y 2.3).

Métrica: ds^2 = -N^2 f dt^2 + dr^2/f + r^2 dOmega^2. Tras integrar por partes,
T box T se sustituye por -(nabla T)^2. Unidades G = c = 1.
"""
from functools import lru_cache
from itertools import product

import sympy as sp

t, r, th, ph = sp.symbols("t r theta phi", positive=True)
M, eta = sp.symbols("M eta", positive=True)
N, f = sp.Function("N")(r), sp.Function("f")(r)
X, I4 = (t, r, th, ph), range(4)
F0 = 1 - 2 * M / r
ORDEN = 4  # orden de derivadas conservado en las densidades


def _christoffel(g, gi):
    return [[[sp.simplify(gi[a, a] * (sp.diff(g[a, b], X[c]) + sp.diff(g[a, c], X[b])
              - sp.diff(g[b, c], X[a])) / 2) for c in I4] for b in I4] for a in I4]


def _riemann(g, G):
    salida = {}
    for a, b, c, d in product(I4, repeat=4):
        v = sp.diff(G[a][b][d], X[c]) - sp.diff(G[a][b][c], X[d])
        v += sum(G[a][c][s] * G[s][b][d] - G[a][d][s] * G[s][b][c] for s in I4)
        v = sp.simplify(g[a, a] * v)
        if v != 0:
            salida[a, b, c, d] = v
    return salida


def _derivada_covariante(T, rango, G):
    salida = {}
    for idx in product(I4, repeat=rango):
        for m in I4:
            v = sp.diff(T.get(idx, 0), X[m])
            for p, s in product(range(rango), I4):
                j = idx[:p] + (s,) + idx[p + 1:]
                if G[s][m][idx[p]] != 0 and j in T:
                    v -= G[s][m][idx[p]] * T[j]
            v = sp.simplify(v)
            if v != 0:
                salida[idx + (m,)] = v
    return salida


def _norma2(T, gi):
    total = 0
    for idx, v in T.items():
        total += v**2 * sp.prod([gi[a, a] for a in idx])
    return sp.simplify(total)


@lru_cache(maxsize=1)
def densidades() -> dict:
    """Densidades N r^2 L de los términos gamma, alpha, beta y eta."""
    g = sp.diag(-N**2 * f, 1 / f, r**2, r**2 * sp.sin(th) ** 2)
    gi = g.inv()
    G = _christoffel(g, gi)
    Rm = _riemann(g, G)
    Ric = {}
    for b, d in product(I4, repeat=2):
        v = sp.simplify(sum(gi[a, a] * Rm.get((a, b, a, d), 0) for a in I4))
        if v != 0:
            Ric[b, d] = v
    R = sp.simplify(sum(gi[a, a] * Ric.get((a, a), 0) for a in I4))
    peso = N * r**2
    return {
        "gamma": peso * R,
        "alpha": -peso * f * sp.diff(R, r) ** 2,
        "beta": -peso * _norma2(_derivada_covariante(Ric, 2, G), gi),
        "eta": -peso * _norma2(_derivada_covariante(Rm, 4, G), gi),
    }


def euler_lagrange(L, variable: str, N0, f0):
    """Derivada funcional de L respecto de 'N' o 'f', evaluada en (N0, f0)."""
    if variable not in ("N", "f"):
        raise ValueError("variable debe ser 'N' o 'f'")
    campos = [sp.diff(q, r, i) if i else q for q in (N, f) for i in range(ORDEN + 1)]
    simbolos = sp.symbols(f"v0:{len(campos)}")
    # de mayor a menor orden, para no sustituir dentro de una derivada
    pares = sorted(zip(campos, simbolos), key=lambda p: -(p[0].derivative_count if p[0].is_Derivative else 0))
    P = L.doit().subs(pares)
    fondo = {s: (sp.diff(q0, r, i) if i else q0)
             for s, (q0, i) in zip(simbolos, [(q, i) for q in (sp.sympify(N0), sp.sympify(f0)) for i in range(ORDEN + 1)])}
    inicio = 0 if variable == "N" else ORDEN + 1
    total = 0
    for i in range(ORDEN + 1):
        c = sp.simplify(sp.diff(P, simbolos[inicio + i]).subs(fondo))
        total += (-1) ** i * sp.diff(c, r, i)
    return sp.factor(sp.simplify(total))


def residuos_schwarzschild() -> dict:
    """(E_N, E_f) de cada término sobre Schwarzschild: Prop. 2.1 y ec. (2.2)."""
    return {n: (euler_lagrange(L, "N", 1, F0), euler_lagrange(L, "f", 1, F0)) for n, L in densidades().items()}


@lru_cache(maxsize=1)
def correccion_eta() -> dict:
    """Corrección a primer orden en eta: ecs. (2.3)-(2.5), con gamma = 1."""
    L = densidades()["eta"]
    EN, Ef = euler_lagrange(L, "N", 1, F0), euler_lagrange(L, "f", 1, F0)
    h = sp.factor(sp.integrate(sp.expand(EN / 2), r) / r)
    n = sp.factor(sp.integrate(sp.expand(-Ef / (2 * r)), r))
    rh = sp.expand(2 * M - eta * (h / sp.diff(F0, r)).subs(r, 2 * M))
    T = ((1 + eta * n) * sp.diff(F0 + eta * h, r)).subs(r, rh) / (4 * sp.pi)
    T = sp.simplify(sp.series(sp.simplify(T), eta, 0, 2).removeO())
    S = sp.integrate(sp.expand(sp.simplify(sp.series(1 / T, eta, 0, 2).removeO())), M)
    # control independiente: energía libre a temperatura fija
    en_fondo = sp.simplify(L.subs({N: sp.Integer(1), f: F0}).doit())
    dF = -sp.Rational(1, 4) * sp.integrate(en_fondo, (r, 2 * M, sp.oo))
    return {"h": h, "n": n, "r_mas": rh, "T": T, "S": sp.expand(S), "dF": sp.simplify(dF)}
