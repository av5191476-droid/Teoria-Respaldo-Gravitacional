import pytest
import sympy as sp

from hrg import simbolico as s

M, r, eta = s.M, s.r, s.eta


@pytest.fixture(scope="module")
def residuos():
    return s.residuos_schwarzschild()


@pytest.mark.parametrize("termino", ["gamma", "alpha", "beta"])
def test_schwarzschild_sobrevive_sin_riemann(residuos, termino):  # Prop. 2.1
    assert residuos[termino] == (0, 0)


def test_residuo_de_riemann(residuos):  # ec. (2.2)
    EN, Ef = residuos["eta"]
    assert sp.simplify(EN - 720 * M**2 * (r - 2 * M) / r**7) == 0
    assert sp.simplify(Ef + 144 * M**2 / r**6) == 0


def test_metrica_y_termodinamica():  # ecs. (2.3)-(2.5)
    c = s.correccion_eta()
    assert sp.simplify(c["h"] + 24 * M**2 * (3 * r - 5 * M) / r**7) == 0
    assert sp.simplify(c["n"] + 12 * M**2 / r**6) == 0
    assert sp.simplify(c["r_mas"] - 2 * M - 3 * eta / (8 * M**3)) == 0
    assert sp.simplify(c["S"] - 4 * sp.pi * M**2 + 3 * sp.pi * eta / (2 * M**2)) == 0


def test_entropia_coincide_con_energia_libre():
    c = s.correccion_eta()
    assert sp.simplify(c["dF"] + sp.diff(c["S"], eta) / (8 * sp.pi * M)) == 0


def test_variable_invalida():
    with pytest.raises(ValueError):
        s.euler_lagrange(sp.Integer(0), "A", 1, s.F0)
