from math import log, pi, sqrt

import numpy as np
import pytest

from hrg import cli, espectro as e, hayward as h, informacion as i, rebote as b


# --- espectro (sección 2.4)
def test_tfg_tiene_escalar_taquionico():
    for ac, K in ((e.TFG_MODERADO, 0.5946), (e.TFG_DOMINANTE, 0.2236)):
        assert not ac.sin_taquiones
        assert ac.polos_taquionicos() == {"espin0": pytest.approx(K, abs=1e-4)}


def test_ejemplo_hrg_estable_y_finito():
    ac = e.HRG_EJEMPLO
    assert ac.sin_taquiones
    assert (ac.q2, ac.q0) == (9, 12)
    assert e.potencial(1e-4, ac) == pytest.approx(e.potencial_central(ac), rel=1e-4)
    assert e.potencial(200.0, ac) == pytest.approx(-1 / 200, rel=1e-9)


def test_limite_newtoniano():
    assert e.potencial(3.0, e.Acoplamientos(0, 0)) == pytest.approx(-1 / 3)


# --- Hayward (sección 3)
@pytest.mark.parametrize("M", [1.31, 3.0, 1e3, 1e6])
def test_horizontes_son_ceros(M):
    rm, rp = h.horizontes(M, 1.0)
    assert 1 < rm < sqrt(3) < rp
    for x in (rm, rp):
        assert 2 * M * (x**2 - 1) == pytest.approx(x**3, rel=1e-6)


def test_casos_limite_hayward():
    assert h.horizontes(1.0, 1.0) == ()
    assert h.horizontes(h.masa_critica(2.0), 2.0) == (pytest.approx(2 * sqrt(3)),)
    assert h.temperatura(1e4, 1.0) == pytest.approx(1 / (8 * pi * 1e4), rel=1e-6)
    with pytest.raises(ValueError):
        h.temperatura(1.0, 1.0)


def test_gravedad_superficial_es_derivada_de_f():
    for x in h.horizontes(3.0, 1.0):
        d = 1e-6
        num = (h.f(x + d, 3, 1) - h.f(x - d, 3, 1)) / (4 * d)
        assert h.gravedad_superficial(x, 1.0) == pytest.approx(num, rel=1e-6)


def test_temperatura_maxima():
    T = [h.temperatura(m, 1.0) for m in np.linspace(1.3, 5, 4000)]
    assert max(T) == pytest.approx(h.temperatura_maxima(1.0), rel=1e-5)


# --- información (sección 4)
@pytest.mark.parametrize("dims", [(2, 2, 2), (4, 16, 8), (4, 2, 32), (3, 5, 7)])
def test_ley_de_reparto(dims):
    for semilla in range(3):
        x = i.simular_reparto(*dims, semilla)
        assert x.phi_padre + x.phi_hijo == pytest.approx(1, abs=1e-9)


def test_cuello_en_simulacion():
    d_m, d_hijo = 16, 2
    x = i.simular_reparto(d_m, 64, d_hijo)
    assert x.phi_hijo <= log(d_hijo) / log(d_m) + 1e-9


def test_casos_extremos_de_reparto():
    assert i.simular_reparto(4, 8, 1).phi_padre == pytest.approx(1)
    assert i.simular_reparto(4, 1, 8).phi_hijo == pytest.approx(1)


def test_tabla_1():
    c = i.ficha_cuello(10)
    assert c.entropia_total == pytest.approx(1.05e79, rel=0.01)
    assert c.phi_densidad_planck == pytest.approx(2.8e-53, rel=0.02)
    assert c.bits_semilla == pytest.approx(4.3e26, rel=0.02)


def test_singleton():
    assert i.perdida_tolerable(5, 1) == 2
    assert all(i.perdida_tolerable(n, 1) < n / 2 for n in range(1, 50))


# --- rebote (sección 5)
def test_friedmann_modificada():
    tau, d = 0.37, 1e-6
    a = b.factor_escala(tau)
    H = (b.factor_escala(tau + d) - b.factor_escala(tau - d)) / (2 * d * a)
    rho = a**-3
    assert H**2 == pytest.approx(8 * pi / 3 * rho * (1 - rho), rel=1e-6)


def test_competencia_de_tiempos():
    assert b.probabilidad_restauracion(10, p=2) == 1
    assert b.probabilidad_restauracion(10, p=4) < 1e-30
    assert b.tiempo_page(10) == pytest.approx(1.35e70, rel=0.01)


# --- línea de órdenes
@pytest.mark.parametrize("args", [["capacidad", "10"], ["espectro", "--alpha", "5", "--beta", "5"],
                                  ["horizontes", "3", "1"], ["reparto"]])
def test_cli(args, capsys):
    cli.main(args)
    assert capsys.readouterr().out


def test_cli_rechaza_masa_negativa():
    with pytest.raises(SystemExit):
        cli.main(["capacidad", "-1"])
