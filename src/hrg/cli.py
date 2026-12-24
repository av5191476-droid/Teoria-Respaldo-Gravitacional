"""Línea de órdenes: hrg capacidad | espectro | horizontes | reparto | verificar."""
import argparse

from . import espectro, hayward, informacion, rebote


def _capacidad(a):
    c = informacion.ficha_cuello(a.masa)
    print(f"Masa: {a.masa:g} masas solares")
    print(f"Capacidad total S/k_B:              {c.entropia_total:.2e}")
    print(f"Cota de restauración (r- = l_P):    {c.phi_nucleo_planck:.1e}")
    print(f"Cota (núcleo a densidad de Planck): {c.phi_densidad_planck:.1e}")
    print(f"Tamaño máximo de la semilla:        {c.bits_semilla:.1e} bits")
    print(f"Tiempo de Page:                     {rebote.tiempo_page(a.masa):.1e} años")
    print(f"Tiempo de rebote (p={a.p:g}, chi={a.chi:g}):   {rebote.tiempo_rebote(a.masa, a.p, a.chi):.1e} años")
    print(f"Prob. de restaurar antes de Page:   {rebote.probabilidad_restauracion(a.masa, a.p, a.chi):.3g}")


def _espectro(a):
    ac = espectro.Acoplamientos(a.alpha, a.beta, a.eta, a.gamma)
    print("Sin taquiones:", "sí" if ac.sin_taquiones else "no")
    for sector, K in ac.polos_taquionicos().items():
        print(f"  polo taquiónico en {sector}: K = {K:.3f}")


def _horizontes(a):
    h = hayward.horizontes(a.M, a.ell)
    print("Horizontes:", ", ".join(f"{x:.6g}" for x in h) or "ninguno")
    if h:
        print(f"Temperatura: {hayward.temperatura(a.M, a.ell):.4g}")


def _reparto(a):
    x = informacion.simular_reparto(a.mensaje, a.padre, a.hijo, a.semilla)
    print(f"phi_padre = {x.phi_padre:.6f}\nphi_hijo  = {x.phi_hijo:.6f}\nsuma      = {x.phi_padre + x.phi_hijo:.6f}")


def _verificar(a):
    from . import simbolico
    print("Residuos (E_N, E_f) sobre Schwarzschild:")
    for nombre, par in simbolico.residuos_schwarzschild().items():
        print(f"  {nombre:6s} {par}")
    print("Corrección a primer orden en eta:")
    for nombre, v in simbolico.correccion_eta().items():
        print(f"  {nombre:6s} {v}")


def main(argv=None):
    p = argparse.ArgumentParser(prog="hrg", description="Cálculos de la Hipótesis del Respaldo Gravitacional")
    s = p.add_subparsers(dest="orden", required=True)
    q = s.add_parser("capacidad", help="capacidad, semilla y tiempos de un agujero negro")
    q.add_argument("masa", type=float, help="masas solares")
    q.add_argument("--p", type=float, default=2.0)
    q.add_argument("--chi", type=float, default=1.0)
    q.set_defaults(func=_capacidad)
    q = s.add_parser("espectro", help="busca taquiones para unos acoplamientos")
    for n in ("alpha", "beta"):
        q.add_argument(f"--{n}", type=float, required=True)
    q.add_argument("--eta", type=float, default=0.0)
    q.add_argument("--gamma", type=float, default=1.0)
    q.set_defaults(func=_espectro)
    q = s.add_parser("horizontes", help="horizontes del modelo de Hayward")
    q.add_argument("M", type=float)
    q.add_argument("ell", type=float)
    q.set_defaults(func=_horizontes)
    q = s.add_parser("reparto", help="simula el reparto de información")
    q.add_argument("--mensaje", type=int, default=4)
    q.add_argument("--padre", type=int, default=16)
    q.add_argument("--hijo", type=int, default=8)
    q.add_argument("--semilla", type=int, default=0)
    q.set_defaults(func=_reparto)
    q = s.add_parser("verificar", help="repite las derivaciones simbólicas")
    q.set_defaults(func=_verificar)
    a = p.parse_args(argv)
    try:
        a.func(a)
    except ValueError as e:
        p.error(str(e))


if __name__ == "__main__":
    main()
