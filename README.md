# HRG: Hipótesis del Respaldo Gravitacional

Código de apoyo para una teoría especulativa: los agujeros negros como servidores de respaldo de universos. Reproduce y comprueba los cálculos del artículo incluido en `articulo/`.

**Qué demuestra y qué no.** Las pruebas verifican que las matemáticas son coherentes. No demuestran que la teoría describa la naturaleza: ninguna observación la respalda y nada ha pasado revisión por pares.

## Instalación

Requiere Python 3.10 o posterior.

```bash
python -m venv .venv
source .venv/bin/activate      # en Windows: .venv\Scripts\activate
pip install -e ".[dev]"
pytest
```

## Uso

```bash
hrg capacidad 10                      # agujero negro de 10 masas solares
hrg espectro --alpha 5 --beta 5       # ¿hay taquiones?
hrg horizontes 3 1                    # modelo de Hayward, M = 3 y l = 1
hrg reparto --mensaje 4 --padre 16 --hijo 8
hrg verificar                         # repite las derivaciones simbólicas
python scripts/generar_resultados.py  # figuras y tabla
```

Desde Python:

```python
from hrg.informacion import simular_reparto
x = simular_reparto(d_mensaje=4, d_padre=16, d_hijo=8)
print(x.phi_padre + x.phi_hijo)  # 1, salvo redondeo
```

## Estructura

```
src/hrg/
  constantes.py    unidades de Planck y entropía
  simbolico.py     ecuaciones de campo reducidas y corrección de Riemann
  espectro.py      taquiones y potencial
  hayward.py       modelo efectivo con dos horizontes
  informacion.py   ley de reparto, cota del cuello y semilla
  rebote.py        rebote y tiempos
  cli.py           orden hrg
tests/             pruebas automáticas
scripts/           generación de figuras y tablas
resultados/        figuras y tabla ya generadas
docs/              correspondencia con el artículo y hoja de ruta
articulo/          fuente LaTeX y PDF
```

## Límites

- El modelo de Hayward es ilustrativo. No se ha derivado de la acción propuesta.
- La cota del cuello supone que el principio holográfico vale en el horizonte interno.
- `simular_reparto` usa sistemas pequeños y aleatorios, no un agujero negro real.
- Falta el integrador de las ecuaciones completas. Es el primer paso de `docs/hoja_de_ruta.md`.

## Origen

Parte de la acción estudiada por E. Margalejo Hernández en su Trabajo Fin de Grado, TAZ-TFG-2024-4631. Las demás referencias están en el artículo.

## Licencia

Sin definir. Añade un archivo `LICENSE` antes de publicar si quieres que otras personas puedan reutilizar el código.
