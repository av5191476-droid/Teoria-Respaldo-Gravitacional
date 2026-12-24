# Correspondencia entre el artículo y el código

| Artículo | Código | Prueba |
| --- | --- | --- |
| Prop. 2.1, Schwarzschild sobrevive | `simbolico.residuos_schwarzschild` | `test_schwarzschild_sobrevive_sin_riemann` |
| Ec. 2.2, residuo de Riemann | `simbolico.residuos_schwarzschild` | `test_residuo_de_riemann` |
| Ecs. 2.3 a 2.5, métrica, T y S | `simbolico.correccion_eta` | `test_metrica_y_termodinamica`, `test_entropia_coincide_con_energia_libre` |
| Ecs. 2.6 a 2.9, espectro y potencial | `espectro` | `test_tfg_tiene_escalar_taquionico`, `test_ejemplo_hrg_estable_y_finito` |
| Sec. 3, modelo de Hayward | `hayward` | `test_horizontes_son_ceros` y siguientes |
| Prop. 4.1, ley de reparto | `informacion.simular_reparto` | `test_ley_de_reparto` |
| Prop. 4.2 y Tabla 1, cota del cuello | `informacion.cota_cuello`, `ficha_cuello` | `test_cuello_en_simulacion`, `test_tabla_1` |
| Ec. 4.7, Singleton cuántica | `informacion.perdida_tolerable` | `test_singleton` |
| Prop. 5.1, rebote | `rebote.factor_escala` | `test_friedmann_modificada` |
| Ecs. 5.3 y 5.4, tiempos | `rebote.tiempo_page`, `probabilidad_restauracion` | `test_competencia_de_tiempos` |

## Sin código todavía

- Conjetura 1: búsqueda numérica de un núcleo regular en la acción completa.
- Constante C de la ec. 6.1: frecuencias de vibración.
- Conjeturas 2, 3 y 4: no hay un modelo microscópico que simular.
