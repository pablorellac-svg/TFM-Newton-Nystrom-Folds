# R7 — Viga inicialmente recta, bifurcación de Euler y fold lateral

Estudio exploratorio reproducible para el TFM. Fecha: 16 de octubre de 2026. Modelo Euler–Bernoulli con deformación axial von Kármán y acortamiento axial **impuesto**, tras el cual se aplica una carga transversal central.

## Resultado principal

- Viga inicialmente **recta**: z0(x) = 0.
- L=4 m; b=0.20 m; h=0.10 m; E=30 GPa; material elástico (sin ablandamiento).
- Pcr_Euler = 308.425137534 kN, acortamiento crítico = 2.056167584 mm.
- Acortamiento impuesto = 2.467401100 mm (1.20 × Δcr); compresión prebuckling N0=370.110165 kN.
- Fold lateral del modelo modal: Q*=0.756296351 kN, d*=-14.907120 mm.
- Referencia espacial espectral, hasta armónico 2047 (1024 impares): Q*=0.756283730 kN, d*=-14.874154 mm.
- Nyström, 512 nodos: Q*=0.756304075 kN; diferencia frente al espectral = 2.03445e-5 kN.
- Índices de efectividad de último refinamiento, reducido/aumentado: 1.000007562 / 0.999992433.
- 22/22 pruebas dirigidas correctas.

## Reproducción

Con Python ≥3.10 y NumPy, SciPy, Matplotlib instalados:

```bash
OPENBLAS_NUM_THREADS=1 python referencia_espectral_recta.py
OPENBLAS_NUM_THREADS=1 python estudio.py
OPENBLAS_NUM_THREADS=1 python continuacion_recta.py
OPENBLAS_NUM_THREADS=1 python verificar.py
OPENBLAS_NUM_THREADS=1 python graficos.py
```

`green_nystrom_base.py` contiene el operador Green y el corrector Moore–Spence **reutilizados y preservados de la campaña R6**, incluido su encabezado original; `modelo_recta.py` impone `z0=0` y cambia expresamente la condición axial a acortamiento prescrito. No se requieren los archivos anteriores para ejecutar este paquete.

## Fuentes LaTeX

Este anexo contiene los scripts y resultados de la campaña R7; la exposición y sus figuras se incluyen en la memoria MIMC principal. No es necesario compilar la nota técnica independiente del paquete R7 original.

## Estructura

- `modelo_recta.py`: modelo y fórmula modal cerrada.
- `green_nystrom_base.py`: Green, quadratura Nyström y Newton Moore–Spence base R6.
- `referencia_espectral_recta.py`: contraste independiente por serie seno.
- `estudio.py`: refinamiento Nyström, dos estimadores adjuntos y controlador interlevel.
- `continuacion_recta.py`: pseudo-arclength a partir de una rama pandeada negativa.
- `verificar.py`: 22 verificaciones matemático-numéricas, incluido Jacobiano y Hessiano por diferencias finitas.
- `graficos.py`: figuras construidas a partir de los resultados CSV.
- `resultados/`: convergencia, estimadores, estudio de compresión, controlador, continuación, verificaciones y metadatos.

## Límites y distinciones

1. **No** se ha demostrado un fold por carga transversal aislada en una viga recta sin compresión. En el modelo elástico reducido la respuesta es monótona si N0 ≤ Ncr.
2. Bajo acortamiento supercrítico, la rectitud es una configuración **inestable**. La rama pandeada debe ser seleccionada por perturbación o imperfección infinitesimal; no se simula esa selección dinámicamente.
3. Bajo compresión axial pura controlada por Delta, el punto clásico de Euler es una **bifurcación**, no un fold simple. Al aplicar una carga transversal a una rama pandeada, emerge un fold de la curva Q–d.
4. Acortamiento impuesto y fuerza axial muerta constante son condiciones de control distintas. Las fórmulas y conclusiones aquí corresponden exclusivamente al primer caso.
5. El modelo usa von Kármán y Euler–Bernoulli, no elasticidad geométricamente exacta; los cálculos no representan una validación experimental ni un criterio de capacidad resistente real.
6. La concordancia espectral/Nyström y la efectividad del estimador apoyan precisión numérica en este problema; no certifican cotas de error hacia el continuo.
