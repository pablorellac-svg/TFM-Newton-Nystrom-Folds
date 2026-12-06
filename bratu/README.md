> Copia del README original. Este anexo incluye el programa numérico; no incluye los generadores de la nota técnica original citados abajo.

# R4 — Integración por producto y control del parámetro de fold

Entrega técnica nueva del TFM de Pablo Orellana Cuenca. Continúa R3 sin modificarlo.

## Ejecutar

```bash
python -m pip install -r requirements.txt
OPENBLAS_NUM_THREADS=1 python verificar_R4.py
```

El cálculo requiere Python, NumPy, SciPy y Matplotlib. El PDF requiere pdflatex con Babel español, Latin Modern, microtype, amsmath/amssymb, geometry, booktabs, tabularx, enumitem, xcolor, fancyhdr, xurl, hyperref y graphicx. Todos los recursos de la nota están incluidos; no depende de la carpeta R3.

## Formulación

Bratu: -u'' = lambda exp(u), u(0)=u(1)=0. Núcleo G(x,s)=min(x,s)(1-max(x,s)). Se comparan Simpson global (SG) y la integración por producto cuadrática (PI2). Esta última interpola exp(u) en cada panel de tres nodos e integra exactamente Green por ramas contra cada base local, con Gauss de dos puntos en cada rama polinómica.

La ecuación del fold es aumentada y tiene Jacobiano analítico. Se normaliza el modo por su valor central. La transferencia utiliza el mismo operador reconstruido del nivel grueso. Los datos incluyen estados y modos de cada malla, además de errores, diagnósticos y estimadores.

## Controlador

Refinamiento GLOBAL por duplicación de subintervalos. Exige cuatro niveles como mínimo para comparar dos órdenes observados consecutivos. No selecciona paneles localmente. Usa ambos estimadores y un margen 1.25 para estimar el error de la malla fina. Devuelve el fold fino resuelto, sin reemplazar su parámetro por una extrapolación.

`controller(method, tol)` no recibe ni consulta la solución exacta. La referencia exacta se calcula al finalizar todas las decisiones, sólo para auditar. Las soluciones en caché se comparten entre tolerancias; las decisiones sólo consultan su prefijo de niveles.

El máximo es 321 nodos. Al alcanzar ese límite sin satisfacer el criterio devuelve `limite_nodos_sin_aceptar`; el estado devuelto en ese caso NO es una solución aceptada. Los umbrales son heurísticos y el indicador no es una cota certificada.

## Resultados

PI2 presenta orden cuatro. En n=321: lambda=3.5138307197654894, error 6.40328e-10. Acepta tol=1e-9, rechaza tol=1e-12 bajo el límite configurado. No se afirma número óptimo de nodos. La efectividad en la última transición está afectada por redondeo.

- `resultados/convergencia_R4.csv`: error, orden, tiempos parciales y diagnósticos de fold.
- `resultados/estimadores_R4.csv`: correcciones, índices y defecto adjunto.
- `resultados/controlador_R4.csv`: decisiones y auditoría exacta posterior.
- `resultados/traza_controlador_R4.csv`: historial completo por tolerancia.
- `resultados/estado_*.csv`: estados y modos nodales.
- `resultados/resumen_R4.json`: versiones, controles y huella SHA-256 del script.
- `figuras/`: comparación de convergencia y efectividad.

Los tiempos corresponden a una ejecución con un hilo BLAS; son orientativos, no una campaña estadística. El script de la nota genera las tablas desde CSV; si se modifican niveles o métodos deben revisarse también sus cifras narrativas y conclusiones. La campaña R4 es independiente de R7.
