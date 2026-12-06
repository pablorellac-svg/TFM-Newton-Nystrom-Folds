# TFM — Metodología Newton–Nyström adaptativa para folds simples en ecuaciones integrales no lineales

Pablo Orellana Cuenca — Máster en Ingeniería Matemática y Computación, UNIR.
Material computacional de la tercera entrega: capítulo 4 y anexos A y B.

## Resultados

| Caso | Referencia continua | Discretización | Orden observado |
|---|---:|---|---:|
| Bratu R4 | 3.513830719125161 | PI2 | 4 |
| Viga R7 | 0.756283730068554 kN | Gauss compuesto de dos puntos | 2 |

Nyström discretiza el operador; Moore–Spence localiza el fold. R7 incluye continuación pseudo-arco para explorar la rama. Los estimadores reducido y aumentado aproximan la corrección entre niveles; el controlador original se conserva. No son cotas certificadas del error continuo, ni se demuestra ahorro de coste evitando el fold fino. El refinamiento es global.

R7 modela una viga inicialmente recta, biarticulada, con acortamiento axial impuesto y carga central. La equivalencia con las ecuaciones estáticas de Chen y Hung (2012), DOI: 10.1016/j.apm.2011.09.013, se verifica para el régimen simétrico e*=1.2. La fórmula explícita del artículo para el régimen asimétrico no se aplica a este caso. La referencia trigonométrica se deriva del modelo continuo; no es validación experimental ni dinámica.

## Estructura

- `bratu/`: código original R4, datos auditados y archivados, figuras.
- `viga_recta/`: código original R7, resultados archivados, figuras.
- `verificacion/Bratu_PI2/`: verificación independiente de PI2.
- `verificacion/Chen_Hung/`: comparación modal y trigonométrica.
- `ejemplos/`: diagnóstico del recorrido integral del Anexo B.
- `docs/`: informes de auditoría (redactados para la memoria; algunas rutas se refieren al proyecto LaTeX).

## Reproducción

Desde la raíz del repositorio, en un entorno virtual con Python 3.13.5 para repetir el entorno auditado:

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-auditoria.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python bratu/verificar_R4.py
(cd viga_recta && python referencia_espectral_recta.py && python estudio.py && python continuacion_recta.py && python verificar.py && python graficos.py)
(cd verificacion/Bratu_PI2 && python verificacion_PI2_Bratu_independiente.py)
python verificacion/Chen_Hung/verificar_chen_hung.py
python ejemplos/verificar_recorrido.py
```

En Windows PowerShell, activar con `.venv\Scripts\Activate.ps1` y definir cada variable con `$env:OPENBLAS_NUM_THREADS="1"`, `$env:OMP_NUM_THREADS="1"`, `$env:MPLBACKEND="Agg"`. Ejecutar las instrucciones de cada carpeta individualmente.

Las ejecuciones pueden sobrescribir CSV y figuras de salida; preservar una copia o usar una rama de trabajo. Los tiempos y últimas cifras pueden variar según plataforma y BLAS. Los CSV conservan precisión completa; el redondeo de la memoria es de presentación.

## Citación y difusión

Versión propuesta para la tercera entrega: `v0.2.0` (crear etiqueta después de publicar y verificar los archivos). La licencia y las condiciones de difusión deben ser confirmadas por el autor y la universidad antes de asignar una licencia abierta. No se incluyen artículos de terceros ni la memoria completa.
