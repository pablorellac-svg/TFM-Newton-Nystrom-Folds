# TFM — Localización y control de folds mediante Newton–Nyström

**Máster en Ingeniería Matemática y Computación — Universidad Internacional de La Rioja (UNIR)**

Material computacional del **Capítulo 4** del Trabajo Fin de Estudios, centrado en la estimación del error y el refinamiento adaptativo del parámetro crítico de ecuaciones integrales no lineales.

## Casos incluidos

1. **Bratu (R4).** Caso matemático con referencia crítica analítica, integración por producto PI2, estimadores adjuntos y controlador asintótico. **Aquí se adjuntan las figuras, el código fuente original R4 y los CSV para lograr reproducibilidad completa.**
2. **Viga inicialmente recta (R7).** Modelo Euler–Bernoulli con cinemática axial de von Kármán, acortamiento axial impuesto supercrítico y carga transversal central. Incluye código Python, referencias modal/espectral, continuación, Moore–Spence, refinamiento, estimadores y verificaciones dirigidas.

**Importante:** el pandeo axial inicial de la viga perfecta es una bifurcación de Euler. El *fold* se localiza en la trayectoria con carga transversal, sobre una rama previamente pandeada. El modelo no simula el salto dinámico ni certifica una resistencia estructural real.

## Estructura

```text
TFM-Newton-Nystrom-Folds/
├── README.md
├── requirements.txt
├── .gitignore
├── bratu/
│   ├── README.md
│   └── figuras/
├── viga_recta/
    ├── README.md
    ├── modelo_recta.py
    ├── green_nystrom_base.py
    ├── referencia_espectral_recta.py
    ├── estudio.py
    ├── continuacion_recta.py
    ├── verificar.py
    ├── graficos.py
    ├── resultados/
    └── figuras/

```

## Reproducción del caso estructural R7

Requisitos: Python 3.10 o superior, NumPy, SciPy y Matplotlib.

```bash
python -m pip install -r requirements.txt
cd viga_recta
python referencia_espectral_recta.py
python estudio.py
python continuacion_recta.py
python verificar.py
python graficos.py
```

La ejecución completa del código pueden consumir tiempo de cálculo significativo. Para evitar variaciones de paralelismo numérico, el estudio original fijó `OPENBLAS_NUM_THREADS=1` antes de ejecutar las rutinas.

Los archivos en `viga_recta/resultados/` corresponden a la campaña R7 archivada; están incluidos para facilitar auditoría antes de repetir los cálculos.

## Alcance y evidencia

El error adjunto se utiliza para predecir correcciones del parámetro crítico **entre niveles discretos**. La efectividad próxima a uno no equivale a una cota rigurosa del error respecto al problema continuo. La comparación espectral de la viga recta es una verificación numérica independiente dentro de las mismas hipótesis del modelo, no validación experimental.

## Documentación

- `viga_recta/TFM_R7_VigaRecta_Fold.pdf`: nota técnica R7.

## Antes de publicar

Material sujeto a la Revisión con el Tutor acorde a las normas de difusión del TFM. La publicación de este código no implica atribuir novedad original a las técnicas previas de Nyström, Moore–Spence o estimación adjunta.

**Estado de reproducibilidad:** R7 contiene los scripts y datos originales; la reproducción completa de R4 requiere añadir su paquete original.
