# Auditoría del código original R4 — Bratu

**5 de diciembre de 2026.** Fuente: `TFM_Matematico_R4_Reproducible.zip`, programa `verificar_R4.py`. Se ejecutó una copia sin modificar, con `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`. Se conservaron los CSV archivados antes de ejecutar. No se volvió a ejecutar R7 ni se modificaron los resultados publicados.

## Identidad y reproducción

- SHA-256 del programa: `8a0e09401b785838393b2e0eed9fa1fff69dfbed21b72db483ebd368bce376ad` (coincide con el JSON archivado).
- Entorno de auditoría: Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8. La versión archivada de Python es 3.12.14; los restantes campos del JSON de resumen coinciden.
- Los 16 CSV coinciden exactamente en todos los campos no temporales (12 estados nodales, convergencia, estimadores, controlador y traza). Se excluyen `setup_seconds`, `solve_seconds`, `estimacion_seconds` de la comparación. Consulte `reproducibilidad/R4/comparacion_archivo_original.csv`.
- Las aserciones del programa concluyeron sin fallos. No se contabilizan como una batería independiente de pruebas unitarias.

## Correspondencia teórica

| Función | Verificación |
|---|---|
| `matrix` | SG compuesto; PI2 interpola el factor suave con bases P2 y divide el panel en la diagonal del Green; Gauss de dos puntos en cada rama. |
| `augmented` | Bloques A, B, b, d correctos; orden (u, phi, lambda); normalización fija central. |
| `solve_fold` | Inicialización trigonométrica independiente de la referencia exacta, corrector con jacobiano analítico; diagnósticos de singularidad, transversalidad, no degeneración. |
| `estimate` | Reconstrucción integral gruesa sobre nodos finos, renormalización de phi, SVD para el reducido y resolución transpuesta para el aumentado. |
| `controller` | Requiere al menos cuatro niveles, tres diferencias de signo común, dos órdenes observados dentro de 0.5 del orden esperado y diferencia entre órdenes menor que 0.25, concordancia de signos y discrepancia entre adjuntos no mayor del 20% del máximo. Acepta nivel fino; factor 1.25, orden mínimo de las dos tasas y término algebraico. |

## Resultados y límites

- Momentos PI2 fuera de malla: 4.16333634234434e-17; error relativo direccional del jacobiano: 1.30886190774504e-10.
- PI2 n=321: lambda=3.5138307197654894, error 6.403282348799166e-10, orden observado 3.9999475948423737.
- Último par PI2: I_R=0.9999997732304999, I_A=0.9999997675750354. La última corrección es pequeña y el redondeo influye en la efectividad.
- Diez decisiones: cinco aceptaciones y cinco límites sin aceptar; todas las aceptaciones cumplen la tolerancia frente a la referencia analítica evaluada al final. PI2 acepta 1e-3 y 1e-5 con n=81, 1e-7 con n=161, 1e-9 con n=321; no acepta 1e-12. SG acepta solamente 1e-3 con n=81.
- El controlador calcula el fold fino para las diferencias y las comprobaciones de régimen. Los estimadores son útiles como predictores de correcciones, pero la implementación no acredita evitar el solve fino ni reducir tiempos frente a alternativas. El término algebraico es linealizado, no certificado. La cuadratura y la convergencia teórica no convierten el margen 1.25 en garantía universal. No existe adaptación espacial local.

## Cambios en la memoria

Secciones de normalización de Bratu, control adaptativo, aportación propia, conclusiones y anexo de reproducibilidad actualizadas. Se conservan los resultados, la bibliografía y el estilo de la versión anterior. La auditoría no sustituye una revisión formal de las demostraciones ni el contraste externo del modelo R7.
