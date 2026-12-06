# Auditoría científica del estado del arte y de la aportación del TFM

**Fecha de revisión:** 5 de diciembre de 2026. **Base:** `memoria_MIMC.tex` de `TFM_MIMC_revision_cientifica_integrada.zip`. Se revisan el capítulo 2, el apartado 4.6.1 y los pasajes del capítulo 4 que deben remitir a antecedentes directos. Se preservan el modelo, las tablas de resultados, las pruebas ya documentadas, las figuras y las etiquetas de ecuaciones.

## 1. Método y alcance

Revisión bibliográfica dirigida, no sistemática: búsquedas por títulos, autores y términos combinados (`turning points`, `Hammerstein`, `Nyström`, `Green's function`, `product integration`, `adjoint error control`, `buckled beam midpoint force`), contrastadas con páginas editoriales, resúmenes, registros de repositorios universitarios y catálogos. No se realizó un cotejo exhaustivo de todos los teoremas en texto completo; cuando solo se consultó un resumen no se atribuye a la publicación un resultado más específico que el que este respalda. En particular, los artículos estructurales se comparan por configuración y modelo descrito, no por una reproducción de todas sus ecuaciones. La ausencia de una coincidencia exacta entre los trabajos localizados no prueba novedad mundial.

## 2. Matriz de trazabilidad científica, resultado por resultado

| Resultado de la memoria | Antecedente | Qué es defendible como trabajo desarrollado | Límite de la afirmación |
|---|---|---|---|
| Representación integral de Bratu y referencia analítica (4.3.1) | Kafri y Khuri (2016); teoría de Green, Kress (2014) | Deducción, normalización del modo crítico y uso del valor analítico para verificar el error | No reivindicar la solución exacta ni la formulación integral como nuevas |
| Newton–Nyström (3.3, 4.2) | Atkinson (1997); Ortega y Rheinboldt (1970); Barrera et al. (2022); Fermo et al. (2025) | Implementación para cada operador y derivación de sus matrices | No atribuir novedad general al método |
| Moore–Spence: regularidad del sistema aumentado (4.2.2) | Moore y Spence (1980) | Demostración explicativa y especialización algebraica a Bratu y R7 | Teoría conocida, no un nuevo teorema de regularidad |
| Persistencia del fold discreto (4.2.3) | Anselone (1971); Brezzi, Rappaz y Raviart (1981); Moore y Spence (1981) | Argumento de estabilidad uniforme y contracción en las extensiones continuas del sistema aumentado; verificación en ambos operadores | No presentar como una generalización inédita de los teoremas clásicos |
| Cota de orden dos con Simpson global (4.3.2) | McBain y Armfield (2005); Kulkarni y Rane (2014) | Estimación del defecto con un panel no suave y transferencia al fold de Bratu | Una cota O(h²) no implica un coeficiente asintótico principal no nulo |
| Cota uniforme PI2, orden cuatro (4.4.2) | McBain y Armfield (2005); Kulkarni y Rane (2014); Kumar (1988) | Deducción explícita de la cota para K P_h y control de los dos factores críticos; contraste SG–PI2 | No atribuir prioridad a PI2 ni llamar superconvergencia a la sola recuperación de orden cuatro |
| Continuación y paso por el fold (4.5.5) | Allgower y Georg (1990); Chan (1984); Dickson et al. (2007) | Aplicación del predictor–corrector a la trayectoria R7 y separación de continuación y localización directa | No afirmar que pseudo-arco no pueda localizar un punto límite con un criterio adicional |
| Residual estructural con compatibilidad axial (4.5.2–4.5.3) | Timoshenko y Gere (1961); Antman (2005); Chen y Hung (2012); Chen y Tsao (2013) | Representación integral, derivadas analíticas y montaje del sistema aumentado R7 | Mismo tipo de montaje físico no significa idénticas ecuaciones ni cinemática |
| Existencia y simplicidad del fold continuo R7 (4.5.4) | Chen y Hung (2012); Chen y Tsao (2013); Moore y Spence (1980) | Reducción espectral escalar en N y prueba de máximo único en la rama seleccionada; verificación de transversalidad y no degeneración para el modelo adoptado | No afirmar primer cálculo de snap-through ni equivalencia exacta con fórmulas publicadas aún no cotejadas en detalle |
| Convergencia R7 (4.5.6) | Anselone; Moore–Spence; Brezzi et al.; antecedentes de cuadratura con Green | Cinco defectos, incluyendo acoplamiento axial y normalización discreta; cota O(h²) y verificación del esquema real | No garantiza exactitud de un modelo físico real; no es una certificación de decimales |
| Adjunto reducido (4.2.4) | Fundamentos de dualidad; Becker y Rannacher (2001); Cliffe et al. (2010) | Proyección sobre núcleo izquierdo en el residual de nivel enriquecido y resto explícito | No reivindicar prioridad de la fórmula de sensibilidad; depende de transferencia, defecto adjunto y transversalidad |
| Adjunto aumentado (4.2.4) | Becker y Rannacher (2001); Cliffe et al. (2010); Moore–Spence | Especialización al residual aumentado Nyström; estimación del resto cuadrático y contraste entre niveles | No equivale automáticamente a DWR de Galerkin ni a cota certificada del error continuo |
| Control adaptativo global (4.4.3 y 4.5.8) | Richardson y Gaunt (1927); Kulkarni y Rane (2014); Cliffe et al. (2010) | Documentar criterios R4/R7, nivel aceptado, corrección y error algebraico; validación de tolerancias disponibles | R4: indicador asintótico del nivel fino; R7: control heurístico del nivel grueso; no adaptación local |
| Validación y reproducibilidad (4.3–4.6 y anexo A) | Bratu como banco de prueba y referencia analítica de la literatura; referencias modales/espectrales en R7 | Campañas comparativas de R4 y R7; reconstrucción PI2 independiente y ejecución original R7 documentada | No se efectuó en esta auditoría una nueva ejecución numérica; la auditoría original de R4 se completó posteriormente (véase AUDITORIA_R4.md), y no hay comparación de rendimiento homogénea con métodos publicados |

## 3. Seis incorporaciones a la bibliografía

| Referencia | Registro consultado | Motivo |
|---|---|---|
| McBain y Armfield (2005), ANZIAM Journal 46, C245–C259 | [Página editorial y resumen](https://journal.austms.org.au/V46/CTAC2004/Mcba/home.html) | Antecedente de integración por producto y recuperación de convergencia ante el salto de derivada del Green; ya citado en el informe R4, faltaba en la memoria principal |
| Kulkarni y Rane (2014), Mathematical Modelling and Analysis 19(1), 127–143 | [Página editorial](https://doi.org/10.3846/13926292.2014.893457) | Hammerstein, Green, Nyström, Simpson modificado y Richardson |
| Kafri y Khuri (2016), Computer Physics Communications 198, 97–104 | [Artículo y secciones accesibles](https://doi.org/10.1016/j.cpc.2015.09.006) | Bratu integral y solución exacta como referencia; distinto enfoque iterativo |
| Chen y Hung (2012), Applied Mathematical Modelling 36(4), 1776–1782 | [Resumen editorial](https://doi.org/10.1016/j.apm.2011.09.013) | Antecedente directo del problema físico de R7; carga estática y criterio dinámico conservador |
| Chen y Tsao (2013), Applied Mathematical Modelling 37(18–19), 8401–8408 | [Resumen editorial](https://doi.org/10.1016/j.apm.2013.03.040) | Comparación de cinemáticas y alcance del modelo de pequeñas deformaciones |
| Richardson y Gaunt (1927), Philosophical Transactions of the Royal Society A 226, 299–361 | [Registro bibliográfico](https://www.jstor.org/stable/91171), [DOI](https://doi.org/10.1098/rsta.1927.0008) | Fundamento histórico de la extrapolación; atribución que faltaba |

## 4. Revisión de las 23 referencias preexistentes

El nivel de contraste se indica expresamente; un registro bibliográfico no equivale a lectura integral de la obra.

| Referencia | Fuente consultada | Alcance / acción |
|---|---|---|
| Anselone (1971) | [Catálogo y vista parcial](https://books.google.com/books?id=5ACrAAAAIAAJ) | Fundamento de compacidad colectiva; conservar |
| Atkinson (1997) | [Cambridge](https://doi.org/10.1017/CBO9780511626340) | Métodos para segunda especie, compacidad, Nyström; conservar |
| Barrera et al. (2022) | [Repositorio universitario](https://iris.unito.it/handle/2318/1837421) | Confirmar regla gaussiana para splines, no atribuir resultados de folds; conservar |
| Becker y Rannacher (2001) | [Cambridge](https://doi.org/10.1017/S0962492901000010) | DWR, Galerkin y cantidad objetivo; conservar año del volumen 2001, distinto de fecha de publicación web |
| Brezzi et al. (1980) | [Registro DOI](https://doi.org/10.1007/BF01395985) | Ramas regulares; añadir DOI contrastado en bibliografía secundaria |
| Brezzi et al. (1981) | [Registro de Numerische Mathematik](https://geodesic.mathdoc.fr/item/NUMA_1981__37/), [DOI](https://doi.org/10.1007/BF01396184) | Puntos límite; añadir DOI |
| Cliffe et al. (2010) | [Editorial](https://www.global-sci.com/cicp/article/view/5751) | Precedente directo DWR–Bratu con DG; conservar |
| Dickson et al. (2007) | [SIAM](https://doi.org/10.1137/060654384) | Regularidad y condicionamiento de pseudo-arco; conservar |
| Ezquerro y Hernández-Verón (2024) | [Repositorio](https://investigacion.unirioja.es/documentos/65911e28ae63c86e421ba909) | Localización y separación de soluciones, no afirmar análisis de folds; conservar |
| Fermo et al. (2025) | [Editorial](https://doi.org/10.1016/j.amc.2024.129094) | Nyström global, núcleos suaves/débilmente singulares; diferenciar del Green continuo por tramos |
| Kumar (1988) | [Registro AMS del DOI](https://doi.org/10.1090/S0025-5718-1988-0929543-1), [JSTOR](https://www.jstor.org/stable/2008614) | Antecedente de colocación y superconvergencia; no afirmar superioridad PI2 frente a Kumar |
| Moore y Spence (1980) | [SIAM](https://doi.org/10.1137/0717048) | Sistema ampliado, raíz regular; conservar |
| Moore y Spence (1981) | [Oxford](https://doi.org/10.1093/imanum/1.1.23) | Convergencia de aproximaciones operatoriales; conservar |
| Ortega y Rheinboldt (1970) | [Catálogo de edición de 1970](https://books.google.es/books?id=mfpQAAAAMAAJ) | Base de métodos iterativos; conservar |
| Timoshenko y Gere (1961) | [Catálogo y vista parcial](https://books.google.es/books?id=cOxSAAAAMAAJ) | Contexto clásico de estabilidad; no atribuirle la prueba R7 |
| Antman (2005) | [Springer](https://doi.org/10.1007/0-387-27649-1) | Elasticidad no lineal; añadir DOI |
| Tsuchiya (2001) | [Registro universitario](https://documat.unirioja.es/servlet/articulo?codigo=732080); [antecedente del autor de 1999](https://repository.kulib.kyoto-u.ac.jp/items/63439e7f-1772-4789-99f0-1b3785dbf6e4) | Estimaciones para parámetros; moderar atribución concreta hasta cotejar artículo completo de 2001 |
| Allgower y Georg (1990) | [Springer](https://doi.org/10.1007/978-3-642-61257-2) | Continuación predictor–corrector; añadir DOI |
| Caloz y Rappaz (1997) | [Editorial](https://doi.org/10.1016/S1570-8659(97)80004-X) | Síntesis de problemas no lineales y bifurcaciones; añadir DOI y pp. 487–637 |
| Chan (1984) | [SIAM](https://doi.org/10.1137/0905010) | Cálculo de puntos límite basado en dλ/ds = 0, alternativa concreta a Moore–Spence |
| Cliffe et al. (2011) | [Repositorio universitario](https://research.birmingham.ac.uk/en/publications/adaptivity-and-a-posteriori-error-control-for-bifurcation-problem-2/) | DWR en bifurcaciones de flujo; distinguir de Bratu |
| Kress (2014) | [Springer](https://doi.org/10.1007/978-1-4614-9593-2) | Ecuaciones integrales lineales; añadir DOI |
| Seydel (2010) | [Springer](https://doi.org/10.1007/978-1-4419-1740-9) | Bifurcación y estabilidad; añadir DOI |

## 5. Decisiones de edición y resultado

- Se reemplazó la sección 2.2 para agrupar antecedentes por problema matemático y explicitar el método de revisión dirigida. Se conservó el contexto 2.1. Se sustituyó la tabla 2.1 y se reescribió 2.3 sin convertir una brecha de búsqueda en una reivindicación de prioridad científica.
- Se sustituyó 4.6.1 por cuatro contribuciones delimitadas y se añadieron referencias directas a la solución de Bratu, PI2, la extrapolación y el fold de R7. Las derivaciones, cifras y decisiones originales se conservaron. La formulación empírica de la efectividad se limita a las mallas estudiadas.
- Se preservaron los 23 registros y se añadieron seis: 29 entradas y 29 citas bibliográficas resueltas. Se añadieron siete DOI a referencias existentes y páginas al capítulo de Caloz y Rappaz. No se afirma conformidad exacta de todos los metadatos con APA 7 ni cotejo de cada página de los libros.
- Compilación: LuaLaTeX, BibTeX (binario original disponible en el entorno), dos pasadas adicionales. El PDF tiene 74 páginas físicas, incluidas páginas de transición e índices. Sin citas ni referencias cruzadas indefinidas en el registro final. Se conserva la advertencia menor de portada (1,2 pt) y advertencias de unicode-math. Revisión visual de páginas representativas del capítulo 2, la aportación y la bibliografía.

## 6. Cuestiones abiertas antes del depósito

1. Cotejar las ecuaciones completas de Chen–Hung y Chen–Tsao con R7. Solo si se demuestra equivalencia de cinemática, condiciones y parámetros procede usar una de sus fórmulas como referencia cuantitativa independiente.
2. Cotejar teoremas y pesos concretos de McBain–Armfield y Kulkarni–Rane antes de formular cualquier reivindicación de novedad de la cota PI2 o del procedimiento de integración.
3. Comparar en texto completo los estimadores de Cliffe con el adjunto reducido y aumentado; no afirmar que los dos estimadores sean inéditos ni superiores a DWR.
4. Auditoría del código original completo de R4: realizada posteriormente; véase AUDITORIA_R4.md.
5. Confirmar estilo institucional, fecha de portada y límite de extensión con la dirección del TFM. Se mantiene el estilo alternativo y la fecha anterior.

**Conclusión:** la contribución defendible es la especialización, integración, demostración de hipótesis y verificación computacional de un procedimiento integral orientado al parámetro crítico en dos operadores distintos. Esta delimitación no equivale a certificar prioridad científica, equivalencia con todos los métodos publicados ni error universalmente acotado.

## Actualización de reproducibilidad R4 (5 de diciembre de 2026)
La tarea pendiente de auditoría R4 se ha completado posteriormente al contraste bibliográfico: véase `AUDITORIA_R4.md`. Las referencias y conclusiones de originalidad de la auditoría anterior se mantienen.
