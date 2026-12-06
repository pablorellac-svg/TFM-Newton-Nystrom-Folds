# Objetivo y ruta después de R4

Objetivo del TFM: estimación del error y refinamiento orientado al parámetro de fold simple en ecuaciones integrales no lineales discretizadas mediante Nyström.

## Cerrado en R4

1. Definición de PI2: K_h=K P_h con interpolación cuadrática local e integración exacta por ramas de Green.
2. Prueba de consistencia fuerte, compacidad colectiva y cota explícita O(h^4) para funciones C^4.
3. Comparación reproducible con Simpson global, mismo problema y nodos.
4. Efectividad de los estimadores reducido y aumentado; limitación de redondeo registrada.
5. Controlador GLOBAL asintótico ejecutado para cinco tolerancias, incluyendo rechazo por límite de nodos.
6. Costes parciales medidos en una ejecución; no se presenta benchmark estadístico.

## Límites pendientes

No se certifican saturación, inversa aumentada ni resto no lineal. No hay adaptación LOCAL, selección de paneles ni estudio sistemático de sensibilidad a umbrales. No se afirma novedad de la integración por producto ni del uso general de adjuntos. Faltan contraste sistemático con antecedentes y delimitación final del aporte.

## Aplicación ingenieril: siguiente puerta de entrada

Se mantiene el pórtico de dos niveles y dos vanos, plasticidad distribuida, empuje horizontal y sin P-delta (interpretación registrada en R3). Antes de ejecutarlo hacen falta dimensiones, secciones, apoyos/restricciones, ley constitutiva, historia y patrón de carga. Debe formularse la evolución de variables internas y comprobarse si existe fold simple. No imponer ablandamiento sólo para forzar el fenómeno. No confundir meseta con fold ni aplicar el teorema suave a plasticidad con esquinas o memoria sin justificarlo.

## Memoria

Mantener cinco capítulos oficiales, 50–80 páginas y 20–30 referencias en el estado del arte. Integrar selectivamente ecuaciones, tablas y figuras de estas notas. El texto congelado y las entregas R1–R3 permanecen intactos. La campaña histórica sigue sin reproducirse; Bratu es una validación nueva.
