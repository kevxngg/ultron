# Recuperación de v0.28

Se recuperó la rama de Claude hasta d9aa37f y sus cuatro archivos de
validación pendientes. La base publicada es v0.27.0 (484cd17).

- J, K y L: métodos, fuentes y resultados en [espiga](CALYX_SPIKE.md),
  [terminal de dos compartimentos](TWO_COMPARTMENT_SPIKE.md) y
  [liberación con espiga impuesta](IMPOSED_AP_RELEASE.md).
- M: la salida parcial recuperada no incluye las tablas por zona activa
  que exige el validador actual. Se inició una nueva ejecución con 2000
  zonas por brazo estocástico y el paso registrado.
- N: se recuperó la salida de referencia de Python. El contraste con
  Rust y el control de paso deben verificarse antes de cerrar el estudio.

Los registros originales se conservan. Las fuentes, edad, temperatura y
supuestos están en [fidelidad sináptica](research/FIDELIDAD_SINAPTICA.md)
y en los prerregistros de cada estudio. La plantilla temporal de L se
construye con estadísticos publicados, con lo que su forma entre puntos
es una aproximación. Véase [Borst y Sakmann 1998](https://pmc.ncbi.nlm.nih.gov/articles/PMC2230710/)
para la medición directa de la espiga y la corriente de calcio en el cáliz.

Esta rama es un candidato de trabajo. La integración y publicación quedan
sujetas a la revisión de las salidas, criterios registrados y CI.
