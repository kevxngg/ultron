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

## Correcciones al reanudar la verificación

- M exporta ahora la liberación acumulada por zona a intervalos de 10 µs
  para el bootstrap registrado. Las tasas y las semillas son las mismas.
  Los jobs que importan el validador instalan la versión fijada de NumPy.
- N busca una raíz local alrededor de la iteración actual antes de ampliar
  el intervalo, tal como exige el registro. El método anterior podía
  descartar una solución local al inspeccionar sólo un extremo lejano.
- La salida Python recuperada de N pasó el control de paso, pero el ancho
  de la espiga ideal difirió del control K en 1,64 %, frente al máximo
  registrado de 1 %. Esta comparación debe revisarse con las salidas
  finales. El límite del 1 % permanece intacto.

## Diagnóstico del control ideal de N

En las salidas recuperadas de Python, el brazo ideal de N da 730,872 µs
frente a 719,092 µs del brazo central de K (1,64 %, superior al 1 %).
El refinamiento temporal de N pasa en esas salidas. La calibración de
Kv1 difiere: κ1 = 1,251918 en N frente a 1,159077 en K. En K se calibra
la subida de la compuerta a voltaje fijo. En N se calibra la subida de
la corriente por sustracción farmacológica registrada en el cáliz,
con el heminodo libre y niveles definidos respecto a la muestra final.

Control exploratorio posterior a los resultados: con el integrador y
el protocolo de PA de N, los parámetros de K dan 719,091518 µs.
Partiendo del ideal de N y cambiando sólo κ1 al valor de K, el ancho
es 719,085172 µs. La diferencia cae a 0,00088 % respecto a K. Se
recalcularon el umbral y el pulso de 1,5 veces el umbral en ambos casos.
Esto localiza la discrepancia en la calibración de Kv1 dentro del modelo.
No reemplaza el brazo ideal preregistrado ni cambia el límite. El N
original sigue sin verificar en este control.

Se resolvió además una diferencia de programación entre los registros
de sodio de Rust y Python: en N se subdivide el primer milisegundo por
diez, incluida la pinza ideal. La comparación con K exige el mismo paso
en la fase del pico (10 ns). La prueba de regresión compara ambas
implementaciones a esa resolución. Los casos históricos conservan
su integrador original.
