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
  el intervalo. **Es una desviación del registro**, que pedía bisección
  geométrica sobre todo el intervalo (corregido; ver abajo). El método
  anterior podía descartar una solución local al inspeccionar sólo un
  extremo lejano.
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

Se resolvió además una diferencia entre los registros de sodio de Rust y
Python: en N se subdivide el primer milisegundo por diez, incluida la pinza
ideal. **Es una desviación del paso registrado** (1·10⁻⁷ s), necesaria
porque RK4 a ese paso es inestable para la cadena de Na⁺ a −100 mV. La comparación con K exige el mismo paso
en la fase del pico (10 ns). La prueba de regresión compara ambas
implementaciones a esa resolución. Los casos históricos conservan
su integrador original.

## Cierre de la verificación de M y N

Evidencia reproducible: [CI 47718581061](https://github.com/kevxngg/ultron/actions/runs/47718581061),
18 trabajos completados sin fallos, 326 pruebas Rust y 190 pruebas Python
(también ejecutadas en Python 3.10). Los artefactos `spatial-release-evidence`
y `series-resistance-evidence` contienen los CSV y los JSON de análisis.

M conserva 2000 zonas activas por brazo estocástico y sus semillas registradas.
La verificación independiente pasa. M1 obtiene un ancho de tasa de 180,147 µs
(`same_order`). M2 obtiene Ca equivalente de 33,376 µM, FWHM 128,276 µs y
R² = 0,90935; el ajuste alcanza el límite de subida de 69 µs y la hipótesis
es `not_supported`. M3 obtiene liberación por sitio de 1,46664 %
(IC 95 %: 1,39289–1,54183 %), también `not_supported`.

N coincide entre Rust y Python y pasa el control de paso: el ancho central
cambia 5,52·10⁻⁹ en términos relativos al reducir el paso. Sin embargo, el
ideal original da 730,872052 µs frente a 719,0915 µs de K: 1,63825 %.
El criterio original de ≤1 % falla y las conclusiones N1–N4 permanecen
`unverified`. No se eleva el límite ni se reemplaza retrospectivamente el
brazo original.

El seguimiento registrado en `v0.28-kv1-matched-control.md`, commit e058a21,
comparte la calibración analítica de Kv1 de K sin ajustar al ancho deseado:

| Magnitud | Resultado |
|---|---:|
| Ancho Rust | 719,085175867 µs |
| Ancho Python | 719,085171679 µs |
| Error Rust frente a K | 0,000879462 % |
| Error Python frente a K | 0,000880044 % |
| Error Rust frente a Python | 0,000000582410 % |

El control adicional pasa sus límites intactos (1 % frente a K y 0,1 % entre
lenguajes). Localiza la diferencia en el protocolo de calibración de Kv1,
no demuestra que la cinética compartida sea biológicamente correcta. La
corrección de fidelidad fisiológica sigue siendo trabajo pendiente.

## Alcance de la publicación

El usuario retiró el visor y la animación del alcance de la versión. Se eliminan
del README y del código publicado. La versión conserva los experimentos,
validadores, resultados y documentación científica de M y N.

## Correcciones de la revisión final

La revisión independiente y el contraste de los artefactos detectaron tres
errores en los validadores:

- N podía devolver salida 0 sin `summary.csv` aunque se exigiera
  `--require-matched-kv1`. Ahora esa combinación falla antes de simular,
  escribe `not_evaluable` y salida 1, y reemplaza cualquier informe anterior.
  El modo de cálculo sólo Python sigue disponible sin la bandera estricta.
- M calculaba el bootstrap equivalente sólo para los seis brazos principales,
  dejando sin IC de FWHM siete atribuciones registradas. Ahora aplica los
  mismos primeros 200 remuestreos a todos los extremos de las comparaciones,
  conservando el emparejamiento y los ajustes simétricos originales.
- El intervalo de M1 bajo la clave `ci_us_binned` contenía segundos. Ahora
  convierte sus extremos a µs al construir el informe; el intervalo interno,
  las comparaciones y los metadatos permanecen intactos.

Seis pruebas de regresión se escribieron y fallaron antes de las correcciones;
después pasaron. La revisión independiente verificó los cambios. No se
modificaron parámetros del modelo, ventanas de aceptación ni registros.
La suite completa de Python se ejecutó con las referencias de L disponibles:
196 pruebas correctas, sin omisiones. Inicialmente se omitían tres por falta
de esos archivos. Al ejecutarlas contra los CSV reales del CI se corrigieron
un nombre de archivo y dos columnas obsoletos en la prueba de traza de L;
las tolerancias de 1e-12 permanecen intactas.
Los intervalos completos deben leerse en los artefactos de la ejecución final,
no en los JSON anteriores a esta corrección.

Los intervalos de Ca equivalente conservan los ajustes finitos que agotan
el máximo de iteraciones sin converger. El JSON declara sus recuentos en
`boot_not_converged` por brazo. Son aproximaciones numéricas condicionales;
esa limitación debe conservarse al interpretar su incertidumbre, junto al
límite de subida alcanzado en el ajuste de M2.

La auditoría mecánica `prereg.sh audit` de M, N y el seguimiento Kv1 pasa
integridad y cronología frente al informe de versión. Git for Windows requiere
normalizar `C:/...` a `/c/...` al obtener la raíz; el wrapper usado para ello
es externo al repositorio y no modifica la herramienta ni los registros.
El seguimiento de Kv1 sigue reconocido como posterior al diagnóstico original.

El CI ejecuta los 18 trabajos completos en los PR y en pushes a `main`.
Se elimina la doble ejecución de cada actualización de una rama con PR abierto.
El trabajo de L instala la misma versión fijada de NumPy y ejecuta las tres
comprobaciones de referencia después de generar y validar sus CSV. Así se
ejercitan aunque la suite general, ejecutada sin esos archivos, las omita.

## Correcciones de la revisión posterior (Claude)

- **Desviaciones de N.** La búsqueda local de raíces y el paso de 10 ns del
  Na⁺ son desviaciones del registro congelado, no exigencias suyas. Se
  declaran en [SERIES_RESISTANCE.md](SERIES_RESISTANCE.md), que publica los
  valores de todos los brazos (N1 489 µs, N2 2,93, N3 0,96 y N4 +28 %), como
  pedía el registro aunque el estudio quede `unverified`.
- **Seguimiento de Kv1 (e058a21).** Se registró después de conocer el
  diagnóstico y su resultado, así que su «pasa» no es evidencia
  independiente. Su commit no lleva el prefijo `prereg-freeze:` de la
  convención. El archivo no se edita.
- **Documentación que faltaba.** [SPATIAL_RELEASE.md](SPATIAL_RELEASE.md)
  recoge los resultados completos de M, las atribuciones, la desviación 1
  (sensor de reserva, citada desde `src/active_zone.rs`) y la comparación de
  las predicciones registradas.
- **DISCOVERIES.** U-2026-022 a U-2026-024: la asincronía alarga la
  liberación pero no aporta Ca²⁺; la Rs alarga la subida aparente del Kv3 en
  este modelo; y el protocolo de calibración del Kv1 mueve el semiancho un
  1,6 %. `rs_high` queda marcado como mal condicionado.
