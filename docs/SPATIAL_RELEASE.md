# Organización espacial de canales y sensores (estudio M, etapa 2)

Registro previo: [v0.28-spatial-release](science-superpowers/preregistrations/v0.28-spatial-release.md)
(19de8d9). Código: `src/active_zone.rs`, `src/release_population.rs` y
`examples/spatial_release.rs`. Validador independiente:
`reference/validate_spatial_release.py`, escrito solo desde el registro y sin
leer el código Rust. Evidencia: artefacto `spatial-release-evidence` del
[CI 47746425408](https://github.com/kevxngg/ultron/actions/runs/47746425408).

## Pregunta

¿Pueden la organización heterogénea de los canales de Ca²⁺, su agrupación, el
solapamiento de nanodominios y la asincronía de la liberación explicar a la vez
la Pv medida (0,19) y la duración del Ca²⁺ local equivalente (≈ 320 µs)?

El Ca²⁺ equivalente de Kochubey 2009 se trata como una **reconstrucción
matemática** a partir de la tasa de liberación de todo el cáliz, no como una
medida en un sensor individual. Por eso se le aplica al modelo el mismo
procedimiento: ajuste de una gaussiana de dos lados a la tasa poblacional.

## Qué se construyó

- **Zonas activas:**
  - N canales por zona con distribución lognormal, mediana 14, entre 3 y 73
    (Nakamura 2015, ME, P14);
  - espaciado de 30 nm;
  - disposición hexagonal, aleatoria con núcleo duro o en anillo;
  - 3 sensores por zona en el borde del grupo, a una distancia canal–sensor
    (PCD) de 11–19 nm, la que Nakamura ajustó a la inhibición por EGTA;
  - en el brazo Meinrenken 2002, sensores a 118 ± 59 nm del centro.
- **Física del terminal:** la del estudio L (PA medido impuesto, sensor de
  Kochubey). Los sensores de una zona comparten sus canales y el Ca²⁺ residual.
- **Brazos:** 17, con 2000 zonas cada uno (semillas 9000–10 999 nunca
  usadas). `L_control` repite el estudio L con sus semillas.

## Validez

- `L_control` reproduce la Pv de L: 0,0253621494, con error relativo de
  4·10⁻¹⁶.
- El campo medio cambia un 0,009 % con el paso mitad.
- El validador Python independiente reproduce:
  - la geometría, con un error ≤ 5·10⁻¹⁴ m;
  - la Pv de campo medio por sitio, con un error ≤ 6·10⁻⁶ relativo;
  - las trazas estocásticas;
  - M1–M3.

El resultado está **verificado**.

**Desviación 1 (antes de ver `full`).** La regla congelada coloca cada sensor
en el punto más externo del rayo desde el centroide que queda a la PCD del
canal más cercano. Ese punto no existe cuando toda la recta pasa entre filas
de canales a más distancia que la PCD. Ocurre con 4 canales y PCD de
12 nm (seed 9017), y en general cuando la PCD es menor que a·√3/2 = 26 nm.

En esos casos el sensor se coloca a la PCD del canal con mayor proyección
sobre el rayo (c + PCD·u), sin sorteos nuevos. Su vecino más cercano queda
exactamente a la PCD.

La regla se aplica en 8 de 6000 sensores de `full`, 30 de `random_full`, 181
de `ring_full` y 12 de cada `overlap`. El validador implementa la misma regla
y cuenta lo mismo en todos los brazos.

**Exposición previa.** Antes de fijar la regla se ejecutó un sondeo de tiempos
con 20 zonas por brazo. Se vieron cifras preliminares de todos los brazos. La
regla no depende de ningún resultado y no se cambió nada después.

## Resultados (`full`)

| Medida | Modelo (IC 95 %) | Referencia | Decisión |
|---|---|---|---|
| M1 semiancho de r(t) | 180 µs (177–185) | 327 ± 13 µs (Taschenberger 2005) | `same_order` |
| M2 Ca²⁺ equivalente, A | 33,4 µM (32,5–34,1) | 35,1 ± 2,2 µM (Kochubey 2009) | |
| M2 Ca²⁺ equivalente, FWHM | 128 µs (126–131) | 320 ± 23 µs | `not_supported` |
| M3 Pv media | 0,0147 (0,0139–0,0154) | 0,19 | `not_supported` |

En el ajuste de M2, σ_subida queda en su límite de 69 µs y R² = 0,91. Seis de
los 200 ajustes bootstrap agotaron las iteraciones. Por eso el FWHM no
identifica una forma única de Ca²⁺. La variante simétrica da 40,1 µM y 105 µs.

## Brazos

| Brazo | Pv | CV | Semiancho r(t) | Ca²⁺ en el sensor (pico / semiancho) | Ca²⁺ equivalente (A / FWHM) |
|---|---|---|---|---|---|
| `L_control` | 0,0254 | 1,15 | 177 µs | 49,0 µM / 79 µs | 39,5 µM / 126 µs |
| `hex18` | 0,0137 | 1,50 | 185 µs | | 31,6 µM / 131 µs |
| `hexN` | 0,0126 | 1,59 | 185 µs | | 30,8 µM / 132 µs |
| `hex18_pcd` | 0,0156 | 1,67 | 181 µs | | 33,9 µM / 128 µs |
| `full` | 0,0147 | 1,76 | 180 µs | 35,9 µM / 79 µs | 33,4 µM / 128 µs |
| `random_full` | 0,0202 | 1,67 | 176 µs | | 37,8 µM / 125 µs |
| `ring_full` | 0,0083 | 1,93 | 186 µs | | 26,9 µM / 135 µs |
| `meinrenken` | 0,0065 | 4,63 | 168 µs | | 30,7 µM / 119 µs |
| `overlap780` | 0,0146 | 1,73 | 183 µs | | 32,7 µM / 131 µs |
| `overlap200` | 0,0156 | 1,70 | 182 µs | | 33,6 µM / 130 µs |
| `meanfield_full` | 0,0084 | 0,90 | 190 µs | | 25,1 µM / 138 µs |
| `jitter50` | 0,0146 | 1,71 | 246 µs | 20,4 µM / 146 µs | 20,5 µM / 218 µs |
| `jitter100` | 0,0142 | 1,66 | 374 µs | 11,8 µM / 256 µs | 12,9 µM / 375 µs |
| `sheng015` | 0,1020 | 1,16 | 174 µs | 69,5 µM / 79 µs | — |
| `lou_full` | 0,0085 | 1,86 | 208 µs | | — |
| `egta_full` | 0,0024 | 3,08 | 165 µs | | — |

El Ca²⁺ en el sensor es la media sobre sitios. En `jitter*` su semiancho
mezcla sitios desfasados. El semiancho de cada sitio sigue en ≈ 79 µs.

## Atribución (diferencias pareadas, IC 95 %)

| Comparación | ΔPv | Δ semiancho r(t) | Δ FWHM equivalente |
|---|---|---|---|
| `hex18` − `L_control` (no pareada) | −0,0117 (−0,0130 a −0,0102) | +7,7 µs | +5,5 µs |
| `hexN` − `hex18` | −0,0010 | +0,1 µs (−6 a +7) | +0,7 µs |
| `hex18_pcd` − `hex18` | +0,0019 | −3,4 µs | −3,1 µs |
| `full` − `meanfield_full` | +0,0063 (+0,0056 a +0,0070) | −10,3 µs | −10,0 µs |
| `random_full` − `full` | +0,0056 | −3,9 µs | −3,4 µs |
| `ring_full` − `full` | −0,0064 | +6,0 µs | +6,3 µs |
| `overlap780` − `full` | −0,0001 (−0,0010 a +0,0008) | +3,1 µs | +2,6 µs |
| `overlap200` − `full` | +0,0010 (+0,0001 a +0,0018) | +2,2 µs | +1,7 µs |
| `jitter50` − `full` | −0,0001 | +66 µs (57 a 76) | +89 µs |
| `jitter100` − `full` | −0,0005 | +194 µs (173 a 213) | +247 µs |

## Predicción registrada frente a resultado

| Predicción | Resultado | ¿Acertada? |
|---|---|---|
| M1 `same_order`, 180–240 µs | 180 µs | sí |
| M2 `not_supported`, FWHM 100–170 µs y A 35–60 µM | 128 µs y 33,4 µM | no (A queda justo por debajo) |
| M3 Pv 0,03–0,07 | 0,0147 | no (más baja) |
| `overlap780` cambia < 1 % | −0,6 % | sí |
| `overlap200` cambia < 5 % | +6,6 % | no |
| `jitter100` ensancha r(t) 50–100 µs | +194 µs | no (el doble) |
| `meinrenken`: Pv < 0,02 | 0,0065 | sí |

## Interpretación

1. **La geometría cambia la amplitud, no la duración.** Ninguna variante
   geométrica mueve el Ca²⁺ de cada sensor fuera de ≈ 79 µs. Ninguna mueve el
   semiancho de r(t) fuera de 168–208 µs. Esto incluye el número de canales,
   la PCD, la disposición, la distancia de Meinrenken y el solapamiento. Era la
   predicción mecanística del registro: el nanodominio sigue a los canales
   abiertos sin retraso.
2. **El solapamiento de nanodominios es despreciable** a la distancia medida
   entre zonas (780 nm). A 200 nm aporta un 7 %.
3. **La apertura estocástica sube la Pv 1,75 veces** frente al campo medio. Es
   coherente con la convexidad del sensor de cinco sitios: la Pv media supera
   a la Pv del Ca²⁺ medio (desigualdad de Jensen). Es un efecto conocido en
   modelos de nanodominio, no una novedad.
4. **Solo la asincronía entre zonas alarga la tasa poblacional.** Con
   σ = 100 µs, el semiancho de r(t) (374 µs) y el FWHM equivalente (375 µs)
   entran en las ventanas medidas. Pero A cae a 12,9 µM.

   El producto A·FWHM, un indicador de la «dosis» de Ca²⁺ equivalente, cambia
   poco entre `full` (4,3 µM·ms) y `jitter100` (4,8 µM·ms). La referencia
   Kochubey (35 µM × 320 µs) da 11,2 µM·ms, unas 2,5 veces más.

   La asincronía reparte el Ca²⁺ en el tiempo, pero no aporta el que falta.
   **σ = 100 µs no tiene evidencia independiente**: es una hipótesis del
   registro. La latencia del primer cuanto (τ ≈ 245 µs; Taschenberger 2005)
   mezcla la asincronía entre zonas con la estocasticidad del sensor.
5. **La Pv baja con la geometría medida de Nakamura** (0,0147, frente a
   0,025 en L). Ya baja al pasar de la rejilla de L al hexágono de 18
   canales (`hex18`, 0,0137); la distribución de tamaños apenas la mueve
   después (`hexN`). El `sheng015`,
   con la corriente unitaria medida por Sheng 2012 (0,15 pA a 0 mV), sube la
   Pv a 0,10. La corriente unitaria a −10…0 mV durante el PA es el parámetro
   más influyente que queda sin fijar.

## Consecuencias

- **La pregunta de M tiene respuesta negativa en este modelo.** La
  organización espacial, la agrupación y el solapamiento no explican a la vez
  la Pv y el Ca²⁺ equivalente. La asincronía explica la duración equivalente,
  no la amplitud ni la Pv.
- **El déficit está en la cantidad de Ca²⁺ que llega al sensor por PA**, no en
  su forma temporal. Hay que buscarlo en la corriente unitaria, en el número
  de canales abiertos por PA y en la entrada de Ca²⁺ con un PA que el estudio
  N aún no reproduce.
- **El FWHM equivalente del modelo depende de la asincronía de la población.**
  Por tanto, el valor de 320 µs de Kochubey no debe usarse como restricción
  de la duración del Ca²⁺ en un sensor individual sin modelar esa asincronía.
  Queda registrado como U-2026-022.
