# Liberación con PA medido impuesto y sensor de Kochubey (estudio L, etapa 2)

Registro previo: [v0.28-imposed-ap-release](science-superpowers/preregistrations/v0.28-imposed-ap-release.md)
(16269b1). Código: `examples/imposed_ap_release.rs` y `ApTemplate` en
`src/calyx.rs`. Validador independiente: `reference/validate_imposed_ap.py`,
apoyado en la reimplementación de `reference/validate_stochastic.py`, a la que
se añadió la fusión desde el estado lleno.

## Qué se hizo

Al terminal P14 corregido de v0.26/v0.27 (16 canales estocásticos a 20 nm y
sensor a 15 nm) se le impuso la forma del PA presináptico de rata P12–14
(Taschenberger y von Gersdorff 2000):
- amplitud 126 mV, semiancho 191 µs y subida máxima 1108 V/s;
- forma de semicoseno (principal) o lineal (sensibilidad).

La liberación se calculó con tres sensores:
- Kochubey 2009 con su tasa de fusión original (6960 s⁻¹);
- Lou 2005;
- Kochubey con la cifra impresa (696 s⁻¹), como control.

Se usaron 2000 semillas nuevas (6000–7999) y un modo determinista de campo
medio. Nada se ajustó.

## Resultados

| Medida | Modelo | Referencia | Decisión |
|---|---|---|---|
| L1 Pv (`cos_kochubey`, estocástico) | 0,0254 | 0,19 ± 0,02 (Koike-Tani 2008) | `not_supported` |
| L2 Ca²⁺ local equivalente: A | 48,1 µM | 35,1 ± 2,2 µM (Kochubey 2009, inferido) | fuera (ventana 24,3–45,9) |
| L2 Ca²⁺ local equivalente: FWHM | 101 µs | 320 ± 23 µs | fuera (ventana 207–433) → `not_supported` |

- El ajuste de L2 tiene R² = 0,92. Tres puntos de partida distintos llegan al
  mismo mínimo, con una dispersión relativa de 10⁻⁷.
- **Validez:**
  - la Pv de campo medio cambia un 0,009 % al pasar de 1 a 0,5 µs;
  - el validador Python reproduce la Pv de campo medio de los cuatro brazos y
    las trazas de las semillas 6000–6002, con un error relativo máximo de
    4·10⁻¹⁵.

  El estudio es válido y está verificado.
- La corriente unitaria en el voltaje de ICa máxima es de 0,35 pA, como
  establece el registro. Ese voltaje es −57 mV con el semicoseno y −52 mV con
  la forma lineal.

Descriptivos:

| Brazo | Pv estocástica | Pv campo medio | Pico de Ca²⁺ en el sensor | Semiancho | Máximo de r(t) tras el pico del PA |
|---|---|---|---|---|---|
| `cos_kochubey` | 0,0254 (mediana 0,0149) | 0,0181 | 49,0 µM | 79 µs | +212 µs |
| `cos_lou` | 0,0147 | 0,0101 | 49,0 µM | 79 µs | +213 µs |
| `cos_s2` | 0,0197 | 0,0139 | 49,0 µM | 79 µs | +261 µs |
| `lin_kochubey` | 0,0315 | 0,0172 | 32,0 µM | 131 µs | +280 µs |

- **Cocientes de Pv (estocásticos):**
  - Kochubey/Lou: 1,72 (predicción: 1–1,5);
  - Kochubey/S2: 1,29 (predicción: > 1,3).
- **Predicción registrada:**
  - **acertada:** el veredicto de L1 y el rango de Pv aproximado (salió 0,025,
    algo por debajo de 0,03–0,07);
  - **fallida:** L2 (A por encima de la ventana y no por debajo; FWHM fuera) y
    los dos cocientes.
- **Exploratorio (posterior):** la tasa media de liberación r(t) tiene un
  semiancho de 177 µs, tanto en el brazo de semicoseno como en el lineal.

Resoluciones de ambigüedad del validador:
- el tiempo de subida del semicoseno se toma de la fórmula (0,178628 ms), no
  del valor redondeado de la tabla;
- la permeabilidad por canal se calibra por separado para cada plantilla;
- el ajuste de L2 parte del equilibrio de unión del sensor a 10 nM.

Ninguna cambia los veredictos.

## Interpretación

Con un PA medido, el Ca²⁺ que llega al sensor ya no es escaso: el pico de
49 µM supera los 35 µM inferidos por Kochubey. Lo que falta es duración. El
transitorio en el sensor dura unos 80 µs, frente a los ≈ 320 µs que el sensor
de Kochubey necesita para producir la liberación medida. Con un sensor de
cinco sitios la liberación depende mucho más de la duración que del pico. Por
eso la Pv sigue unas 7,5 veces por debajo de la medida.

A 15 nm, el Ca²⁺ del nanodominio sigue casi al instante a la corriente de los
canales abiertos. Su duración la fijan la apertura y la desactivación del
canal m² durante un PA de 191 µs. Hay tres hipótesis, no comprobadas aquí,
para la diferencia con los 320 µs:
1. **Población.** El valor de Kochubey es un ajuste a la tasa de liberación
   del cáliz entero, que mezcla sitios con distinto acoplamiento y la
   asincronía entre ellos. Un solo sitio a 15 nm no tiene por qué reproducirlo.
2. **Cinética del canal.** La desactivación del canal m² (Borst y Sakmann 1998,
   a 23–24 °C) es demasiado rápida para este PA, o falta una cola lenta.
3. **Forma del PA.** El semicoseno simétrico subestima la cola de
   repolarización. La forma lineal alarga el transitorio a 131 µs y sube la
   Pv a 0,0315, lo que sugiere que la cola importa, aunque no basta.

La diferencia de 1,4 veces entre la Pv estocástica y la de campo medio es la
no linealidad conocida del sensor frente a la apertura discreta de los canales
(v0.26). No es un error numérico: los dos modos usan el mismo integrador, y el
validador reproduce el de campo medio.

## Consecuencias

- La etapa 2 queda abierta con un diagnóstico nuevo: el problema ya no es el
  pico de Ca²⁺, sino la duración del transitorio en el sitio de liberación
  (U-2026-020).
- **Siguiente estudio de la etapa 2** (registro nuevo):
  - distribución de distancias canal–sensor medida o inferida de forma
    independiente (Nakamura 2015; Fedchyshyn y Wang 2005);
  - comparación del r(t) de la población con la tasa de liberación
    deconvolucionada del cáliz P12–15.
  Antes de tocar la cinética del canal hay que comprobar la hipótesis 1, que
  no cambia ningún parámetro medido.
- El estudio K (dos compartimentos) sigue en paralelo para la espiga generada.
