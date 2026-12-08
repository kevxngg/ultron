# Fidelidad sináptica antes de la plasticidad (tras v0.27)

Diagnóstico de las limitaciones de v0.27 a partir de las publicaciones
originales y plan para corregirlas mecanismo por mecanismo. Ningún parámetro
se ajusta para obtener un resultado esperado: cada pieza se toma de una fuente
medida, se valida por separado contra una medición que no se usó para
construirla y solo después se integra.

Notación: **M** medido, **A** ajustado por los autores, **H** hipótesis
nuestra. «TC» indica texto completo leído; «Res», solo el resumen.

## 1. Diagnóstico

### 1.1 Espiga presináptica

- **Lo que usamos:** un HH de calamar llevado a 25 °C con Q10 = 3. Parte de
  −65 mV, llega a +12,7 mV y pasa 0,22 ms por encima de −20 mV.
- **Lo medido en el cáliz:**
  - Rata P13–15 a 31–33 °C: reposo −69,6 mV, amplitud 116 mV, sobreimpulso
    +46,7 mV, semiancho 0,28 ms (Wang et al. 2020, J Neurosci, PMC7244188,
    Fig. 3D, TC).
  - Ratón P10–12 a 35 °C: semiancho 0,28 ms (Richardson et al. 2022, eLife,
    PMC9110028, TC).
- **Causa:** la espiga no es la del cáliz. Su forma determina cuándo y cuánto
  Ca2+ entra. En el cáliz la ICa empieza tras el pico y culmina en la
  repolarización (Borst y Sakmann 1998, Res; Scarnati et al. 2020,
  PMC7212394, TC).
- **Corrección:** un terminal con conductancias medidas en el propio cáliz:
  - Kv3 y Kv1 de Yang et al. 2014 (Nat Commun, PMC4503407, tabla 1; ratón
    P16–19, 22 °C, M en parches del cáliz);
  - Na y densidades del modelo de Sierksma y Borst 2021 (PLoS Comput Biol,
    PMC8570497, TC).

  La cinética m² del canal de Ca2+ ya es la de Borst y Sakmann 1998
  (α = 1,78 ms⁻¹·e^(V/23,3), β = 0,14 ms⁻¹·e^(−V/15)); hay que verificarla en
  el original.

### 1.2 Entrada de Ca2+ y nanodominio

- ICa con una orden de voltaje en forma de PA: pico −1,9 ± 0,6 nA, FWHM
  0,51 ± 0,05 ms (Sierksma y Borst 2021, TC).
- Ca2+ local en el sensor por PA a P12–15: 35,1 ± 2,2 µM, semiancho
  320 ± 23 µs, a 21–24 °C (Kochubey et al. 2009, J Physiol, PMC2718258,
  Fig. 5–6, TC).

El Ca2+ local de Kochubey no es una medida directa: se calculó hacia atrás
desde la liberación medida con su sensor ajustado (Fig. 6C). Es una diana solo
si se usa con ese mismo sensor. La ICa de Sierksma y Borst sí es una medida
intermedia independiente de la liberación.

**Diagnóstico cuantitativo de v0.27** (campo medio, publicado): el sensor ve
un pico de 16 µM con un semiancho de 210 µs. Con un pulso gaussiano de esa
forma, la probabilidad de fusión es de 0,003 con el sensor de Lou y de 0,003
con el de Kochubey. Con el pico de 35 µM y el semiancho de 210 µs pasa a
0,04–0,05. Con 16 µM y 320 µs, a 0,011. La falta de liberación viene sobre todo
del pico de Ca2+ en el sensor y, en segundo lugar, de su duración, que fija la
espiga (`reference/explore_sensor_gamma.py`; U-2026-018). Por eso la espiga va
primero.

### 1.3 Liberación vesicular

- **Pv medida:** 0,19 ± 0,02 por sitio a P13–15, con N = 719 ± 194 sitios,
  a 25–27 °C y 2 mM de Ca (Koike-Tani et al. 2008, PMC2479559, Fig. 6B, TC).
- **Nuestro modelo, 0,02–0,03.** No es un error: coincide con el modelo de
  Nakamura et al. 2015 cuando el sensor ve uno o dos canales abiertos. Ese
  modelo necesita unos 26 canales por agregado para llegar a 0,19, mientras
  que la microscopía electrónica cuenta 18 Cav2.1 por agregado. Es un hueco
  abierto entre estructura y función, no un parámetro que corregir.
- **Desviación nuestra:** Nakamura usó el sensor de Kochubey 2009 a P12–15,
  no el de Lou 2005 (tabla S2).
  - Su tabla S2 imprime una tasa de fusión de 0,696 ms⁻¹.
  - Kochubey da γ = 6960 s⁻¹, es decir, 6,96 ms⁻¹.
  - Es una posible errata ×10. La conclusión retirada en U-2026-014 («el
    sensor de Kochubey no aumenta la liberación») pudo apoyarse en ella y se
    reexamina en un estudio nuevo.

### 1.4 Receptores AMPA

Implementamos la simplificación de Kufel y Wojcik 2018, no el esquema de
Postlethwaite et al. 2007 (PMC2075387; esquema 1 comprobado en la imagen
original y tabla 1, TC).

| | Postlethwaite (original) | Implementado en v0.27 |
|---|---|---|
| Unión | cooperativa: kB, 2kB, 3kB, 4kB; desunión 4kU…kU | independiente: (4−i)kB, i·kU |
| Apertura | i·kO | kO |
| Desensibilización | i·kD | kD |
| Unión entre desensibilizados | sí | no |
| kD | **4 s⁻¹** | 4·10³ s⁻¹ (Kufel) |

Con kD = 4 s⁻¹ casi no hay desensibilización, y GluA4 se desensibiliza en
≈ 1 ms. Es un conflicto entre fuentes que no se resuelve por preferencia: se
estudiarán los dos valores. Tampoco el glutamato exponencial es de
Postlethwaite. Su modelo de Monte Carlo usa 6000 moléculas,
D = 0,3 µm²/ms y una hendidura de 28 nm.

**Dato de comparación mal emparejado en v0.27.** Postlethwaite registró a
P10–11 y −60 mV (reversión +7 mV). Su τ de 0,75 ms es la componente rápida de
un ajuste biexponencial (τ lenta 6,39 ms, con un 15,3 % del total), no un
ajuste 80–20 %. Su mEPSC: −33 pA, subida 0,25 ms y τ 0,51 ms, a 25 °C.

Datos a P12–14, independientes de Postlethwaite:

| Fuente | Condiciones | Medida |
|---|---|---|
| Taschenberger y von Gersdorff 2000, PMC6773022, tabla 1 | 21–23 °C, −70 mV | eEPSC 10,7 nA; subida 20–80 % 127 µs; τ 0,44 y 4,21 ms; EPSC cuántico 79,5 pA |
| Koike-Tani 2005, PMC6725220 | P13–14 | qEPSC τ rápida 0,45 ms |

### 1.5 Receptores NMDA

- **Lo que usamos:** tasas a 34 °C (Bartol 2015) escaladas con un Q10; el pico
  cuántico llega a ≈ 18 ms.
- **Fuente medida a 23 °C:** esquema GluN1/GluN2A de Erreger et al. 2005
  (J Physiol, PMC1665591, TC), con dos uniones y compuertas f y s:

  | Constante | Valor |
  |---|---|
  | kon | 31,6 µM⁻¹s⁻¹ |
  | koff | 1010 s⁻¹ |
  | kf+ / kf− | 3140 / 174 s⁻¹ |
  | ks+ / ks− | 230 / 178 s⁻¹ |
  | kd1+ / kd1− | 85,1 / 29,7 s⁻¹ |
  | kd2+ / kd2− | 230 / 1,01 s⁻¹ |

  En el cáliz no se mide un cambio simple de GluN2B a GluN2A (Joshi y Wang
  2002, TC). A P18 no hay sensibilidad a ifenprodil (Steinert 2010, 37 °C, TC).

### 1.6 Ca2+ postsináptico

En la célula principal del MNTB no hay medidas de capacidad de tampón, de
fracción de corriente de Ca2+ ni de extrusión. La capa de v0.27 nunca será
interpretable allí. La plasticidad se estudiará en espinas de CA1, donde sí
hay datos:

- κ = 20 y extrusión de 1,6 ms⁻¹ (Sabatini et al. 2002, vía Nimchinsky 2004).
- NMDAR que se abren por liberación: n ≈ 3 (Nimchinsky et al. 2004,
  PMC6730404, TC).
- Cociente del Ca2+ en la espina entre +20 y −20 ms: 250 ± 27 % a 3 mM y
  132 ± 17 % a 1,3 mM (Inglebert et al. 2020, PMC7777146, TC).

## 2. Plan por etapas

Cada etapa tiene un registro previo, un validador independiente y su propia
auditoría.

1. **Espiga del cáliz:** terminal con Na, Kv1 y Kv3 medidos. Validación de la
   forma del PA y de la ICa con una orden en forma de PA (pico, FWHM y
   momento respecto al pico del PA) frente a las mediciones anteriores, sin
   reajustar densidades.
2. **Nanodominio y sensor:** sensor de Kochubey a P12–15 con el γ original.
   Prueba intermedia: Ca2+ en el sensor frente a 35 µM y 0,32 ms. Pv frente a
   0,19 como medida del hueco entre estructura y función, sin forzarlo.
3. **AMPA:** esquema 1 exacto de Postlethwaite, con kD en dos brazos
   (4 s⁻¹ y 4·10³ s⁻¹) y glutamato calculado por difusión en la hendidura con
   sus parámetros. Prueba frente a datos independientes de P12–14
   (Taschenberger 2000, Koike-Tani 2005) con su mismo método de ajuste.
4. **NMDA:** esquema de Erreger 2005 a 23 °C con bloqueo por Mg2+ medido.
5. **Espina de CA1:** compartimento de Ca2+ con κ y extrusión medidos, NMDAR y
   PA retropropagado. Prueba independiente: el cociente del Ca2+ de Inglebert
   2020 según el [Ca]o.
6. **Bioquímica de la plasticidad:** calmodulina de dos lóbulos (Faas 2011,
   35 °C), CaMKII (Pepke 2010, tabla S1, pendiente de extraer), PP1 (Bradshaw
   2003) y calcineurina (Stemmer y Klee).
   - Pruebas unitarias frente a las curvas de Bradshaw y a la cinética FLIM de
     CaMKII (Lee 2009; Chang 2017).
   - Prueba reservada: el conjunto de Inglebert 2020, que nunca se usa para
     ajustar.
   - Las ramas que hoy solo tienen valores ajustados (PKA, inhibidor-1, [PP1]
     y [CaN] en la espina, tráfico de AMPAR) quedan como incógnitas explícitas
     y no como reglas impuestas.

## 2b. Estado de las etapas

- **Etapa 1, estudio J** ([resultados](../CALYX_SPIKE.md)): la espiga generada
  solo con cinéticas y corrientes medidas sale 3,8 veces más ancha que la
  medida (`not_supported`). La ICa con PA impuesto reproduce la publicada
  (`supported`). Las causas se diagnosticaron en U-2026-019. La etapa sigue
  abierta: el próximo estudio usará canales medidos en rata P13–15 en célula
  entera y dos compartimentos (estudio K).
- **Etapa 1, estudio K** ([resultados](../TWO_COMPARTMENT_SPIKE.md)): con
  heminodo y cáliz separados, K⁺ de rata en célula entera y densidades
  derivadas de la pinza simulada, el semiancho es de 719 µs (`not_supported`),
  igual que en J. Los datos de célula entera heredan errores de pinza
  (U-2026-021). Siguiente registro: modelar la resistencia en serie de las
  calibraciones.
- **Etapa 2, estudio L** ([resultados](../IMPOSED_AP_RELEASE.md)): con la forma
  del PA medida impuesta y el sensor de Kochubey, la Pv es 0,025 frente a 0,19
  (`not_supported`). El Ca²⁺ local equivalente es de 48 µM y 101 µs, frente a
  35 µM y 320 µs (`not_supported`). El pico de Ca²⁺ ya basta; falta duración
  (U-2026-020). La etapa sigue abierta: el siguiente registro probará una
  población de distancias canal–sensor independiente antes de tocar la
  cinética del canal.
- **Etapa 2, estudio M** ([resultados](../SPATIAL_RELEASE.md), verificado):
  - M1 (semiancho de la liberación): 180 µs, `same_order`.
  - M2 (Ca²⁺ equivalente): 33 µM y 128 µs, `not_supported`.
  - M3 (Pv): 0,015, `not_supported`.

  Lectura:
  - La geometría no cambia la duración del Ca²⁺ local.
  - La asincronía entre zonas reproduce la duración equivalente, pero no la
    dosis (U-2026-022).
  - El parámetro más influyente sin fijar es la corriente unitaria durante
    el PA.
- **Etapa 1, estudio N** ([resultados](../SERIES_RESISTANCE.md),
  `unverified`): con la Rs de los registros de calibración, la dV/dt queda en
  1115 V/s (medida 1108) y el semiancho en 489 µs.
  - La Rs alarga, no acorta, la subida aparente del Kv3 en este modelo
    (U-2026-023).
  - El control ideal falla por el protocolo de calibración del Kv1
    (U-2026-024).
  - El TEA (+28 % frente a +68 %) indica que el Kv3 pesa demasiado poco en el
    PA.
  - Siguiente registro: cinéticas de Kv3 de parches y protocolos de
    calibración idénticos.

## 3. Huecos de la literatura

- Ca2+ postsináptico de la célula principal del MNTB.
- Tiempo al pico de la NMDA del cáliz a 25 °C.
- Recuento total de NMDAR, PP1 y CaN por espina.
- Cinética del tráfico de AMPAR tras la fosforilación.
- Textos completos que no se pudieron leer: Borst y Sakmann 1998; Sabatini et
  al. 2002; tabla S1 de Pepke et al. 2010; tablas de Zhabotinsky 2000.
