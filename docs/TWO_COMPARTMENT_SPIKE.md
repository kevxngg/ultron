# Espiga del cáliz con dos compartimentos (estudio K, etapa 1)

Registro previo: [v0.28-two-compartment-spike](science-superpowers/preregistrations/v0.28-two-compartment-spike.md)
(1e54c73). Código: `src/two_compartment.rs` y
`examples/two_compartment_spike.rs`. Validador independiente:
`reference/validate_two_compartment.py`, escrito solo desde el registro y sin
leer el código Rust.

## Qué se construyó

- **Heminodo H.** Cilindro de 2,16 µm de diámetro y 20 µm de largo (1,36 pF).
  Lleva el Na⁺ de Yang 2014, la INaP de Huang y Trussell 2008 y el Kv1 de
  rata P13–15 en célula entera.
- **Cáliz C.** 15,34 pF, con el Kv3 de rata P13–15 en célula entera y el Ca²⁺
  de Borst y Sakmann 1998.
- **Acoplamiento.** R_ax = 2,73 MΩ (R_a = 100 Ω·cm).
- **Kv3.** n³ reproduce la G(V) medida (V½ −2,9 mV, k 7,8 mV). τ toma la
  forma de Wang 1998, escalada a la subida medida de 0,5 ms a +40 mV
  (κ3 = 0,403). A 22 °C se aplica un Q10 = 3, lo que multiplica τ por 1,55.
- **Densidades.** Salen de simular el propio protocolo de pinza (fijación
  ideal de C, heminodo libre, resta de la respuesta pasiva). Nada se ajustó a
  la forma del PA.

## Resultados (`central`)

| Medida | Modelo | Medida (P12–14, 21–23 °C) | Decisión |
|---|---|---|---|
| K1 semiancho | 719 µs | 191 ± 8 µs | `not_supported` (3,8×) |
| K2 amplitud | 91,3 mV | 126 ± 2 mV | `not_supported` |
| K2 dV/dt máxima | 661 V/s | 1108 ± 10 V/s | `same_order` |
| K3 rejilla en la ventana | 0 de 8 alcanzables | — | — |

**Validez:**
- Cambio con el paso mitad: ≤ 3·10⁻⁹.
- Las subidas de K⁺ simuladas dan 0,5000 y 2,0000 ms.
- El validador Python coincide en todas las claves de `central`, con
  diferencias ≤ 10⁻⁷ relativas.

El resultado está verificado.

**Rejilla (L × R_a) y brazos** (semiancho / amplitud / dV/dt):

| | R_a 50 Ω·cm | R_a 100 | R_a 200 |
|---|---|---|---|
| L 12 µm | 720 µs / 92,9 / 507 | 723 / 92,0 / 556 | 749 / 89,8 / 718 |
| L 20 µm | 716 / 92,6 / 538 | 719 / 91,3 / 661 | 997 / 86,0 / 946 |
| L 36 µm | 690 / 92,9 / 631 | 776 / 89,4 / 858 | inalcanzable por la pinza |

| Brazo | Semiancho | Amplitud | dV/dt |
|---|---|---|---|
| `kv1_ishikawa` | 655 µs | 91,0 mV | 641 V/s |
| `q10_2` | 667 µs | 90,5 mV | 660 V/s |
| `no_inap` | 667 µs | 92,3 mV | 672 V/s |
| `ina_berret` | 373 µs | 104,8 mV | 1199 V/s |

El brazo `ina_berret` no es una espiga de Na⁺ más rápida, sino un artefacto
del protocolo. Con menos Na⁺, el umbral sube a 12,8 nA. El pulso de 19 nA
durante 0,1 ms deposita 1,9 pC, que por sí solos despolarizan 16,7 pF unos
115 mV. El PA lo forma el estímulo. Lo señalaron tanto el validador como el
análisis Rust.

**Predicción registrada:**
- **Acertada:** dV/dt `same_order`, amplitud `not_supported`, K3 = 0 y la
  configuración L 36 µm / R_a 200 Ω·cm inalcanzable por la pinza.
- **Fallida:** K1. Esperaba 220–350 µs y salieron 719 µs, casi lo mismo que
  con el modelo de un compartimento de J.

Ambigüedades resueltas por el validador: lista completa A1–A14 en el
`analysis.json`. Las principales:
- κ por fórmula cerrada, equivalente a la bisección;
- en la calibración de Na⁺, H solo tiene Na⁺ transitorio e INaP;
- la E_Na de la INaP en la calibración es la de las condiciones de Leão (con
  la del modelo, P_Na cambia −0,18 %);
- `ina_berret` mantiene el protocolo de −100 a −30 mV.

La implementación Rust tomó las mismas decisiones.

## Diagnóstico (exploratorio, posterior a los resultados)

Traza de `central`: V_H llega a +16,6 mV y V_C a +11,3 mV, frente a unos
+46 mV medidos. Después, V_C baja de forma lenta y casi lineal, de +11 a
−30 mV en unos 0,45 ms.

**Kv3 demasiado lento en el rango del PA.** Con la escala que reproduce los
0,5 ms de subida a +40 mV y 26 °C, τn a +10 mV y 22 °C vale 0,78 ms. Con n³,
la activación en los ≈ 200 µs que la membrana pasa por encima de 0 mV es
mínima. Las subidas de célula entera incluyen el retraso de la propia pinza
(Rs·Cm de un terminal de 16 pF) y el de la carga del heminodo. Es plausible
que la cinética intrínseca sea más rápida que la medida.

**INa limitada.** La densidad de Na⁺ que da 12,2 nA en la pipeta, a través
de R_ax, solo lleva a H hasta +17 mV en pinza de corriente. La pinza ideal
del modelo no incluye la resistencia en serie, que reduce la corriente
medida. Por tanto, el dato de 12,2 nA es una cota inferior también aquí.

Intervenciones de atribución sobre `central` (fuga recalculada; **no** son
ajustes):

| Intervención | Semiancho | Amplitud | dV/dt |
|---|---|---|---|
| ninguna | 719 µs | 91,3 mV | 661 V/s |
| τ del Kv3 /2 | 568 µs | 90,9 mV | 661 V/s |
| τ del Kv3 /4 | 478 µs | 89,4 mV | 661 V/s |
| P_Na ×2 | 613 µs | 99,2 mV | 947 V/s |
| P_Na ×4 | 542 µs | 105,8 mV | 1260 V/s |
| τ del Kv3 /4 y P_Na ×4 | 334 µs | 103,3 mV | 1260 V/s |
| estímulo 1,1× umbral | 723 µs | 90,9 mV | 624 V/s |
| estímulo 3× umbral | 674 µs | 92,1 mV | 1064 V/s |

Ninguna intervención aislada ni combinada llega a 191 µs, igual que en J.
El protocolo de estímulo inyectado mueve mucho la dV/dt máxima (de 624 a
1064 V/s) y poco el semiancho: la dV/dt de K2 depende de una aproximación
declarada.

## Consecuencias

- **Dos compartimentos no bastan para resolver la espiga.** El cuello de
  botella está en los datos de entrada: las cinéticas y densidades de célula
  entera tienen errores de pinza que se reproducen fielmente en el modelo.
  Lo confirma que J y K, con estructuras distintas, dan casi el mismo
  semiancho. Queda registrado como U-2026-021.
- **La etapa 1 sigue abierta.** Un estudio nuevo necesitaría una de estas
  vías:
  1. cinéticas de Kv3 y Na⁺ de parches del cáliz o del heminodo de rata,
     donde la pinza es rápida (sin publicar en lo revisado);
  2. modelar la resistencia en serie y la compensación de los registros de
     calibración, para que las densidades salgan corregidas por el mismo
     error que tuvo la medida.

  La vía 2 no usa la forma del PA y es la siguiente candidata.
- **La etapa 2 sigue con el PA medido impuesto** (estudio L), que no depende
  de esto.
