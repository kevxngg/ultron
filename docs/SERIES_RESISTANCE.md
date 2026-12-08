# Resistencia en serie en las calibraciones del cáliz (estudio N, etapa 1)

Registro previo: [v0.28-series-resistance](science-superpowers/preregistrations/v0.28-series-resistance.md)
(4b29eb6). Seguimiento posterior:
[v0.28-kv1-matched-control](science-superpowers/preregistrations/v0.28-kv1-matched-control.md)
(e058a21).

Código: `src/series_resistance.rs`, `TwoCompartment::clamp_record` en
`src/two_compartment.rs` y `examples/series_resistance.rs`.

Validador independiente: `reference/validate_series_resistance.py`, escrito
solo desde el registro y sin leer el código Rust.

Evidencia: artefacto `series-resistance-evidence` del
[CI 47746425408](https://github.com/kevxngg/ultron/actions/runs/47746425408).

## Pregunta

Los estudios J y K calibraron densidades y cinéticas con una pinza ideal. Si
se simulan los registros de calibración con su resistencia en serie residual
(Rs_res) y el heminodo sin fijar, ¿se acerca el PA al medido (191 µs)?

La hipótesis se registró como falsable y por partes: Na⁺ del heminodo,
amplitud de K⁺ y cinética de Kv3. Además, el efecto del TEA (Ishikawa 2003)
sirve como validación independiente.

## Estado: `unverified`

El brazo `ideal` debía reproducir el semiancho de K con un error ≤ 1 %. Da
730,87 µs frente a 719,09 µs: un 1,64 %.

P_Na, P_Kv3 y κ3 coinciden con K (≤ 3·10⁻⁵). La diferencia viene de κ1:
1,252 en N frente a 1,159 en K. Son dos protocolos distintos para calibrar la
misma subida de 2 ms:
- K la calcula en forma cerrada, con la compuerta a voltaje fijo;
- N la mide en la corriente farmacológica registrada en el cáliz, con el
  heminodo libre detrás de R_ax.

El registro admitía que κ1 difiriera, pero no previó que eso moviera el
semiancho más de un 1 %. **Es un defecto del registro**, no del código. El
límite no se cambia, y N1–N4 quedan `unverified`.

El seguimiento e058a21 fija κ1 al valor de K y obtiene 719,085 µs en Rust y
en Python. Se registró **después** de conocer este diagnóstico, así que
confirma la localización de la discrepancia pero no es evidencia
independiente. Además, su commit no lleva el prefijo `prereg-freeze:` de la
convención.

**Otras comprobaciones:**
- Rust y Python coinciden en todos los brazos (≤ 4·10⁻¹¹ relativo en los
  parámetros).
- El paso mitad cambia el semiancho de `central` en 5,5·10⁻⁹.

## Desviaciones del registro (declaradas aquí)

1. **Paso del Na⁺.** Con el dt = 1·10⁻⁷ s registrado, RK4 es inestable para
   la cadena de Na⁺ con el heminodo por debajo de −75 mV: β(−100 mV)
   ≈ 1,1·10⁸ s⁻¹. Todos los brazos salían «inalcanzables».
   - Se integra el primer milisegundo de cada registro de Na⁺ a dt/10
     (10 ns, el paso de K), también en la pinza ideal.
   - El registro justificaba el paso solo con τ_pinza y omitió la rigidez del
     Na⁺.
   - Lo detectó el validador independiente.
2. **Búsqueda de raíces.** El registro dice «bisección geométrica entre 10⁻² y
   10² veces el valor de K». La implementación final usa `local_log_root`:
   acota la raíz alrededor de la iteración actual y amplía el intervalo solo
   si hace falta.
   - Con funciones monótonas da la misma raíz.
   - Con la subida del Kv1, que puede saltar de forma discontinua (ver
     `rs_high`), puede elegir otra rama.
   - Es una desviación, no algo que el registro exija; la auditoría inicial
     lo describía al revés.
3. **Convenciones no especificadas.** Resueltas igual en Rust y Python:
   - signo de la corriente registrada (el texto del registro se contradecía);
   - estado estacionario previo al escalón con Rs;
   - Rs = 0 como pinza ideal en los brazos parciales.

   Lista completa A1–A14 en el `analysis.json`.

## Resultados por brazo

Valores por ventana, publicados aunque el estudio esté `unverified`:

| Brazo | P_Na / ideal | P_Kv3 / ideal | κ3 | P_Kv1 / ideal | κ1 | Semiancho | Amplitud | dV/dt máx | TEA semiancho | TEA amplitud |
|---|---|---|---|---|---|---|---|---|---|---|
| `ideal` | 1 | 1 | 0,403 | 1 | 1,25 | 731 µs | 91,7 mV | 661 V/s | +29 % | +0,2 % |
| `central` | 2,93 | 1,53 | 0,387 | 2,10 | 1,73 | **489 µs** | 101,2 mV | 1115 V/s | +28 % | +0,3 % |
| `rs_low` | 1,21 | 1,21 | 0,338 | 1,36 | 1,48 | 606 µs | 93,2 mV | 735 V/s | +32 % | +0,3 % |
| `rs_high` | 55,4 | 3,30 | 0,702 | 9,55 | 4,88 | 440 µs | 119,3 mV | 2421 V/s | +218 % | +0,2 % |
| `filter5k` | 4,75 | 1,53 | 0,383 | 2,10 | 1,72 | 455 µs | 105,4 mV | 1338 V/s | +35 % | +0,3 % |
| `no_traynelis` | — | — | — | — | — | inalcanzable | | | | |
| `na_only` | 2,93 | 1 | 0,403 | 1 | 1,25 | 574 µs | 103,4 mV | 1117 V/s | +59 % | +0,2 % |
| `k_only` | 1 | 1,53 | 0,387 | 2,10 | 1,73 | 602 µs | 89,6 mV | 658 V/s | +17 % | +0,2 % |

Medido: 191 ± 8 µs, 126 ± 2 mV, 1108 ± 10 V/s; TEA +68 ± 3 % y +10 ± 2 %.

| Decisión | Valor | Por ventana | Estado |
|---|---|---|---|
| N1 semiancho | 489 µs | `not_supported` (> 450 µs) | `unverified` |
| N2 P_Na central/ideal | 2,93 | `supported` (≥ 2) | `unverified` |
| N3 κ3 central/ideal | 0,960 | `not_supported` (< 1) | `unverified` |
| N4 TEA | +28 % / +0,3 % | `not_supported` | `unverified` |

**Predicción registrada:**
- **Acertada:** N1 `not_supported` (predije 450–700 µs) y N2 (predije 1,5–3).
- **Fallida:**
  - N3: predije κ3 1,2–1,8 veces el ideal y salió 0,96;
  - P_Kv3 con Traynelis: predije un cambio < 20 % y cambió +53 %;
  - `no_traynelis`: lo esperaba alcanzable y no lo es.

## Interpretación (exploratoria; el estudio está `unverified`)

1. **La parte Na⁺ de la hipótesis gana apoyo.** Reproducir los 12,2 nA a
   través de Rs_res + R_ax exige casi 3 veces más Na⁺. Con eso, la dV/dt
   máxima pasa de 661 a 1115 V/s, en el valor medido (1108). Nada se ajustó a
   la dV/dt.
2. **La parte cinética del Kv3 se invierte.** En este modelo la Rs **alarga**
   la subida aparente del Kv3; la simulación exploratoria de un compartimento
   la acortaba.
   - Causa probable: la caída I·Rs deja la membrana cerca de +12 mV en lugar
     de +40 mV. Ahí la τ de la forma de Wang es unas 3 veces mayor.
   - Corregir la Rs deja κ3 casi igual (0,96): el Kv3 no se vuelve más rápido.
   - La dirección del sesgo depende de la forma de τ(V), que no está medida
     en el cáliz.
3. **El PA sigue ancho (489 µs) y el TEA lo delata.** El modelo responde al
   TEA con +28 % de semiancho, frente al +68 % medido. La amplitud apenas
   cambia (+0,3 % frente a +10 %).
   - Durante el PA del modelo, el Kv3 pesa poco. La repolarización la llevan
     el Kv1 (recalibrado 2,1 veces mayor) y la inactivación del Na⁺.
   - El brazo `na_only`, sin tocar el K⁺, da +59 % con TEA, cerca del valor
     medido.
   - Es decir, la recalibración del K⁺ por Rs empeora el reparto entre Kv3 y
     Kv1.
4. **`rs_high` no es fiable.**
   - La Rs residual de 3–3,75 MΩ obliga a 55 veces más Na⁺ y a un Kv1 9,5
     veces mayor. κ1 deriva durante 24 ciclos.
   - El validador, en su ejecución independiente anterior al cambio de
     buscador, midió que la subida del Kv1 en el κ1 final era de 3,92 ms en
     lugar de 2,0. La subida salta de forma discontinua con κ1.
   - No se ha vuelto a comprobar con el buscador final.
   - Es un problema de condicionamiento del protocolo, no un resultado
     biológico.
5. **`no_traynelis` es inalcanzable.** Si la Tabla 1 de Nakamura fuera cruda,
   el Kv1 no llegaría a 6,2 nA ni con 100 veces la permeabilidad de K. Esto
   apoya que esas amplitudes ya están corregidas.

## Consecuencias

- La etapa 1 sigue abierta. Los errores de registro explican la dV/dt, pero
  no el semiancho.
- **El cuello de botella pasa a ser el reparto Kv3/Kv1 y la forma de τ(V) del
  Kv3.** El TEA es la prueba independiente que lo distingue.
- **Siguiente registro:** usar cinéticas de Kv3 de parches (Nakamura 2007,
  Fig. 6; Y14, Markov) en lugar de la forma de Wang escalada. Calibrar Kv1 y
  Kv3 con el mismo protocolo en K y N, y declarar el TEA como validación
  antes de simular.
- Registrado como U-2026-023 (inversión del sesgo cinético) y U-2026-024
  (`ideal` frente a K: discrepancia de protocolo de calibración).
