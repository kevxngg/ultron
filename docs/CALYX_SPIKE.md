# Espiga del cáliz con conductancias medidas (estudio J, etapa 1)

Registro previo: [v0.28-calyx-spike](science-superpowers/preregistrations/v0.28-calyx-spike.md)
(d71f68e). Código: `src/calyx.rs`, `examples/calyx_spike.rs`. Validador
independiente: `reference/validate_calyx_spike.py`, escrito solo desde el
registro y sin leer el código Rust.

## Qué se construyó

- **Compartimento:** uno solo, que agrupa heminodo y cáliz. Está a 22 °C, sin
  Q10.
- **Cinéticas:** las de Yang 2014 para Na⁺ (cinco estados), Kv3 y Kv1 (seis
  estados), y el canal de Ca²⁺ m² de Borst y Sakmann 1998.
- **Permeabilidades GHK**, cada una derivada de una medida en pinza de voltaje
  distinta de la forma del PA:

  | Permeabilidad | Corriente de calibración | Fuente |
  |---|---|---|
  | Kv3 | 13,6 nA a +47 mV y 10 ms | Nakamura y Takahashi 2007 |
  | Kv1 | 6,2 nA a +47 mV y 10 ms | Nakamura y Takahashi 2007 |
  | Na⁺ | pico de 12,2 nA a −30 mV | Leão 2005 |

- **Fuga:** sale de la conductancia en reposo de 5,24 nS (Kim 2010).
- **Capacitancia:** 16,7 pF.

Nada se ajustó a la forma del PA.

## Resultados (`base`, dt = 10 ns)

| Medida | Modelo | Medida (P12–14, 21–23 °C) | Decisión |
|---|---|---|---|
| J1 semiancho | 725 µs | 191 ± 8 µs | `not_supported` (3,8×) |
| J2 amplitud | 101,6 mV | 126 ± 2 mV | `not_supported` |
| J2 dV/dt máxima | 526 V/s | 1108 ± 10 V/s | `not_supported` (factor 2,1) |
| J3 ICa, PA impuesto (semicoseno) | −2,58 nA; 0,291 ms; 0,787 pC | −2,5 nA; 0,36 ms; 0,92 pC | `supported` |

- **Paso mitad:** cambio relativo ≤ 6·10⁻⁹.
- **Validador Python:** 63 comparaciones dentro del 1 %, con diferencias de
  ≤ 10⁻⁷.
- **Forma lineal de la plantilla (sensibilidad):** −1,87 nA; 0,437 ms;
  0,809 pC. La amplitud de la ICa depende de la forma supuesta, y la carga
  depende poco de ella.

Brazos descriptivos:

| Brazo | Semiancho | Amplitud | dV/dt máxima |
|---|---|---|---|
| `cap20` | 815 µs | 98,7 mV | 457 V/s |
| `rest88` | 847 µs | 110,3 mV | 550 V/s |
| `ktotal` | 678 µs | 101,3 mV | 526 V/s |

Ambigüedad resuelta por el validador: la tabla del registro no da ventana de
factor 2 para la amplitud, así que esta solo admite `supported` o
`not_supported`. Si se leyera «mismas etiquetas que J1» como factor 2, sería
`same_order`. Ninguna lectura cambia J1.

Predicción registrada:
- **Acertada:** la dV/dt quedó por debajo de 730 V/s, y J3 salió `supported`.
- **Fallida:** esperaba un semiancho de 0,25–0,4 ms y salió de 0,73 ms.

## Diagnóstico (exploratorio, posterior a los resultados)

Durante el PA, Kv3 solo llega a 1,65 nA y Kv1 a 1,59 nA, mientras que la ICa
alcanza −1,6 nA y sostiene la meseta. La causa es una combinación de
discrepancias medidas entre fuentes, no un error numérico:

1. **Activación de Kv3.**
   - Con el esquema de Yang, la curva de activación normalizada (10 ms) tiene
     un V½ ≥ +22 mV y no satura a +60 mV. La probabilidad de apertura
     estacionaria máxima es 0,31.
   - En célula entera de rata P13–15, Nakamura y Takahashi midieron un V½ de
     −2,9 ± 4,1 mV.
   - La calibración a +47 mV da la corriente correcta a ese voltaje, pero
     demasiado poca entre 0 y +20 mV.
2. **Velocidad de Kv3.** La subida 10–90 % a +40 mV es de 1,17 ms a 22 °C,
   frente a 0,5 ± 0,1 ms medida (25–27 °C).
3. **INa.** Para alcanzar 1108 V/s con 16,7 pF hacen falta unos 18,5 nA netos.
   El pico medido de 12,2 nA en célula entera seguramente está subestimado por
   la resistencia en serie, como advierten sus autores (rango de 2 a 25 nA).

Intervenciones de atribución. **No** son ajustes ni resultados:

| Intervención | Semiancho | dV/dt |
|---|---|---|
| ninguna (`base`) | 725 µs | 526 V/s |
| sin Ca²⁺ | 563 µs | 525 V/s |
| Kv3 desplazado −25 mV y recalibrado | 537 µs | 522 V/s |
| Na⁺ ×2 | 535 µs | 884 V/s |
| Kv3 desplazado + Na⁺ ×2 | 415 µs | 880 V/s |
| Kv3 desplazado y 2,34× más rápido + Na⁺ ×2 | 334 µs | 867 V/s |
| ídem, sin Ca²⁺ | 312 µs | 867 V/s |

Ninguna combinación de estas tres discrepancias llega a 191 µs. Lo que queda
apunta a la estructura: un compartimento único sin axón ni heminodo separado,
y cinéticas de ratón P16–19 en parches usadas para rata P12–14 en célula
entera. Es un resultado, no un defecto que corregir aquí. La etapa 1 sigue
abierta.

## Consecuencias

- La espiga de este terminal **no** sirve todavía para la etapa 2: daría una
  entrada de Ca²⁺ demasiado larga.
- J3 indica que el canal de Ca²⁺ implementado reproduce, con una plantilla de
  PA medida, la corriente que publicaron sus autores. Una vía defendible es
  imponer una forma de PA medida mientras se resuelve la espiga generada.
- Siguiente estudio (registro nuevo): canales con curvas de activación medidas
  en el mismo tipo de preparación (rata P13–15, célula entera), y dos
  compartimentos (cáliz y heminodo con axón). Se validaría contra la misma
  forma del PA, que sigue sin usarse para ajustar.
