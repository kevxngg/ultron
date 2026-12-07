# Ultron

[![CI](https://github.com/kevxngg/ultron/actions/workflows/ci.yml/badge.svg)](https://github.com/kevxngg/ultron/actions/workflows/ci.yml)
[![Release](https://img.shields.io/github/v/release/kevxngg/ultron)](https://github.com/kevxngg/ultron/releases)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

El Programa Ultron investiga cómo la materia, mediante sus propias leyes e
interacciones, podría llegar a vivir, pensar, experimentar y reconocerse a sí
misma, y cómo. No es una inteligencia artificial ni un modelo entrenado:
pretende reproducir procesos naturales desde las partículas, los átomos y la
química, y subir nivel a nivel por la vida, la neurona, el circuito y el
cerebro hasta la mente. La
mente y la conciencia no son el techo: si se alcanzan, el programa sigue
investigando qué más puede emerger.

La regla es que cada nivel se apoye en el anterior y nada se dé por hecho.
No se programan la inteligencia, las emociones, la identidad ni la conciencia:
se implementan mecanismos naturales y se mide lo que producen, separando hechos,
hipótesis y especulación ([propósito y criterios](docs/VISION.md)). Cada
mecanismo parte de ecuaciones y parámetros publicados con unidades SI (los que
faltan se declaran como hipótesis) y se verifica de forma independiente antes
de construir encima. El motor está escrito en Rust;
validadores independientes en Python vuelven a leer los datos que produce y
recalculan balances de masa, carga, ATP y energía.


## Observatorio multiescala

[![Animación cian del Observatorio de Ultron. Abrir visor interactivo.](docs/observatorio/ultron-cian.gif)](https://kevxngg.github.io/ultron/)

Explora el átomo de oxígeno, la molécula de agua, una neurona y una
sinapsis en el [visor interactivo](https://kevxngg.github.io/ultron/).
Explora la profundidad ilustrativa, pausa la animación o recorre los datos verificados
de calcio y liberación del estudio M. El visor identifica por separado
las ilustraciones conceptuales generadas con IA y las curvas de la simulación.
Las texturas orgánicas, los filamentos y el movimiento amplificado son educativos;
no son reconstrucciones microscópicas ni trayectorias calculadas de átomos.

La [v0.28.0](docs/releases/v0.28.0.md) completa la reproducción independiente
de M y N. El control adicional de Kv1 pasa el límite intacto del 1 %; el N
original conserva su discrepancia de 1,64 % y sus conclusiones sin verificar.
Véanse las cifras y los resultados negativos de M en la [auditoría](docs/AUDIT_V028.md).

## Dónde está el programa

El camino se divide en 47 apartados agrupados en siete etapas, más una fila
abierta para fenómenos que todavía no conocemos.
**Inicial**: mecanismo ejecutable y probado en un dominio limitado.
**Parcial**: existe una parte. **Pendiente**: sin implementar.

| Etapa | Apartados | Estado | Contenido |
|---|---|---|---|
| 1. Física | 1–8 | 3 iniciales, 5 parciales | Constantes CODATA, Coulomb, dinámica Verlet, hidrógeno, configuraciones electrónicas, ionización |
| 2. Química y origen de la vida | 9–16, 41–43 | 6 parciales, 5 pendientes | Composición, electrolitos, enzimas efectivas y termodinámica local; faltan enlaces, lípidos, ADN/ARN, autoorganización y protocélulas |
| 3. Energía celular y tejido | 17–20, 44 | 4 parciales, 1 pendiente | Glucólisis, TCA, lanzaderas redox, respiración, ATP sintasa, transporte mitocondrial y bomba Na/K acoplados |
| 4. Neurona y desarrollo | 21–23, 45–46 | 1 inicial, 2 parciales, 2 pendientes | Membrana Hodgkin-Huxley con iones dinámicos y disparo; faltan calcio, morfología, glía, desarrollo y energética del código |
| 5. Sinapsis y plasticidad | 24–27 | 4 parciales | Terminal presináptico con Ca2+, sensor de fusión y sitios finitos; sinapsis por conductancia y STDP aislada; falta unirlos y derivar la plasticidad del Ca2+ |
| 6. Circuitos y regiones | 28–31 | 1 inicial, 1 parcial, 2 pendientes | Microcircuitos con retardo, excitación e inhibición; sin regiones cerebrales |
| 7. Mente y conciencia | 32–40, 47 | 1 parcial, 9 pendientes | Percepción, memoria, aprendizaje, emoción, razonamiento, identidad, conciencia y sus medidas como objetivos de investigación |
| Más allá | abierta | — | Fenómenos emergentes no anticipados, registrados en [DISCOVERIES.md](docs/DISCOVERIES.md) |

28 de los 47 apartados tienen alguna implementación (en v0.22.0 eran 26 de
40). Es una medida de
cobertura, no de terminación: los apartados no pesan lo mismo y los de la
etapa 7 son los más difíciles. El detalle fila por fila está en la
[hoja de ruta](docs/ROADMAP.md) y en [PROJECT_STATUS.md](docs/PROJECT_STATUS.md).

## Qué funciona hoy

Un prototipo de neurona en el que el metabolismo y la electricidad están
acoplados de extremo a extremo, con inventarios finitos de átomos, carga y
nucleótidos:

```
glucosa y O2 → glucólisis, TCA y lanzaderas redox → respiración → gradiente de H+
→ ATP sintasa → transporte ANT/PiC → bomba Na/K → gradientes iónicos → voltaje
```

Cada eslabón puede bloquearse o alterarse para medir su efecto sobre el
potencial de membrana. Desde v0.22 la respiración puede usar potenciales redox
reales (NAD+/NADH, ubiquinona y O2) en lugar de una energía fija, y la sintasa
usa el potencial de fosforilación real de la matriz. Dos estudios
registrados de v0.22 muestran que, en este modelo, la energía de la
respiración no es lo que limita el ATP: mover la puerta fija ±10 kJ/mol o usar
los potenciales reales cambia el ATP a 10 s menos de un 0,31 %. La hipótesis,
no probada, es que el ATP sigue al aporte de NADH
([RESPIRATION.md](docs/RESPIRATION.md)).

Desde v0.23 la sinapsis empieza a tener mecanismo: un terminal presináptico
con canal de Ca2+, nanodominio, sensor de fusión de cinco sitios y sitios de
liberación finitos, impulsado por la espiga de la neurona. Con neurona y canal a
una temperatura coherente reproduce la cooperatividad de la liberación, la
prueba BAPTA/EGTA y la facilitación por Ca2+ residual, aunque en una ventana
estrecha y con parámetros hipotéticos. En v0.24, con canales estocásticos y
parámetros medidos en el cáliz, el modelo no reproduce el efecto del EGTA
medido (20 % frente a 56 %). En v0.25, cambiando un factor cada vez, la
geometría del grupo de canales resulta el factor dominante, aunque con la
rejilla usada la liberación cae demasiado. En v0.26, con la geometría
estocástica de Nakamura, el efecto del EGTA del modelo es compatible con el
medido en el cáliz real (0,58–0,65 frente a 0,56 ± 0,05); el detalle y los
límites están en [PRESYNAPTIC.md](docs/PRESYNAPTIC.md).
En v0.27 esa liberación mueve receptores AMPA y NMDA del soma del MNTB a 25 °C.
La τ rápida de la EPSC (0,62 ms) es compatible en sentido débil con la medida
(0,75 ± 0,09 ms), pero la amplitud es unas 15 veces menor
([POSTSYNAPTIC.md](docs/POSTSYNAPTIC.md)).
Microcircuitos y STDP siguen siendo experimentos aislados.

## Qué sigue

La etapa 3 ya ofrece una fuente de ATP verificada internamente (no validada
fisiológicamente), y la presinapsis detallada (v0.23–v0.26: canales
estocásticos, geometría del racimo y efecto del EGTA compatible con el medido)
queda cerrada como base. Las prioridades, alineadas con
[AUDIT_V027.md](docs/AUDIT_V027.md), son:

1. Plasticidad derivada del calcio (Graupner-Brunel): a calcio fisiológico, en
   CA3–CA1 la STDP de pares no basta (Inglebert et al. 2020). Antes, una espiga
   y una liberación más fieles, porque el Ca2+ NMDA de v0.27 no es interpretable.
2. Un microcircuito que aprenda una tarea medible, con controles.

La probabilidad de liberación del terminal (≈ 0,02–0,03 por sitio) sigue siendo
un pendiente documentado.

El metabolismo detallado queda como módulo verificado internamente; los circuitos usarán un
modelo efectivo de ATP derivado de él para poder escalar.

## Uso

Requisitos: Rust estable y Python 3.10 o superior, sin dependencias externas.

```sh
cargo test --all-targets
python -m unittest discover -s reference -p "test_*.py"
```

Cada experimento genera CSV con un ejemplo de Rust y se comprueba con su validador:

```sh
cargo run --release --example substrate_supply -- output/respiration --respiration
python reference/validate_respiration.py output/respiration
```

Hay 25 ejemplos en `examples/` y 26 validadores en `reference/`. La secuencia
completa de reproducción es la del [workflow de CI](.github/workflows/ci.yml).

```
src/         modelos en Rust, un módulo por mecanismo
examples/    experimentos reproducibles que exportan CSV
tests/       pruebas de integración por mecanismo
reference/   implementación de referencia y validadores en Python
data/        parámetros de calibración con su fuente
docs/        ecuaciones, fuentes, resultados y limitaciones
```

## Validación

La batería contiene 292 pruebas de Rust, 98 de Python y la ejecución de
todos los experimentos con sus validadores independientes. El CI exige además `rustfmt` y `clippy` sin avisos y ejecuta
los estudios registrados con sus validadores. Las hipótesis de cada estudio se
congelan en un prerregistro antes de mirar los resultados, y los resultados
negativos se publican igual. El historial está en
[validation.txt](docs/validation.txt).

## Documentación

- [VISION.md](docs/VISION.md): propósito, principios y criterios por nivel, sin techo
- [DISCOVERIES.md](docs/DISCOVERIES.md): registro de hallazgos propios, anomalías y resultados negativos
- [research/](docs/research): revisiones de literatura y [puentes causales entre escalas](docs/research/PUENTES_CAUSALES.md)
- [MODELS.md](docs/MODELS.md): ecuaciones, unidades, fuentes e interfaces
- [ROADMAP.md](docs/ROADMAP.md) y [PROJECT_STATUS.md](docs/PROJECT_STATUS.md): los 47 apartados y su estado
- Energía celular: [RESPIRATION.md](docs/RESPIRATION.md), [SYNTHASE.md](docs/SYNTHASE.md),
  [SYNTHASE_FACTORIZATION.md](docs/SYNTHASE_FACTORIZATION.md), [MITOCHONDRIA.md](docs/MITOCHONDRIA.md),
  [MITOCHONDRIAL_TRANSPORT.md](docs/MITOCHONDRIAL_TRANSPORT.md), [OUTER_MEMBRANE.md](docs/OUTER_MEMBRANE.md),
  [SUBSTRATE_SUPPLY.md](docs/SUBSTRATE_SUPPLY.md), [FUEL_METABOLISM.md](docs/FUEL_METABOLISM.md)
- Lanzaderas y enzimas: [REDOX_SHUTTLES.md](docs/REDOX_SHUTTLES.md), [SHUTTLE_ENZYMES.md](docs/SHUTTLE_ENZYMES.md),
  [ENZYME_CALIBRATION.md](docs/ENZYME_CALIBRATION.md), [MDH2_CALIBRATION.md](docs/MDH2_CALIBRATION.md),
  [GOT_CALIBRATION.md](docs/GOT_CALIBRATION.md), [GOT2_REVERSE_CALIBRATION.md](docs/GOT2_REVERSE_CALIBRATION.md)
- Membrana y actividad: [COUPLED_MEMBRANE.md](docs/COUPLED_MEMBRANE.md), [BASAL_PUMP.md](docs/BASAL_PUMP.md),
  [REPEATED_ACTIVITY.md](docs/REPEATED_ACTIVITY.md)
- Auditorías entre versiones: [v0.18](docs/AUDIT_V018.md), [v0.19](docs/AUDIT_V019.md),
  [v0.20](docs/AUDIT_V020.md), [v0.21](docs/AUDIT_V021.md), [v0.22](docs/AUDIT_V022.md)
- Notas de cada versión: [docs/releases](docs/releases) y [Releases](https://github.com/kevxngg/ultron/releases)

## Limitaciones

Los modelos son efectivos: describen tasas y balances, no estructuras
moleculares. Las soluciones se tratan como ideales, varios parámetros cinéticos
son hipótesis documentadas a falta de medidas y reproducir un ensayo enzimático
no valida fisiología neuronal. La recuperación iónica tras actividad es parcial
y no hay cierre termodinámico global. El cerebro y la mente son el destino del
programa: hasta que esos niveles se construyan y se validen, ningún resultado
actual debe presentarse como uno de ellos.

## Licencia

[MIT](LICENSE).
