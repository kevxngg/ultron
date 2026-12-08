# Programa Ultron: de los fundamentos a la vida, el cerebro, la mente y más allá

## Objetivo y método

Reproducir procesos naturales desde las escalas físicas más pequeñas para
investigar cómo pueden emerger la vida, un cerebro, una mente, la conciencia
y fenómenos que todavía no conocemos. El alcance incluye el origen de la vida,
el desarrollo, la percepción, la memoria, el aprendizaje, la emoción, la
identidad, la metacognición y la experiencia. Una función en esta lista es un
objetivo de investigación, no una capacidad ya implementada. No hay techo:
la tabla crece cuando la ciencia o un hallazgo propio lo justifican. Propósito,
principios y criterios por nivel en [VISION.md](VISION.md); hallazgos propios y
resultados negativos en [DISCOVERIES.md](DISCOVERIES.md).

El sistema será multiescala: los niveles inferiores aportan restricciones y
parámetros a modelos efectivos superiores. Actualmente existen experimentos
por escala, no una simulación unificada desde partículas hasta cognición.

## Estado real de v0.27.0

v0.27 une la liberación del cáliz corregido a receptores AMPA y NMDA del soma
del MNTB, a una temperatura de trabajo explícita de 25 °C. La τ rápida de la
EPSC evocada (0,623 ms, estudio I) es compatible en sentido débil con la medida
(0,75 ± 0,09 ms). La fija sobre todo la asincronía de la liberación. La
amplitud es unas 15 veces menor que la medida, por la baja probabilidad de
liberación. El estudio H quedó `unverified` porque su control de paso con 200
semillas no tenía potencia. Siguiente paso: corregir, mecanismo por mecanismo,
la espiga, la entrada de Ca2+, la liberación, los receptores y el Ca2+
postsináptico ([plan](research/FIDELIDAD_SINAPTICA.md)) antes de la plasticidad.
Etapa 1 en curso: el estudio J (espiga con conductancias medidas) dio un PA
3,8 veces más ancho que el medido, con las causas diagnosticadas
([CALYX_SPIKE.md](CALYX_SPIKE.md)). La ICa con PA impuesto sí coincide con la
medida.
Etapa 2 en curso: el estudio L impuso la forma del PA medida y el sensor de
Kochubey. La Pv sigue baja (0,025 frente a 0,19), porque el Ca²⁺ en el sensor
llega con pico suficiente (49 µM) pero dura unos 80 µs en lugar de ≈ 320 µs
([IMPOSED_AP_RELEASE.md](IMPOSED_AP_RELEASE.md)). En paralelo se prepara el
estudio K: espiga con dos compartimentos y canales de rata en célula entera.
Su resultado: 719 µs, igual que con un compartimento, porque las cinéticas y
corrientes de célula entera arrastran errores de pinza
([TWO_COMPARTMENT_SPIKE.md](TWO_COMPARTMENT_SPIKE.md)).
v0.28, estudio M ([SPATIAL_RELEASE.md](SPATIAL_RELEASE.md)): la geometría
medida de canales y sensores cambia la Pv (0,015) pero no la duración. Solo
la asincronía entre zonas alarga la liberación, y el Ca²⁺ por PA sigue
≈ 2,5 veces corto.
v0.28, estudio N ([SERIES_RESISTANCE.md](SERIES_RESISTANCE.md),
`unverified`): modelar la resistencia en serie de las calibraciones lleva la
dV/dt a la medida y el semiancho a 489 µs. El TEA delata un reparto Kv3/Kv1
erróneo.
Siguiente: (1) Kv3 con cinética de parches y el mismo protocolo de
calibración en todos los estudios, con TEA como validación registrada;
(2) corriente unitaria y canales abiertos por PA como fuente del déficit de
Ca²⁺; (3) solo después, plasticidad desde mecanismos bioquímicos.

## Estado de v0.26.0

v0.26 resuelve la discrepancia de v0.25 (era el Ca2+ residual del botón) y,
con la geometría estocástica de Nakamura (16 canales a 20–25 nm), obtiene una
inhibición por EGTA de 0,65 (0,58 con el residual fijado), compatible con el
0,56 ± 0,05 medido en el cáliz. La probabilidad de liberación (0,03) sigue
siendo baja frente al cáliz entero. Siguiente paso: unir la liberación a la
postsinapsis y derivar la plasticidad del Ca2+.

## Estado de v0.25.0

v0.25 separa las causas del déficit del EGTA cambiando un factor cada vez
(estudio F): la geometría del grupo de canales domina (inhibición de 0,20 a
0,64), la corriente corregida y el ATP aportan poco. El conjunto completo se
pasa (0,74) y deja la liberación en 0,5 %. La rejilla usada no es la del
modelo estocástico de Nakamura; una implementación independiente discrepa en
los brazos con geometría y EGTA. Siguiente paso: auditar esa discrepancia y
registrar una geometría fiel antes de unir la postsinapsis.

## Estado de v0.24.0

v0.24 añade canales de Ca2+ estocásticos con semilla reproducible y un conjunto
de parámetros del cáliz de Held a P14 (Nakamura et al. 2015). Comparado con una
medición que no se usó para ajustarlo, el modelo falla: 10 mM de EGTA inhiben
la liberación un 20 % frente al 56 % medido (estudio E). Hay al menos tres
explicaciones suficientes (geometría del grupo, saturación del sensor y dos
errores de transcripción declarados) que se separarán en un registro nuevo.

## Estado de v0.23.0

v0.23 añade un terminal presináptico con canal de Ca2+, nanodominio, sensor
alostérico de cinco sitios y sitios de liberación finitos
([PRESYNAPTIC.md](PRESYNAPTIC.md)). Con la neurona a 6,3 °C cada espiga agota
el terminal (estudio C, negativo). Con neurona y canal a una temperatura
coherente (24 °C) aparecen la cooperatividad (pendiente 3,47), la prueba
BAPTA/EGTA y la facilitación por Ca2+ residual (estudio D), pero sólo en una
ventana estrecha de temperatura y con parámetros hipotéticos. Falta conectar
la liberación a la postsinapsis y derivar de ella la plasticidad.

v0.22 muestra con dos estudios registrados que la energía de la respiración
no limita el ATP del modelo: puerta fija 210–230 kJ/mol, 0,31 %; puerta con
potenciales redox reales, +0,007 % ([RESPIRATION.md](RESPIRATION.md)). En v0.21
la sintasa reversible y sus controles separaron dos intervenciones de
cinética/energética: S-R = 0,328422 mM y F-G = 0,010263 mM a 10 s.
La recuperación Na/K sigue siendo parcial y el reposo deriva; no hay
homeostasis sostenida demostrada ni cierre termodinámico global. Desde v0.23
la prioridad es la neurona y la sinapsis (puntos 4 a 6 del orden de
continuación), con un modelo efectivo de ATP derivado del metabolismo
detallado. Resultados y límites en
[SYNTHASE_FACTORIZATION.md](SYNTHASE_FACTORIZATION.md).

**Inicial**: mecanismo ejecutable con pruebas en un dominio limitado.
**Parcial**: sólo existe una parte del apartado. **Pendiente**: sin implementación.
Ningún apartado equivale a una reproducción biológica completa.

El proyecto está en fase de prototipo científico, principalmente de bioenergética
y electrofisiología celular. La cadena metabolismo → ATP → bomba → gradientes →
voltaje ya se ejecuta y verifica. Sinapsis, microcircuitos y STDP existen como
experimentos limitados, todavía separados de esa cadena metabólica. No hay
regiones cerebrales funcionales, tareas cognitivas ni funciones de mente demostradas.
28 de los 47 apartados (60 %) tienen alguna implementación inicial o parcial.
Tras v0.22.0 la tabla pasó de 40 a 47 apartados; el porcentaje no es comparable
con el 65 % anterior.
Es una medida de cobertura; el porcentaje global de terminación no está definido.
Los apartados no tienen igual tamaño y muchos objetivos aún requieren definir y
contrastar modelos científicos. Ver [porcentajes y criterios](PROJECT_STATUS.md).


| # | Apartado | Estado | Evidencia actual / trabajo restante |
|---:|---|---|---|
| 1 | Constantes físicas | Inicial | SI y CODATA |
| 2 | Partículas subatómicas | Parcial | Propiedades efectivas; sin fuerzas nucleares |
| 3 | Electroestática | Inicial | Coulomb, signos y simetría |
| 4 | Dinámica de partículas | Inicial | Verlet, conservación y errores transaccionales |
| 5 | Mecánica cuántica | Parcial | Hidrógeno 1s/2s; falta solver multielectrónico |
| 6 | Orbitales y configuraciones | Parcial | Pauli/Hund y Slater s/p; faltan funciones espaciales generales |
| 7 | Elementos e isótopos | Parcial | Conteo isotópico y once referencias; falta estabilidad |
| 8 | Ionización y afinidad | Parcial | Primera ionización NIST; faltan afinidades y procesos dinámicos |
| 9 | Enlaces | Pendiente | Elegir HF/DFT o potenciales calibrados; validar energías y geometrías |
| 10 | Moléculas | Parcial | Composición y balance; sin formación dinámica de enlaces |
| 11 | Agua y electrolitos | Parcial | Nernst/GHK, trazador y flujos Na/K/Cl acoplados; falta solvente molecular |
| 12 | Aminoácidos | Parcial | Asp/Glu en transaminación finita; faltan otros aminoácidos, estructura y regulación |
| 13 | Proteínas y enzimas | Parcial | Actividad MDH/GOT/GPD y transportadores E·kcat; faltan estructura, unión, expresión y regulación |
| 14 | Lípidos | Pendiente | Composición y organización de membranas |
| 15 | Carbohidratos | Parcial | Glucosa y glucólisis agregada; faltan enzimas y otras rutas |
| 16 | ADN y ARN | Pendiente | Expresión y regulación |
| 17 | ATP y metabolismo | Parcial | Consumo, reciclaje y producción desde combustible/O2; faltan complejos y calibración |
| 18 | Membranas | Parcial | Voltaje, canales, gradientes y bomba acoplados; sin bicapa molecular |
| 19 | Orgánulos | Parcial | ATP/ADP/Pi, NAD, Q, intermediarios MAS/GPS y enzimas cinéticas; faltan estructura, complejos y calibración |
| 20 | Células biológicas | Parcial | Compartimentos iónicos fijos, ATP y diagnóstico de recuperación tras trenes; faltan homeostasis completa y volumen dinámico |
| 21 | Neuronas y glía | Parcial | Membrana HH; faltan morfología, tipos y glía |
| 22 | Canales iónicos | Parcial | Compuertas efectivas Na/K y canal de Ca2+ presináptico m² con GHK; faltan canales estocásticos y de Ca2+ dendríticos |
| 23 | Impulsos eléctricos | Inicial | Disparo, hiperpolarización y bloqueo de Na |
| 24 | Neurotransmisores | Parcial | Liberación dependiente de Ca2+ con sensor alostérico y sitios finitos; faltan síntesis, difusión y recaptación |
| 25 | Receptores | Parcial | AMPA (4 sitios) y NMDA con bloqueo por Mg2+ movidos por la liberación; faltan metabotrópicos y cascadas |
| 26 | Sinapsis | Parcial | Terminal presináptico unido a receptores postsinápticos (EPSC del MNTB); falta cerrar el bucle con la neurona postsináptica y la plasticidad |
| 27 | Neuroplasticidad | Parcial | STDP aislada; falta acoplarla al circuito |
| 28 | Microcircuitos | Inicial | HH con retardo, excitación e inhibición |
| 29 | Redes neuronales biológicas | Parcial | Motor pequeño; falta escalado y homeostasis |
| 30 | Regiones cerebrales | Pendiente | Corteza, hipocampo, ganglios basales y cerebelo con tareas |
| 31 | Sistemas cerebrales | Pendiente | Sistemas sensoriales, motores, regulación y sueño |
| 32 | Sensación, percepción y atención | Pendiente | Codificación, discriminación y selección |
| 33 | Memoria | Pendiente | Retención y recuperación medidas; STDP sola no basta |
| 34 | Aprendizaje | Parcial | Regla local aislada; faltan tareas y evidencia de mejora |
| 35 | Emoción y motivación | Pendiente | Hipótesis ligadas a homeostasis, valoración y conducta |
| 36 | Pensamiento, lenguaje y razonamiento | Pendiente | Representaciones, tareas y evaluación |
| 37 | Creencias y personalidad | Pendiente | Definir mecanismos y constructos contrastables |
| 38 | Identidad y metacognición | Pendiente | Seguimiento del estado propio e incertidumbre |
| 39 | Conducta autónoma y social | Pendiente | Entorno, acción, consecuencias y adaptación |
| 40 | Investigación de conciencia | Pendiente | Hipótesis y mediciones; no inferir experiencia por complejidad |
| 41 | Autoorganización y química prebiótica | Pendiente | Conjuntos autocatalíticos desde la química del motor; homoquiralidad |
| 42 | Termodinámica de no equilibrio | Parcial | Balance detallado local en sintasa y bomba basal; J·A ≥ 0 en sintasa, bomba, H/K externa y puerta respiratoria real (sólo directa); faltan producción de entropía global, relación de incertidumbre y teoría de redes de reacción |
| 43 | Protocélulas | Pendiente | Metabolismo, plantilla y membrana acoplados con división espontánea |
| 44 | Bioelectricidad tisular y morfogénesis | Pendiente | Tejido con uniones gap y dominios de Vmem |
| 45 | Neurodesarrollo | Pendiente | Gradientes de morfógenos, redes génicas de destino, guía axonal, ondas espontáneas y periodos críticos |
| 46 | Energética de la computación neural | Pendiente | Coste de codificar, de la plasticidad y de consolidar memoria |
| 47 | Medidas de integración y complejidad | Pendiente | Análogo de PCI, descomposición de información y criticalidad con sus nulos |

Fila abierta, sin número: **fenómenos emergentes no anticipados**. Cuando un
hallazgo del [registro](DISCOVERIES.md) llegue al nivel 4, se le asigna un
apartado propio.

## Orden de continuación

1. Energía, cinética y concentraciones: ionizaciones sucesivas, afinidades,
   reacciones reversibles y transporte con conservación.
2. Ampliar la bomba Na/K y su presupuesto de ATP con termodinámica, cinética,
   energía libre reversible, complejos respiratorios y transporte de otros metabolitos,
   ampliando las rutas efectivas de combustible y las condiciones de compartimentos.
   El gradiente protón-motriz y la ATP sintasa efectivos ya están conectados;
   ATP/ADP/Pi y protones de matriz/citosol ya están separados con ANT/PiC.
   NAD/NADH locales y MAS/GPS efectivos ya conectan el poder reductor citosólico
   con la respiración. Ocho pasos enzimáticos/de transporte e intermediarios
   finitos ya se integran opcionalmente. Faltan regulación, estructura de proteínas,
   Q compartida por todos los complejos y calibración cinética neuronal conjunta.
   MDH1/GPD1 tienen restricciones parciales de ensayos hepáticos; MDH2 tiene
   una opción de corazón porcino con pH, manteniendo el proxy antiguo como control.
   El perfil MAS no sostiene ATP en el control de 200 ms; falta contrastar
   MDH2 humana, demás etapas, abundancias, arranque y capacitancia antes de inferir
   función fisiológica. El diagnóstico causal está en [MDH2](MDH2_CALIBRATION.md).
   Ver [calibración parcial](ENZYME_CALIBRATION.md).
   GOT1/GOT2 tienen perfiles humanos parciales: faltan afinidades inversas GOT2,
   PLP y conciliación entre condiciones; el perfil conjunto aún queda bajo el
   umbral de ATP a 200 ms. La restricción inversa GOT2 mejora con un Km humano;
   al extender a 1 s aparece ATP hacia 383 ms. Ver
   [arranque y GOT2 inversa](GOT2_REVERSE_CALIBRATION.md).
3. Ampliar el acoplamiento de `coupled` con termodinámica, volumen y tampones,
   y conectar sus células al motor de circuitos. La conservación, positividad
   y convergencia de la primera versión ya se comprueban; HH fijo sigue como control.
4. **Fidelidad sináptica antes de la plasticidad** (en curso tras v0.27), en
   seis etapas con registro previo y validador propio cada una: espiga del
   cáliz con conductancias medidas, nanodominio y sensor de Kochubey,
   esquema AMPA original de Postlethwaite, NMDA de Erreger, espina de CA1 y
   bioquímica CaM→CaMKII/PP1/CaN. La plasticidad debe emerger de esa
   bioquímica, no de una regla impuesta: Graupner-Brunel queda solo como
   comparación, porque sus parámetros son ajustados. Prueba reservada: a
   calcio extracelular fisiológico los pares aislados no producen plasticidad
   en CA3–CA1 (Inglebert et al. 2020). Ver
   [diagnóstico y plan](research/FIDELIDAD_SINAPTICA.md) y
   [revisión](research/PLASTICIDAD_A_COGNICION.md).
5. Plasticidad corta, homeostasis, glía y compartimentos neuronales.
6. Tareas de circuitos antes de nombrar las capacidades memoria o atención.
7. En paralelo, sin depender de lo anterior: validadores de redes de reacción
   y termodinámica de no equilibrio (filas 41–42), y después protocélulas,
   bioelectricidad tisular y neurodesarrollo (filas 43–45). Ver
   [revisión](research/ORIGEN_Y_DESARROLLO.md).
8. Medidas de integración, complejidad y criticalidad con sus nulos antes de
   cualquier afirmación sobre conciencia (fila 47). Ver
   [revisión](research/CONCIENCIA_Y_EMERGENCIA.md) y
   [puentes causales](research/PUENTES_CAUSALES.md).

En paralelo, evaluar herramientas científicas existentes para estudios
moleculares localizados antes de desarrollar un solver propio. Disponer de
HH no completa enlaces, proteínas ni células.

## Contrato de las entregas

Documentar ecuaciones, unidades, datos, supuestos, interfaces y límites.
Comprobar referencias independientes y convergencia cuando corresponda.
Incluir controles de mecanismo, como bloquear sodio o desconectar sinapsis.
Publicar experimentos reproducibles y un commit por archivo modificado.
