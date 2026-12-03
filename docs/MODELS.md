# Modelos e interfaces: referencias y extensión v0.11.0

Los modelos de referencia siguientes se conservan. La nueva extensión
`coupled` integra conjuntamente membrana, flujos iónicos y consumo de ATP;
sus ecuaciones, cinética ilustrativa y límites están en
[COUPLED_MEMBRANE.md](COUPLED_MEMBRANE.md).
La extensión opcional de [reciclaje de ATP](ATP_REGENERATION.md) añade
adenilatoquinasa reversible y AMP, conservando los controles anteriores.
La [producción desde combustible](FUEL_METABOLISM.md) agrega rutas glucolíticas
y respiratorias efectivas, cofactores y un tampón finito al mismo integrador.

## Escalas y procedencia

Estos módulos no constituyen una derivación de neuronas desde dinámica atómica.
El experimento de gradientes ilustrativos a 37 °C y el experimento HH de
calamar a 6,3 °C están separados; no se mezclan sin validación.

## Átomos

`screening::slater` estima Z efectivo = Z - S para las ocupaciones s/p
soportadas. Otros electrones del grupo contribuyen 0,35 (0,30 para 1s); la
capa anterior, 0,85; capas más internas, 1; capas exteriores, 0.
El carbono del artículo original sirve de referencia: 5,70 para 1s y 3,25
para 2s/2p. No se calculan energías de ionización con esta aproximación.

`catalog` almacena primeras ionizaciones de once átomos neutros de la tabla
NIST de junio de 2024. Los valores tienen cuatro decimales, sin incertidumbres.
Son entradas de fase gaseosa, no predicciones ni energías de hidratación.

Fuentes consultadas el 2026-11-30:

- Slater (1930): https://doi.org/10.1103/PhysRev.36.57
- NIST: https://www.nist.gov/system/files/documents/2024/06/25/NIST_periodictable_June24_iupac.pdf
- Ampliación futura: https://physics.nist.gov/asd

## Química

`Species` conserva conteos por (Z, neutrones) y carga entera. Electrones =
suma(Z * cantidad) - carga. Se rechazan valores inválidos y desbordamientos.
El electrón libre tiene carga -1 y cero núcleos. Se pueden declarar especies
con igual composición y nombres distintos; no se resuelve isomería ni enlaces.

`Reaction::new` exige balance de cada isótopo y carga. `fire` aplica eventos
enteros prescritos y revierte el inventario completo en caso de error.
Balancear no determina espontaneidad, energía o velocidad. El ejemplo
2 H2 + O2 -> 2 H2O demuestra contabilidad, no síntesis molecular simulada.

## Electrolitos

Concentraciones en mol/m³ (equivalentes numéricamente a mM), temperatura en K y
voltaje interior menos exterior. `IonGradient` puede heredar la carga de
`AtomicState`. Nernst: E = k_B*T/(z*e) * ln(c_exterior/c_interior), aproximando
actividades por concentraciones.

GHK calcula el voltaje de corriente total nula bajo campo constante para iones
monovalentes. Su numerador suma P*c_exterior para cationes y P*c_interior para
aniones; el denominador invierte esas concentraciones. Se rechazan divalentes.
No se calcula flujo temporal ni agotamiento de concentraciones.

`TracerExchange` es intercambio de trazador neutro entre volúmenes fijos:
dN_i/dt = L*(N_o/V_o - N_i/V_i), L en m³/s. La solución exponencial exacta
conserva cantidad total. No se usa para iones contra un campo eléctrico.

Fuentes:

- Hille: https://www.ncbi.nlm.nih.gov/books/NBK28117/
- Goldman (1943): https://pmc.ncbi.nlm.nih.gov/articles/PMC2142582/

## Membrana excitable

`HodgkinHuxley` integra V,m,h,n mediante RK4 para un compartimento.
C*dV/dt = I_inyectada - I_Na - I_K - I_fuga. Conductancias Na y K proporcionales
a m³h y n⁴. Inyección positiva despolariza; corriente iónica positiva es saliente.

La interfaz usa s, V, A/m², S/m² y F/m². Parámetros por defecto:
C=0,01; gNa=1200; gK=360; gL=3; ENa=0,050; EK=-0,077; EL=-0,0543.
Las tasas son de calamar a 6,3 °C. Conductancias y EL siguen la referencia
NEURON; ENa/EK se fijan aquí como entradas del experimento.

Pasos <=10 microsegundos, compuertas en [0,1], singularidades removibles
tratadas por límite. No se recortan estados para ocultar fallos. Actualización
transaccional. No hay morfología, metabolismo ni gradientes dinámicos.

Fuentes:

- Hodgkin–Huxley (1952): https://doi.org/10.1113/jphysiol.1952.sp004764
- Referencia NEURON, revisión consultada:
  https://github.com/neuronsimulator/nrn/blob/8202fe7e9db706d39780d0abb3531c929a325cb7/src/nrnoc/hh.mod

## Sinapsis y circuitos

`ExponentialSynapse` suma conductancia por evento y decae exponencialmente.
Corriente saliente = g*(V-E_rev), normalizada por área para HH. No representa
cantidades de receptores o vesículas. El signo depende del voltaje y E_rev.

`Circuit` detecta cruces ascendentes por 0 V al final del paso y programa
llegadas un número entero positivo de pasos después. Incertidumbre de detección
del orden de un paso; no permite retardo cero.

Orden: entregar eventos, calcular corrientes con voltajes iniciales, integrar
membranas, decaer conductancias y programar nuevos eventos. Las corrientes
sinápticas se mantienen durante el paso: el acoplamiento es de primer orden
aunque cada membrana use RK4. Se comprueba convergencia de tiempos de disparo.
La actualización completa es transaccional. Se clona estado; el motor es para
circuitos pequeños, no está optimizado para millones de neuronas.

Fuentes:

- NEURON ExpSyn: https://github.com/neuronsimulator/nrn/blob/master/src/nrnoc/expsyn.mod
- Neuronal Dynamics 3.1: https://neuronaldynamics.epfl.ch/online/Ch3.S1.html

## Plasticidad

`PairStdp` usa trazas exponenciales. Un disparo postsináptico suma
A_plus*traza_pre; una llegada presináptica resta A_minus*traza_post.
Cuenta todos los pares previos y limita pesos. Tiempos estrictamente crecientes;
eventos simultáneos se entregan juntos y no producen pares de retardo cero.

En la demostración, tau=20 ms, A_plus=0,05 S/m² y A_minus=0,06 S/m² son
parámetros ilustrativos, no un ajuste biológico. No se simulan NMDA, calcio
ni consolidación. STDP se prueba aislada, sin modificar automáticamente Circuit.

Fuentes:

- Bi–Poo (1998): https://pmc.ncbi.nlm.nih.gov/articles/PMC6793365/
- Neuronal Dynamics 19.3: https://neuronaldynamics.epfl.ch/online/Ch19.S3.html

## Validación cruzada

`reference/validate_multiscale.py` consume CSV de Rust, recalcula Nernst y
corrientes e integra corrientes por trapecios para contrastar carga capacitiva.
Comprueba pico, hiperpolarización, causalidad del circuito, controles y STDP.
Estas comprobaciones no sustituyen registros experimentales ni demuestran
funciones mentales.


## Quimiosmosis mitocondrial efectiva

La extensión v0.8.0 añade `mitochondria` y
`CoupledNeuron::new_with_mitochondria`. La respiración transfiere H+ a una reserva
intermembrana finita, carga un capacitor interno y establece una diferencia de
concentración. La ATP sintasa retorna H+ y genera ATP para el inventario que
alimenta la bomba Na/K. Fuga y frenado por gradiente permiten controles de
inhibición y desacoplamiento. Los rendimientos oxidativos fijos se desactivan
obligatoriamente en este modo para evitar contar ATP dos veces.

La integración conjunta tiene 16 variables. Las cargas energéticas son efectivas
constantes; no hay termodinámica reversible global ni transporte ANT/PiC explícito.
Metabolitos y ATP comparten un pool de matriz/citosol por intercambio ideal.
Ver ecuaciones, fuente primaria, parámetros, balances y límites en
[MITOCHONDRIA.md](MITOCHONDRIA.md). El validador Python verifica los dos capacitores,
ambos tampones y conservación de materia en siete experimentos reproducibles.


## Transporte mitocondrial de nucleótidos y fosfato

Desde v0.9.0 `mitochondrial_transport` y `new_with_transport` separan ATP/ADP/Pi,
agua y H+ de matriz y citosol. ANT intercambia ATP4-/ADP3- de forma reversible,
con una carga neta por ciclo. PiC importa fosfato con protones de forma
eléctricamente neutra, usando la convención contable HPO4(2-).
La ATP sintasa usa ADP/Pi matriciales, la bomba ATP citosólico y la adenilatoquinasa
permanece citosólica. El integrador conjunto pasa a 18 variables; los modos
anteriores conservan sus parámetros y controles.

Hay tres reservas finitas de protones y dos capacitores; protones transportados
y carga transferida se contabilizan por separado. Los siete experimentos nuevos
incluyen bloqueo de ANT/PiC y transporte inverso. Las afinidades de transporte
no reemplazan la termodinámica global ni la calibración experimental pendiente.
Ver ecuaciones, procedencia y límites en
[MITOCHONDRIAL_TRANSPORT.md](MITOCHONDRIAL_TRANSPORT.md).


## Lanzaderas redox entre citosol y matriz

Desde v0.10.0 `redox_shuttles` y `new_with_shuttles` separan los inventarios
NAD/NADH citosólicos y matriciales. MAS reversible mueve equivalentes reductores
con coste de un H+IMS/carga por ciclo; GPS directa reduce una reserva finita
Q/QH2 que entra en respiración con bombeo efectivo de 6 H+ por par de electrones.
Las moléculas de NAD no cruzan la membrana. Se mantienen ATP sintasa, ANT/PiC,
bomba y membrana conectadas en RK4 con 21 variables y balances de masa/carga.

Los ciclos están agregados, sin intermediarios finitos o enzimas individuales,
sin regulación por Ca2+ ni termodinámica global completa. Los modos anteriores
siguen disponibles como controles. Ocho experimentos y doce pruebas nuevas se
detallan en [REDOX_SHUTTLES.md](REDOX_SHUTTLES.md), con fuentes y parámetros.


## Intermediarios y reacciones enzimáticas de lanzaderas

Desde v0.11.0 `shuttle_enzymes` y `new_with_enzymes` integran doce pools de
intermediarios y ocho reacciones reversibles separadas: MDH1/2, GOT1/2, GPD1/2,
OGC y AGC. Cada proteína tiene cantidad activa y turnover; las capacidades
agregadas MAS/GPS se desactivan para evitar contabilización doble. Los cambios
locales de NAD, Q, protones y carga dependen de cada reacción, con almacenamiento
transitorio de material en los intermediarios. RK4 integra 29 variables.

Trece pruebas nuevas y nueve experimentos comprueban química exacta, inhibición,
reservas, conservación y convergencia, con verificación independiente desde CSV.
Las cinéticas son sintéticas: no se simulan estructura, unión, expresión ni
regulación de proteínas. Ver [SHUTTLE_ENZYMES.md](SHUTTLE_ENZYMES.md).

## Perfil parcial de ensayos v0.12.0

El modo opcional introduce cinética ordenada MDH1/GPD1 con datos humanos
de hígado; MDH2 inversa es un proxy. Los demás pasos mantienen parámetros
sintéticos. Las comprobaciones de ensayo no validan fisiología neuronal:
el control MAS pierde suministro de ATP con este perfil, GPS sí lo sostiene.
Ver [procedencia, ecuaciones y límites](ENZYME_CALIBRATION.md).

## Ampliación opcional de MDH2 v0.13.0

El proxy MDH1 del perfil v0.12 sigue como control. Una nueva opción incorpora
parámetros de MDH mitocondrial porcina y pH; once intervenciones separan el flujo
de MAS del coste de cargar la membrana mitocondrial. Ver
[MDH2_CALIBRATION.md](MDH2_CALIBRATION.md), incluidas discrepancias de equilibrio
y límites de la extrapolación a la neurona.

## Perfiles parciales de GOT1/GOT2 v0.14.0

La opción `with_human_got` incorpora restricciones de ensayos humanos y un cierre
reversible explícito; GOT2 inversa sigue parcialmente inferida. El perfil conjunto
no sostiene ATP en el control de referencia de 200 ms. Fuentes, no identificación,
discrepancias entre ensayos y doce controles están en
[GOT_CALIBRATION.md](GOT_CALIBRATION.md).

## Ampliación GOT2 inversa y horizonte temporal v0.15.0

El resultado anterior se refiere al control de 200 ms. Una restricción humana
de Km inverso a OAA finito y controles hasta 1 s permiten distinguir arranque
y flujo: el perfil produce ATP después de esa ventana corta, hacia 383 ms.
Capacidad inversa y afinidad por OAA aún no quedan identificadas. Ver
[GOT2_REVERSE_CALIBRATION.md](GOT2_REVERSE_CALIBRATION.md).

## Actividad repetida y recuperación v0.16.0

`activity` añade un tren finito de pulsos en pasos enteros, recuperación respecto
a reposo emparejado y trabajo electroquímico 3Na/2K con signo de voltaje explícito.
No cambia las cinéticas existentes ni fuerza homeostasis. Doce trayectorias de 2 s
con controles de combustible, oxígeno, ATP y bomba, y un segundo paso temporal,
se describen en [REPEATED_ACTIVITY.md](REPEATED_ACTIVITY.md).

## Na/K reversible y clausura basal v0.17.0

`pump_thermodynamics` calcula afinidad ATP/ADP/Pi/H y trabajo electrogénico,
permite inversión con inventarios firmados y calibra flujos basales condicionados.
Los parámetros y estados iniciales siguen siendo hipótesis parcialmente
restringidas, no una neurona validada. Ver [BASAL_PUMP.md](BASAL_PUMP.md).

## Borde de O2/glucosa y clausura de cloruro v0.18.0

`substrate_supply` añade J = G (C_borde - C_celda) para glucosa y O2, con
G = D_eff A / L derivado de difusividades a 25 °C escaladas a 279,45 K, distancia
soma-capilar y tortuosidad extracelular. Dos extensiones firmadas se integran
en RK4 y se suman a las reservas de combustible; no hay reinicios ni exportación
de productos. `calibrate_basal_with(..., ChlorideClosure::Intracellular)` equilibra
Cl bajando Cl_i en vez de elevar Cl_o y preserva la electroneutralidad extracelular.
Resultados, fuentes y límites en [SUBSTRATE_SUPPLY.md](SUBSTRATE_SUPPLY.md).

## Vía citosol–IMS H/K v0.19.0

`outer_membrane` es una reducción ambipolar de dos vías pasivas:
L_j=G_j logmean(c_c,j,c_i,j), X_j=ln(c_c,j/c_i,j),
J_H=L_H L_K/(L_H+L_K)(X_H-X_K)=-J_K. G en m³/s, J en mol/s;
RT J_H(X_H-X_K)>=0. phi se elimina por corriente cero del subsistema H/K,
no representa un potencial externo completo con transporte de metabolitos.

La extensión e añade H total al IMS y K al citosol, retirando los mismos de
citosol e IMS respectivamente. Matriz y carga del capacitor interno excluyen
e. RK4 actualiza los 32 componentes conjuntamente, sin imponer pH o reiniciar
reservas. K_IMS inicial es explícito y está presente en todos los controles.
La opción ausente o totalmente bloqueada conserva los modos anteriores.

`transferred_H` ahora denota el cambio neto de H del IMS; el transporte interno
se obtiene restando `outer_H`. `transfer_charge` conserva su semántica anterior.
Ver derivación, fuentes, parámetros condicionales y límites de cierre en
[OUTER_MEMBRANE.md](OUTER_MEMBRANE.md).

## Sintasa reversible con potencial matricial v0.20.0

`synthase_thermodynamics::ReversibleSynthase`, seleccionable en
`Mitochondria.reversible_synthase` (None por defecto = carga fija legacy),
calcula A = ΔG_h + n F pmf con ATP/ADP/Pi/agua/H de la matriz y la misma G0
condicional de la bomba, y aplica J = V (σ(L) s - σ(-L) p)/(1 + s + p), con
J+/J- = exp(A/RT). La extensión de la sintasa es firmada sólo en ese modo y
requiere transporte matricial explícito. Derivación, ley rígida descartada,
resultados y límites en [SYNTHASE.md](SYNTHASE.md).


## Controles constitutivos de sintasa v0.21.0

`synthase_kinetics::SynthaseKinetics` distingue MassAction (0, cálculo v0.20
conservado), ProtonSaturatedBalance (1, saturación H con afinidad/DB conservados),
LegacyPrefactorAffinityGate (2, sólo síntesis con prefactor legacy y puerta A
real) y LegacyFixedDiagnostic (3, puerta fija 50 kJ/mol auditada como control
inconsistente). El campo `Mitochondria.synthase_kinetics` vale 0 por defecto;
None sigue legacy. Los modos nuevos requieren `reversible_synthase = Some`.

`CoupledNeuron::with_synthase_kinetics` cambia únicamente la ley conservando
estado, tiempo, referencias y extensiones firmadas. El control directo G
se rechaza si dt*Lambda >0,05 en cualquier etapa RK4; Lambda es una cota de
relajación local de sintasa, no del Jacobiano completo. No modifica flujos
ni adapta parámetros. No se añaden estados integrados ni dependencias.
El runner `--factorization` interviene tras 50 ms R comunes y compara las
cuatro leyes a ambos pasos. Derivación, límites y resultados en
[SYNTHASE_FACTORIZATION.md](SYNTHASE_FACTORIZATION.md).

## Respiración con potenciales redox reales v0.22.0

`respiration_thermodynamics::RespiratoryPotentials`, seleccionable en
`Mitochondria.respiratory_potentials` (None por defecto = puertas fijas de
220/140 kJ/mol), sustituye la puerta de NADH -> O2 por la afinidad real
A = -[ΔG°' + RT ln Q] - 10 F pmf con [NAD+]/[NADH] matriciales, H+ matricial
respecto a pH 7, agua y actividad de O2 por la ley de Henry; con
`real_quinol_gate` aplica lo mismo al quinol de la lanzadera GPS (6 F pmf,
sin H+ neto). Potenciales de Thauer et al. 1977; FADH2 conserva 140 kJ/mol.
La puerta sigue siendo sólo directa y la cinética no cambia. Requiere
transporte matricial explícito y lanzaderas redox; si no, se rechaza.
Ecuaciones, fuentes, estudios A y B y límites en [RESPIRATION.md](RESPIRATION.md).

## Terminal presináptico y liberación dependiente de Ca2+ v0.23.0

`presynaptic::PresynapticTerminal` integra con RK4, desde el voltaje de la
neurona: compuerta m² del canal de Ca2+ (Borst y Sakmann 1998), corriente GHK
de un canal, nanodominio estacionario lineal con tampones móviles
(λ = √(D/Σ kon·Blibre)), Ca2+ residual con tampón rápido y extrusión lineal, y
sensor alostérico de cinco sitios (Lou et al. 2005) sobre sitios de liberación
finitos que se rellenan al estado 0. `HodgkinHuxley::with_temperature` escala
las tasas de compuerta con Q10 = 3 (por defecto, idéntico a 6,3 °C).
Ecuaciones, fuentes, estudios C y D y límites en [PRESYNAPTIC.md](PRESYNAPTIC.md).

## Canales estocásticos y cáliz P14 v0.24.0

`TerminalParameters.stochastic_seed` (None por defecto, idéntico a v0.23)
convierte cada canal del grupo en una cadena C0–C1–O con tasas 2α/β y α/2β,
muestreada con `SplitMix64`; el recuento de abiertos se mantiene durante cada
paso RK4. `TerminalParameters::calyx_p14_study_e` (antes `calyx_p14`, nombre
cambiado en v0.26.1) reúne valores de Nakamura et al. 2015 con las desviaciones
declaradas en [PRESYNAPTIC.md](PRESYNAPTIC.md) y queda congelado para
reproducir el estudio E. Para experimentos nuevos, v0.26.1 añade
`TerminalParameters::calyx_p14_corrected` (16 canales en rejilla de 20 nm,
sensor a 15 nm y permeabilidad que da −0,35 pA en el máximo de ICa, calculada
con `voltage_at_peak_current` y `permeability_for_peak_current`) y
`add_egta_10mm_calyx_p14` (0,27 mM de ATP con 10 mM de EGTA).
En v0.27, `calyx_p14_corrected_for_spike` calcula por sí mismo V* y la
permeabilidad a partir de la espiga que mueve el terminal, para no pasar a
mano un valor equivocado; `reference()` documenta que su temperatura es la del
HH de calamar (6,3 °C).

## Geometría del grupo de canales v0.25.0

`TerminalParameters.cluster_distances_m` (None por defecto, idéntico a v0.24)
da una distancia por canal del grupo; el Ca2+ en el sensor es la superposición
lineal de los núcleos de tampón en exceso de cada canal abierto (o m² en campo
medio). `grid_distances_m` genera las distancias de una rejilla con el sensor
fuera de una fila. Resultados y límites en [PRESYNAPTIC.md](PRESYNAPTIC.md).

## Receptores postsinápticos del soma del MNTB v0.27.0

`postsynaptic` integra por RK4 la ocupación determinista de los receptores de
una densidad postsináptica. AMPA usa el esquema de cuatro sitios con unión
independiente (C0–C4, O1–O4 con subconductancias 0,1/0,4/0,7/1,0, D1–D4) y las
tasas de Postlethwaite et al. 2007 a 25 °C (tabla 1 de Kufel y Wojcik 2018).
NMDA usa C0–C1–C2–O con C2↔D y las tasas a 34 °C de Bartol et al. 2015;
`NmdaRates::at_celsius` las lleva a otra temperatura con un Q10 declarado. El
bloqueo por Mg2+ es instantáneo (Jahr y Stevens 1990). El glutamato de la
hendidura es A·e^(−ωt) (Kufel y Wojcik 2018; Clements 1992 como sensibilidad).
`convolve_release` suma la respuesta cuántica de sitios independientes sobre
los incrementos de liberación por paso; `decay_tau_80_20` ajusta una
exponencial entre el 80 % y el 20 % del pico; `CalciumShell` es una capa
submembrana con parámetros de hipótesis. La temperatura de trabajo es explícita
(`POSTSYNAPTIC_TEMPERATURE_K`, 25 °C) y no hereda la del HH de calamar.

## Canales del terminal del cáliz (etapa 1 de fidelidad, en curso)

`calyx` contiene los esquemas de Markov ajustados por Yang et al. 2014 a
corrientes de parches del cáliz de ratón (P16–19, ~22 °C):
- Na⁺ de cinco estados, C1–C2–C3–O–I (figura suplementaria 6);
- Kv3 y Kv1 de seis estados, C0…C4–O (tabla 1).

Las tasas son a·e^(bV) en unidades SI. La tabla 1 de Sierksma y Borst 2021
intercambia las etiquetas de las tasas O→I e I→O del Na⁺; usamos la
asignación de Yang y del código de esos autores. Todas las cadenas carecen
de ciclos, así que el estado estacionario sale del balance detallado.
`at_celsius` escala todas las tasas con un Q10, que es una hipótesis
declarada porque Yang no lo midió.

El esquema de Na⁺ es rígido en reposo: C2→C1 vale ≈ 2,3·10⁷ s⁻¹ a −80 mV, y un
RK4 explícito necesita pasos muy por debajo de 0,1 µs.

## Terminal de dos compartimentos (estudio K, etapa 1)

`two_compartment` une dos compartimentos mediante R_ax = 4·R_a·(L/2)/(π·d²):
- **heminodo H:** cilindro de 2,16 µm de diámetro con Na⁺ de Yang 2014,
  INaP y Kv1;
- **cáliz C:** 16,7 pF menos C_H, con Kv3 y Ca²⁺ de Borst y Sakmann 1998.

**Compuertas de K⁺ (`KGate`).** Son de primer orden.
- x∞ es la curva G(V) medida en célula entera de rata P13–15 (Nakamura y
  Takahashi 2007). En el Kv3 se usa n∞ = B^(1/3), de modo que n³ es la
  Boltzmann medida.
- τ(V) toma la forma de Wang 1998 (ModelDB 3454), desplazada para que su
  punto medio coincida con el de x∞. Se escala para reproducir la subida
  10–90 % medida a 26 °C (0,5 ms a +40 mV en el Kv3; 2,0 ms a 0 mV en el Kv1).
  La escala es exacta, porque la subida es proporcional a τ.
- El paso a 22 °C usa un Q10, que es una hipótesis.

**Densidades.** Salen de simular el propio protocolo de pinza: fijación ideal
de C, heminodo libre, y se resta la respuesta pasiva como en P/N. Así, la
resistencia axial limita la INa que puede llegar a la pipeta.

**Fuga.** Hay una fuga específica por faradio, igual en H y en C, que da
1/191 MΩ de conductancia de entrada vista desde C.

## Sensor de Kochubey (etapa 2 de fidelidad)

`SensorParameters::kochubey_2009_p12_15` es el modelo de cinco sitios de
Kochubey et al. 2009 para P12–15: kon = 1,15·10⁸ M⁻¹s⁻¹, koff = 7900 s⁻¹,
b = 0,26 y fusión γ = 6960 s⁻¹ solo desde el estado con los cinco sitios
ocupados.

El campo `fusion_full_s` añade esa fusión al esquema alostérico; para el
sensor de Lou vale 0, así que los estudios anteriores no cambian. Es el valor
original de γ, no el de la tabla S2 de Nakamura (U-2026-018).

