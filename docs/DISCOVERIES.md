# Registro de descubrimientos del Programa Ultron

Registro permanente y sólo de adición. Las entradas no se borran ni se
reescriben: si un hallazgo cae, se añade una línea que lo explica y cambia su
nivel. Incluye resultados negativos, predicciones refutadas y anomalías que
resultaron ser errores, porque también enseñan.

Todo lo aquí registrado es un resultado **del modelo**. Que sea cierto en la
naturaleza exige el nivel 7.

## Escalera de evidencia

| Nivel | Nombre | Criterio para alcanzarlo |
|---:|---|---|
| 0 | Observación | Registrada con commit, configuración y semilla; la repetición determinista coincide byte a byte o dentro de la tolerancia documentada |
| 1 | Anomalía | Difiere de una expectativa o modelo nulo fijado antes; se registra antes de intentar explicarla |
| 2 | Reproducida | Aparece en ejecuciones independientes (≥ 20 semillas si hay azar; en dinámica determinista, en las variaciones de estado inicial registradas) con su tamaño de efecto |
| 3 | Robusta | Supera las ocho comprobaciones de artefactos (abajo); se mapea la región de parámetros donde existe |
| 4 | Explicada | Un modelo reducido la reproduce; intervenir el mecanismo propuesto la elimina como se predijo; alternativas descartadas |
| 5 | Replicada | Una implementación independiente (validador Python escrito desde la especificación, u otro código) la reproduce cuantitativamente |
| 6 | Candidata a contribución original | Búsqueda documentada de antecedentes sin equivalente; una predicción nueva prerregistrada y confirmada; revisión experta externa. Se formula como novedad del modelo |
| 7 | Corroborada en la naturaleza | Una predicción del modelo se confirma en datos físicos o biológicos no usados para ajustarlo |

## Ocho comprobaciones de artefactos (nivel 3)

1. Paso de integración a la mitad: orden de convergencia observado cercano al
   teórico.
2. Precisión numérica distinta (f32 frente a f64, o mayor precisión).
3. Al menos dos integradores de tipo distinto.
4. Invariancia frente a semillas y orden de reducciones; repetición determinista.
5. Cambio de condiciones de contorno y tamaño del sistema.
6. Sensibilidad global de parámetros; región de existencia.
7. Auditorías de conservación (energía, masa, carga, probabilidad).
8. Reproducción por el validador independiente dentro de la tolerancia declarada.

## Protocolo ante un fenómeno potencialmente nuevo

1. Registrarlo aquí como observación o anomalía, sin interpretarlo.
2. Descartar errores de programación, integración, precisión y parámetros
   (comprobaciones 1–8).
3. Buscar antecedentes en la literatura: bases (Web of Science o Scopus,
   PubMed, arXiv, bioRxiv), sinónimos, grupos adimensionales equivalentes y
   citas hacia atrás y hacia delante. Anotar consultas y fechas.
4. Formular hipótesis sobre su origen.
5. Diseñar experimentos independientes y prerregistrarlos.
6. Controles, sensibilidad y estabilidad.
7. Condiciones necesarias para que aparezca y desaparezca.
8. Implicaciones físicas, químicas, biológicas o cognitivas, separando hecho
   de especulación.
9. Documentar ecuaciones, datos, resultados y límites, con código para
   reproducirlo.
10. Ampliar la hoja de ruta si abre una línea nueva.

## Formato de entrada

```
### U-AAAA-NNN  Título breve
Tipo: observación | anomalía | hipótesis original | fenómeno reproducido |
      resultado negativo | predicción refutada | artefacto descartado
Nivel: 0–7            Versión y commit: …        Fecha: …
Qué se vio: …
Antecedentes conocidos: … (o «búsqueda pendiente»)
Comprobaciones superadas: …
Siguiente paso: …
Historial: fecha — cambio de nivel y motivo
```

## Entradas

### U-2026-001  El O2 de la célula cerrada se agota en unos 2 s
Tipo: resultado negativo · Nivel: 2 · Versión: v0.18.0
Qué se vio: sin borde de aporte, el O2 intracelular se agota dentro de la
ventana de 2 s y el ATP cae (de 1,15 a 0,83 mM en el escenario de
referencia).
Antecedentes conocidos: esperado por balance de masas; no es novedad.
Consecuencia: se añadió el borde opcional de O2 y glucosa
([SUBSTRATE_SUPPLY.md](SUBSTRATE_SUPPLY.md)).

### U-2026-002  Con aporte de O2 el ATP no se sostiene a 10 s
Tipo: resultado negativo · Nivel: 2 · Versión: v0.18.0
Qué se vio: el estudio registrado no apoya ATP sostenido; el límite propuesto
(análisis exploratorio, no registrado) era el compartimento intermembrana
cerrado a protones y la saturación redox citosólica. Antecedentes: limitación propia del modelo, no novedad.
Consecuencia: vía H/K citosol–IMS en v0.19
([OUTER_MEMBRANE.md](OUTER_MEMBRANE.md)).

### U-2026-003  La sintasa de carga fija gira contra su afinidad real
Tipo: artefacto descartado · Nivel: 4 · Versión: v0.20.0
Qué se vio: con la química del ATP de la bomba, la sintasa legacy sintetizaba
contra su afinidad en 17–94 % de las muestras según G0. Era una inconsistencia
termodinámica del modelo, no un fenómeno. Consecuencia: sintasa reversible
([SYNTHASE.md](SYNTHASE.md)).

### U-2026-004  El ATP no depende de la energía de la puerta respiratoria
Tipo: predicción refutada · Nivel: 2 (explicación en nivel 1) · Versión: v0.22.0
Qué se vio: mover la puerta fija de 210 a 230 kJ/mol cambia el ATP a 10 s un
0,31 %; la predicción registrada esperaba dependencia. Con potenciales redox
reales, +0,007 %. Reproducido en Windows y Linux (diferencia ≤ 3e-15) y a
medio paso. Hipótesis de mecanismo (no probada): el ATP sigue al aporte de
NADH matricial; el flujo respiratorio cambia sólo +0,29 %.
Antecedentes conocidos: la limitación de la respiración por el aporte de
sustrato, frente al control por ADP y pmf, está estudiada en mitocondrias
aisladas; búsqueda específica pendiente. Faltan las comprobaciones de
precisión, integrador y sensibilidad global para el nivel 3. No es
candidata a novedad. Ver [RESPIRATION.md](RESPIRATION.md).

### U-2026-005  El ATP a 10 s no es estacionario
Tipo: observación · Nivel: 2 · Versión: v0.22.0
Qué se vio: en todos los brazos el ATP alcanza ≈ 1,89 mM hacia 1,66 s y luego
deriva -0,0255 mM/s a 10 s, con glucólisis casi detenida. Siguiente paso:
explicar la deriva antes de usar endpoints a 10 s como estados del sistema.

### U-2026-006  La puerta real del quinol no se pudo evaluar
Tipo: resultado negativo · Nivel: 0 · Versión: v0.22.0
Qué se vio: en el fixture usado la lanzadera glicerol-fosfato no lleva flujo,
así que la puerta real del quinol nunca actuó (B3 vacío). Siguiente paso:
un fixture con flujo GPS.

### U-2026-007  Con la neurona a 6,3 °C cada espiga agota el terminal
Tipo: predicción refutada · Nivel: 3 (explicación en nivel 3) · Versión: v0.23.0
Qué se vio: estudio C, Q1 ≈ 0,90–1,00 en todos los brazos; pendiente 0,17 y
PPR 0,007. Reproducido por reintegración independiente y a medio paso.
Explicación: la espiga del calamar (1,48 ms, +40 mV) abre casi todos los
canales ≈ 1 ms y satura el sensor; comprimirla en el tiempo (exploración) o
subir la temperatura de la neurona lo elimina. Antecedentes: inconsistencia
conocida de mezclar cinéticas de temperaturas distintas; no es novedad.
Ver [PRESYNAPTIC.md](PRESYNAPTIC.md).

### U-2026-008  Las firmas de la liberación aparecen sólo en una ventana de temperatura
Tipo: fenómeno reproducido · Nivel: 2 · Versión: v0.23.0
Qué se vio: estudio D (24 °C) reproduce cooperatividad (3,47), prueba
BAPTA/EGTA y facilitación por Ca2+ residual. El revisor y una repetición propia
muestran que C1 falla a 20 °C (2,81) y que la neurona deja de disparar hacia
30 °C. La pendiente refleja la cooperatividad no saturada del sensor de Lou.
Antecedentes: las tres firmas están bien documentadas experimentalmente; lo
que se registra es que este modelo sólo las reproduce en un rango estrecho.
Siguiente paso: tampón endógeno rápido, canales estocásticos y una neurona con
conductancias corregidas por temperatura antes de subir de nivel.

### U-2026-009  EGTA bloquea el 69 % con acoplamiento a 20 nm
Tipo: anomalía · Nivel: 1 · Versión: v0.23.0
Qué se vio: en D, 10 mM de EGTA deja el 31 % de la liberación con canales a
20 nm, cuando el criterio experimental de nanodominio es que EGTA apenas
afecte (Eggermann et al. 2012). Mitad del efecto viene de suprimir el Ca2+
residual durante la espiga y mitad de acortar λ, porque el nanodominio sólo
tiene ATP como tampón móvil. Hipótesis: falta tampón endógeno rápido y el
residual de ≈ 1 µM tras una espiga es excesivo. Siguiente paso: probarlo con
registro propio.
Historial: 2026-12-02 — reevaluada. En el cáliz a P14, 10 mM de EGTA inhiben
la liberación un 56 % (Nakamura et al. 2015), así que el 69 % de v0.23 no era
tan anómalo como se supuso; el criterio de «EGTA apenas afecta» viene de otras
sinapsis. Con parámetros del cáliz (estudio E) la inhibición baja a 20 %: ahora
el modelo se queda corto. Sigue en nivel 1.

### U-2026-010  Con parámetros del cáliz el EGTA inhibe 20 % en vez de 56 %
Tipo: predicción refutada · Nivel: 2 · Versión: v0.24.0
Qué se vio: estudio E, inhibición 0,20 (IC 0,19–0,22) frente al 56 % medido
por Nakamura et al. 2015; liberación ≈ 0,50 por espiga y pendiente 2,33.
Reproducido con 200 semillas y reintegración independiente de 3 por brazo.
Explicaciones suficientes no separadas: geometría equidistante del grupo,
saturación del sensor (en parte por un error de transcripción de la corriente)
y ATP del brazo con EGTA. Siguiente paso: registro nuevo con el conjunto
corregido y la geometría del racimo, cambiando un factor cada vez.

### U-2026-011  Los canales estocásticos reducen la liberación media
Tipo: observación · Nivel: 2 · Versión: v0.24.0
Qué se vio: con 18 canales y el sensor cerca de la saturación, la media sobre
semillas libera 0,88 veces lo que el campo medio. Se esperaba lo contrario por
la desigualdad de Jensen con un sensor convexo; con saturación el sensor es
cóncavo en la región relevante. Antecedentes: comportamiento esperable de
funciones saturantes; no es novedad. Depende del régimen.

### U-2026-012  La geometría del grupo domina el efecto del EGTA
Tipo: fenómeno reproducido · Nivel: 2 · Versión: v0.25.0
Qué se vio: estudio F, un factor cada vez desde E: repartir los canales en una
rejilla sube la inhibición por EGTA de 0,20 a 0,64 (2000 semillas); la corriente
corregida y el ATP suman 0,07 cada uno. Antecedentes: es lo esperado por la
física del nanodominio y es la conclusión de Nakamura et al. 2015; no es
novedad. Limitación: la rejilla usada mezcla dos modelos de Nakamura.

### U-2026-013  Dos implementaciones independientes discrepan con geometría y EGTA
Tipo: anomalía · Nivel: 1 · Versión: v0.25.0
Qué se vio: la simulación del revisor y la de Ultron coinciden en los brazos
base y geométrico sin EGTA, pero dan 0,50 frente a 0,64 de inhibición con
geometría y EGTA. Siguiente paso: auditar ambas especificaciones (λ, tampones
por brazo, estado inicial) antes de usar esos valores.
Historial: 2026-12-02 — resuelta, pasa a nivel 4 (explicada). No es un error
de programación: la simulación del revisor fija el Ca2+ residual del botón en
reposo y Ultron lo deja subir (≈ 1,4 µM en el pico con 30 canales hipotéticos
en un botón de 300 nm). Fijándolo en Ultron, la inhibición con geometría baja
de 0,639 a 0,496 (2000 semillas) frente a 0,499 del revisor, y Q1 de control
de 0,024 a 0,0172 frente a 0,0178. Con geometría dispersa el residual aporta
≈ 30 % de la liberación de control y el EGTA lo suprime. Consecuencia: el
efecto del EGTA depende de parámetros hipotéticos del botón; el estudio G lo acota.

### U-2026-014  Conclusión retirada: el sensor no es la pieza que falta
Tipo: resultado negativo · Nivel: 2 · Versión: v0.25.0
Qué se vio: tras F propuse que el sensor de Kochubey 2009 corregiría la escasa
liberación. Sus parámetros (tabla S2 de Nakamura) dan menos afinidad y una
fusión máxima más lenta que el de Lou; en exploraciones del revisor no aumenta
la liberación. Se deja registrado para no repetir la idea.

### U-2026-015  Con la geometría estocástica de Nakamura el efecto del EGTA es compatible con el medido
Tipo: fenómeno reproducido · Nivel: 3 · Versión: v0.26.0
Qué se vio: estudio G, 16 canales estocásticos en rejilla de 20–25 nm, sensor a
15 nm: inhibición por EGTA 0,65 (0,58 con el residual fijado) frente a
0,56 ± 0,05 medido, con 2000 semillas, reintegración independiente y estable en
todos los estratos de canales abiertos. Antecedentes: es la conclusión del
propio modelo de Nakamura et al. 2015 con otra implementación; no es novedad.
Limitación: la posición del sensor se eligió tras exploraciones y la ventana
es ancha; la probabilidad de liberación (0,03) sigue baja frente al cáliz.

### U-2026-016  El control de paso con 200 semillas confunde ruido de muestreo con falta de convergencia
Tipo: anomalía explicada · Nivel: 4 · Versión: v0.27.0
Qué se vio: estudio H, τ de la EPSC 0,627 ms a 1 µs y 0,661 ms a 0,5 µs (5,5 %),
y la liberación media se reduce a la mitad. Causa: la liberación por semilla
tiene cola pesada (mediana 0,002, máximo 0,41) y con otro dt la misma semilla da
otra secuencia aleatoria. Con 2000 semillas: 0,6216 frente a 0,6156 ms; en campo
medio determinista, 0,007 %. No es un fallo del integrador. Consecuencia: los
controles de paso en modo estocástico necesitan muchas más semillas o una
comparación determinista.

### U-2026-017  La τ rápida de la EPSC del MNTB es compatible con la medida, en sentido débil
Tipo: fenómeno reproducido · Nivel: 2 · Versión: v0.27.0
Qué se vio: estudio I, 2000 semillas nuevas, τ 0,623 ms frente a 0,75 ± 0,09 ms
(Postlethwaite et al. 2007, 25 °C), 1,4 DE por debajo y dentro de la ventana
registrada. Antecedentes: el modelo de receptores procede de la misma fuente,
y la τ evocada la fija sobre todo la asincronía de la liberación (τ cuántica
0,47 ms), que depende de una espiga HH no medida. No es novedad. Limitación: la
amplitud es unas 15 veces menor que la medida.

### U-2026-018  La tasa de fusión de la tabla S2 de Nakamura es 10 veces menor que la original; U-2026-014 se apoyó en ella
Tipo: error documental en una fuente secundaria · Nivel: 2 · Versión: posterior a v0.27.0
Qué se vio: la tabla S2 de Nakamura et al. 2015 cita a Kochubey et al. 2009 para
el sensor y da una fusión de 0,696 ms⁻¹. El original da γ = 6960 s⁻¹
(6,96 ms⁻¹) para los dos grupos de edad (pie de la Fig. 6, leído en el texto
completo). No sabemos qué valor usó su simulación: puede ser solo una errata
de la tabla. Prueba independiente, exploratoria y sin registro previo
(`reference/explore_sensor_gamma.py`, RK4 con error de paso de 10⁻¹⁴): los
tres sensores reciben el mismo Ca²⁺ local, un pulso gaussiano (forma
supuesta) con el pico y el semiancho medidos por Kochubey (35,1 µM, 320 µs).
Probabilidad de fusión:

| Sensor | Probabilidad de fusión |
|---|---|
| Lou 2005 | 0,115 |
| Kochubey con γ original | 0,159 |
| Kochubey con la cifra impresa | 0,104 |

Interpretación:
- La conclusión de U-2026-014 («el sensor de Kochubey no aumenta la
  liberación») se explica por la cifra impresa. Con el valor original aumenta
  la liberación un 38 % para el mismo Ca²⁺.
- Ningún sensor explica el hueco de v0.27 (0,02–0,03 frente a 0,19 medido). Con
  el Ca²⁺ medido en el sensor, incluso el de Lou da 0,12. El déficit está sobre
  todo en el Ca²⁺ que llega al sensor, no en el sensor.

Antecedentes: que el sensor de Kochubey reproduzca una liberación cercana a la
medida con su propio Ca²⁺ es casi circular, porque se ajustó a esas medidas.
No es novedad. Consecuencia: la etapa 2 usará γ = 6960 s⁻¹ y medirá el Ca²⁺ en
el sensor frente a 35 µM como prueba intermedia registrada.
Precisión añadida el mismo día: el Ca²⁺ «local» de 35,1 µM y 320 µs no es una
medida directa. Kochubey lo calculó hacia atrás desde la liberación medida,
con su propio sensor ya ajustado (texto de la Fig. 6C). Por tanto, la cifra de
0,159 es consistencia interna, no una prueba, y los 35 µM solo son una diana
para el Ca²⁺ en el sensor cuando se usa con ese mismo sensor.

### U-2026-019  Un terminal hecho solo con cinéticas y corrientes medidas da un PA del cáliz 3,8 veces más ancho que el medido
Tipo: resultado negativo con diagnóstico parcial · Nivel: 2 · Versión: posterior a v0.27.0
Qué se vio: estudio J, registrado (d71f68e). Semiancho de 725 µs frente a
191 ± 8 µs, amplitud de 102 frente a 126 mV y dV/dt de 526 frente a 1108 V/s
(rata P12–14, temperatura ambiente). La ICa con PA impuesto sí reproduce la de
Borst y Sakmann 1998. El resultado es determinista y estable con el paso; un
validador Python independiente lo reproduce con diferencias de ≤ 10⁻⁷.

Diagnóstico exploratorio ([CALYX_SPIKE.md](CALYX_SPIKE.md)):
- el Kv3 de Yang 2014 activa ≥ 25 mV más despolarizado que el Kv3 de célula
  entera de rata P13–15 (V½ −2,9 mV) y 2,3 veces más despacio;
- la INa de célula entera usada para calibrar probablemente está subestimada.

Corregir las tres cosas a la vez, a modo de atribución y no de ajuste, deja el
semiancho en 312–334 µs, así que queda una parte estructural (un compartimento
único, preparación y especie distintas).

Antecedentes: que el esquema de Yang necesite conductancias muy grandes para
generar un PA ya se ve en su propia célula modelo (3500 nS de Kv3 en 6 pF,
ajustados a mano). La discrepancia entre fuentes es conocida en sustancia; no
es novedad. Consecuencia: la espiga generada no se usa en la etapa 2 hasta que
un estudio nuevo la valide.

### U-2026-020  Con un PA medido impuesto, el Ca²⁺ en el sensor tiene pico suficiente pero dura unas 4 veces menos de lo que exige la liberación medida
Tipo: resultado negativo con diagnóstico parcial · Nivel: 2 · Versión: posterior a v0.27.0
Qué se vio: estudio L, registrado (16269b1). Al terminal de v0.26/v0.27 se le
impuso la forma del PA de rata P12–14 y se usó el sensor de Kochubey con su γ
original. Resultados:
- Pv de 0,025 frente a 0,19 ± 0,02 (`not_supported`);
- Ca²⁺ local equivalente de 48 µM y 101 µs frente a 35 µM y 320 µs
  (`not_supported`);
- en el sensor, el Ca²⁺ medio llega a 49 µM con un semiancho de 79 µs.

El resultado es estable con el paso (0,009 %) y lo reproduce un validador
Python independiente con un error de 4·10⁻¹⁵, así que no es un error numérico.
La forma lineal del PA alarga el transitorio a 131 µs y da una Pv de 0,031.

Interpretación ([IMPOSED_AP_RELEASE.md](IMPOSED_AP_RELEASE.md)): el déficit
de v0.27 se desplaza del pico a la duración. Hipótesis, sin comprobar:
1. los 320 µs de Kochubey son una propiedad de la población (sitios con
   distinto acoplamiento y asincronía), no de un único sitio a 15 nm;
2. la desactivación del canal m² es demasiado rápida o le falta una cola;
3. la plantilla simétrica subestima la repolarización.

Antecedentes: que un sitio aislado en un nanodominio vea un Ca²⁺ más breve que
el «Ca²⁺ efectivo» de un ajuste de población es esperable en sustancia (Meinrenken
et al. 2002 ya modelaron una población de distancias). No es novedad.
Consecuencia: el siguiente estudio de la etapa 2 probará la hipótesis 1 con
una distribución de distancias independiente antes de tocar ninguna cinética.

### U-2026-021  Con dos compartimentos y K⁺ de rata en célula entera, el PA del cáliz sale igual de ancho que con un compartimento
Tipo: resultado negativo con diagnóstico parcial · Nivel: 2 · Versión: posterior a v0.27.0
Qué se vio: estudio K, registrado (1e54c73). El modelo separa heminodo (Na⁺,
INaP, Kv1) y cáliz (Kv3, Ca²⁺). Las curvas de activación de K⁺ son las de
rata P13–15, y las densidades salen de simular la propia pinza.

| Medida | Modelo | Medida | Decisión |
|---|---|---|---|
| Semiancho | 719 µs | 191 µs | `not_supported` |
| Amplitud | 91 mV | 126 mV | `not_supported` |
| dV/dt máxima | 661 V/s | 1108 V/s | `same_order` |

Ninguna de las 8 geometrías alcanzables entra en la ventana. El estudio J
dio 725 µs con otra estructura y otras cinéticas. El paso mitad cambia
≤ 3·10⁻⁹ y el validador Python independiente coincide, así que no es un
error numérico.

Diagnóstico exploratorio ([TWO_COMPARTMENT_SPIKE.md](TWO_COMPARTMENT_SPIKE.md)):
- **Kv3:** escalado a la subida de 0,5 ms medida en célula entera, tiene
  τ(+10 mV, 22 °C) = 0,78 ms y apenas se activa durante el PA.
- **Na⁺:** la densidad que da 12,2 nA en la pipeta lleva el heminodo solo a
  +17 mV.

Corregir ambos a la vez (τ/4 y Na⁺ ×4), como atribución, deja 334 µs.

Además, el brazo con la INa de Berret (4,2 nA) da un «PA» más rápido que es
un artefacto: el pulso de 19 nA forma la espiga. La dV/dt depende mucho del
protocolo de estímulo (624–1064 V/s).

Antecedentes: que las cinéticas y corrientes de célula entera de terminales
grandes estén limitadas por la resistencia en serie y la mala fijación
espacial ya lo advierten sus autores (Leão 2005; Nakamura y Takahashi 2007).
No es novedad. Lo nuevo aquí es mostrar que dos modelos con estructura
distinta coinciden en el mismo semiancho cuando heredan esos datos.
Consecuencia: el siguiente estudio de la etapa 1 deberá modelar la
resistencia en serie de los registros de calibración. Mientras tanto, la
etapa 2 sigue con el PA impuesto.

## v0.28 — Reproducción de M y N y diagnóstico de Kv1

El CI 47718581061 completa los 18 trabajos. M reproduce sus salidas entre
implementaciones; sus hipótesis M2 y M3 no están apoyadas: Ca equivalente
33,376 µM y liberación por sitio de 1,46664 % (IC 95 % 1,39289–1,54183 %).
El ajuste equivalente alcanza el límite de subida, por lo que no debe
interpretarse como identificación única de una forma de calcio.

N pasa reproducción Rust/Python y refinamiento temporal, pero el ideal
original no reproduce K al 1 %: 730,872 frente a 719,092 µs (1,63825 %).
Sus conclusiones N1–N4 siguen sin verificar. El seguimiento registrado
e058a21 comparte la escala temporal de Kv1 de K y obtiene 719,085 µs
en ambos lenguajes: error de 0,00088 % frente a K, con el límite intacto.
No se ajusta la escala al ancho; procede del protocolo analítico de K.

Es un diagnóstico de consistencia entre protocolos del modelo, no una
validación de la cinética biológica. Se conservan los resultados originales
y se necesita un nuevo estudio con calibraciones experimentalmente
comparables. Evidencia, cifras y límites en [AUDIT_V028.md](AUDIT_V028.md).

### U-2026-022  En la población de zonas activas, solo la asincronía alarga la liberación; no aporta el Ca²⁺ que falta
Tipo: resultado negativo con hallazgo de reconstrucción · Nivel: 2 · Versión: v0.28.0
Qué se vio: estudio M, registrado (19de8d9) y verificado por un validador
independiente ([SPATIAL_RELEASE.md](SPATIAL_RELEASE.md)). El modelo tiene
2000 zonas por brazo, con la geometría de Nakamura 2015 y el PA medido
impuesto.

- **Geometría:** número de canales, PCD, disposición, distancias de
  Meinrenken y solapamiento cambian la Pv (0,0065–0,0254), pero no la
  duración. El Ca²⁺ de cada sensor dura ≈ 79 µs y el semiancho de la tasa
  poblacional queda en 168–208 µs.
- **Asincronía:** solo un desfase entre zonas (σ = 100 µs, hipotético) lleva
  el semiancho de r(t) a 374 µs y el FWHM del Ca²⁺ equivalente de Kochubey a
  375 µs, ambos en las ventanas medidas. Pero la amplitud equivalente cae a
  12,9 µM, frente a 35 µM.
- **Indicador de dosis:** A·FWHM vale 4,3 µM·ms en `full` y 4,8 µM·ms con
  asincronía, frente a 11,2 µM·ms en la referencia.

Lectura:
1. En el modelo, el FWHM equivalente lo fija la asincronía de la población,
   no la duración del Ca²⁺ en un sensor. Por tanto, los 320 µs de Kochubey no
   restringen por sí solos la cinética local.
2. El déficit es de cantidad de Ca²⁺ por PA (≈ 2,5 veces), no de forma
   temporal.
3. La subida del ajuste queda en su límite (69 µs) y R² = 0,91, así que la
   forma equivalente no está identificada de forma única.

Antecedentes:
- La reconstrucción de Kochubey supone un Ca²⁺ común a todos los sitios. No
  he comprobado en la literatura si ya se ha cuantificado cómo la
  asincronía entre zonas distorsiona esa inversión; queda como búsqueda
  pendiente.
- Lo propio de este resultado es mostrar en un mismo modelo que la duración
  equivalente se puede reproducir pero la dosis no.
- Estado: fenómeno del modelo, no un descubrimiento biológico. Para
  contrastarlo hace falta una medida independiente de la asincronía de
  llegada del PA entre zonas activas.

### U-2026-023  La resistencia en serie alarga la subida aparente del Kv3 en el modelo de dos compartimentos
Tipo: resultado contrario a la predicción · Nivel: 1 · Versión: v0.28.0
Qué se vio: estudio N ([SERIES_RESISTANCE.md](SERIES_RESISTANCE.md)).

- **Predicción:** se había predicho, a partir de la literatura y de una
  simulación exploratoria de un compartimento con el Kv3 de Yang 2014, que la
  Rs residual acorta la subida aparente de una corriente de K⁺ sostenida, de
  modo que el Kv3 verdadero sería más lento.
- **Resultado:** con el Kv3 del estudio K (τ con la forma de Wang 1998
  escalada), ocurre lo contrario. A Rs_res 2,1 MΩ y κ fijo, la subida
  aparente a +40 mV pasa de 500 a 644 µs. Al recalibrar, κ3 cambia solo un
  0,96×.
- **Causa probable:** la caída I·Rs deja la membrana cerca de +12 mV, donde
  esa τ es unas 3 veces mayor.

Lectura: la dirección del sesgo de la Rs depende de la dependencia de τ con
el voltaje, que no está medida en el cáliz. Corregir la Rs no puede, por sí
solo, acelerar el Kv3 del modelo. Estado: comportamiento del modelo,
reproducido en Rust y en Python. No es un hallazgo biológico.

### U-2026-024  Dos protocolos de calibración del Kv1 que deberían ser equivalentes cambian el semiancho un 1,6 %
Tipo: defecto de registro · Nivel: 1 · Versión: v0.28.0
Qué se vio: estudio N. El brazo `ideal` reproduce P_Na, P_Kv3 y κ3 de K
(≤ 3·10⁻⁵).

- **κ1:** sale 1,252 en lugar de 1,159, porque N mide la subida de 2 ms en la
  corriente registrada en el cáliz, con el heminodo detrás de R_ax. K la
  calcula con la compuerta a voltaje fijo.
- **Semiancho:** 731 µs frente a 719 µs (1,64 %), por encima del 1 %
  registrado, así que N1–N4 quedan `unverified`.
- **Seguimiento:** el de e058a21, registrado después de este diagnóstico,
  confirma que igualar κ1 devuelve 719,085 µs.

Lectura: en este terminal, el semiancho es sensible a cómo se define la
«subida» del Kv1 (dónde se mide y frente a qué referencia). Además, en
`rs_high` la subida del Kv1 salta de forma discontinua con κ1. Los futuros
registros deben fijar la definición operativa de cada dato cinético, junto
con el lugar del registro.
