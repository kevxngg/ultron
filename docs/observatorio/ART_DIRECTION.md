# Material visual del observatorio

La referencia proporcionada por el usuario orienta el color azul/cian,
la transparencia y las ramificaciones orgánicas. La imagen de la película
no se distribuye en el repositorio. El atlas es una ilustración original
generada con la herramienta integrada image_gen, no una micrografía ni una
salida del simulador. Sus cuatro cuadrantes representan oxígeno, agua,
neurona y sinapsis; sus detalles no sirven para medir estructuras biológicas.

Dirección del prompt: un atlas 2×2, sin texto ni bordes, fondo azul muy oscuro,
material volumétrico translúcido y filamentos cian; nube de densidad electrónica
sin órbitas planetarias; agua angular H–O–H; soma irregular con núcleo,
mitocondrias y dendritas ramificadas; terminal sináptico con vesículas,
hendidura y receptores. Evitar diagramas de alambre y bolas de plástico.

Archivo: `ultron-organic-atlas.png`. El renderizador WebGL muestrea su material
en partículas con posiciones tridimensionales y profundidad ilustrativa.
La nube electrónica gira, las envolventes de agua vibran, los frentes de luz
avanzan por las ramificaciones y las vesículas móviles liberan partículas en
la hendidura. Las posiciones se actualizan en cada fotograma: no se desplaza
únicamente una imagen plana. El arrastre y las flechas cambian la perspectiva.
El movimiento no tiene escala temporal biológica. La profundidad se aproxima
para la ilustración; no es una reconstrucción morfológica medida ni un
motor cuántico o de dinámica molecular.

Las curvas inferiores sí son datos de Rust del estudio M, CI 47713109120,
muestreados cada 10 µs. La imagen no altera sus valores ni sus conclusiones.

## Comprobaciones de interfaz

Chromium: cuatro escenas sin errores JavaScript, pausa, teclado, selector
de condición y tiempo, ancho móvil de 390 px sin desbordamiento horizontal.
Con movimiento reducido el canvas permanece idéntico entre capturas y se
pueden cambiar las escenas. La animación se detiene al ocultarse la pestaña
o salir del área visible. Sin WebGL se identifica una imagen fija como
alternativa, sin prometer animación. No se añade una dependencia de ejecución.

La vista previa GIF se captura del propio canvas y se reduce a 48 fotogramas
de 640×398 con paleta de 64 colores para limitar la descarga del README.
El visor conserva el atlas de mayor resolución.

Para ampliar el observatorio: añadir sólo mecanismos existentes, identificar
su representación ilustrativa y enlazar por separado datos, unidades,
procedencia y límites. La consulta de la última Release de GitHub actualiza
el rótulo de versión; no incorpora automáticamente nuevos mecanismos.
