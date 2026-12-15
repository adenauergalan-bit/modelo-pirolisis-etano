# Modelo de coque y ciclo de corrida (diciembre 2026)

## Qué cambió respecto a la versión anterior

| Aspecto | Antes (tesis, Anexo F) | Ahora |
|---------|------------------------|-------|
| Precursor | Concentración de etano | Etileno (Yancheshmeh y Haghighi, 2013) |
| Cinética | k9 = 1.93e7·exp(−208.6 kJ/RT), sin calibrar | rc [kg/m²·h] = A·exp(−Ea/(R·Ts))·C_C2H4^n, con Ea = 224 kJ/mol y n = 1.34 |
| Temperatura de la cinética | Temperatura del gas | Temperatura de la superficie del coque, Ts = T + Q'/(hg·π·d_c) |
| Espesor | δ = rc·t/ρc con rc constante, promediado en todo el serpentín | δ(z) local, acumulado paso a paso con la tasa local de cada paso |
| Calor | qz·π·d_c (bajaba con el coque) | Q' = qz·π·d con el diámetro limpio: lo fija el fuego, no el coque |
| Piel del tubo | Resistencias globales | Local: película de gas, capa de coque y pared metálica |
| Fin de corrida | No se calculaba | Piel = 1324 K (1925 °F) o +5 psi en la presión de entrada |

## Ciclo de corrida (`ciclo.simular_ciclo`)

En cada paso de tiempo:

1. Se buscan qz y la presión de entrada que dan la COT objetivo y la presión de salida fija.
2. Se calcula rc(z) y se suma el espesor del paso.
3. Se revisan los criterios de fin de corrida. El día de fin se interpola entre pasos.

En la app de Streamlit corresponde al botón "Simular ciclo hasta decoking".

El modo de una sola corrida con "días de operación" acumula coque con qz y presión de
entrada fijos. Sirve para ver el efecto del coque, no la operación real.

## Calibración

El factor A = 6.6e6 (6.45e6 desde el ajuste de k5, ver AJUSTE_K5.md; 6.15e6 desde el ajuste de k1 con la forma de flux típica del firebox, ver ZONA_RADIANTE.md: 90.2 días) se calibró para que una corrida típica del HRT N°2 llegue a fin de
corrida en ~90 días con COT = 1520 °F. Condiciones de esa corrida:

- 12 103 lb/h de etano por horno (3026 lb/h por serpentín)
- Relación vapor/carga 0.32
- Carga a 854 °F
- Presión de salida 22.7 psia

Las condiciones vienen de la Tabla 5 de la tesis y el dato de 90 días es de planta.

| Caso (por serpentín) | Fin de corrida | Criterio | Coque máximo |
|----------------------|----------------|----------|--------------|
| Típico, COT 1480 °F | > 250 días | — | 7.6 mm a 250 días |
| Típico, COT 1520 °F | 90.6 días | Piel | 6.4 mm |
| Típico, COT 1550 °F | 39.7 días | Piel | 4.9 mm |
| Típico, vapor/carga 0.45, COT 1520 °F | 102 días | Piel | 6.5 mm |
| Diseño (4471 lb/h, vapor/carga 0.40, 1184 °F), COT 1520 °F | 125 días | Piel | 5.9 mm |

La piel sube unos 20 K por mm de coque. La tesis da 18 a 41 K/mm, así que el valor cae dentro del rango.

## Validación de la caída de presión con las corridas de planta

Se simularon las 17 hojas "Corrida" del libro de la tesis: HRT N°1 y HRT N°3, entre 3 y 92
días de operación. Para cada hoja se usaron su carga, vapor, temperatura de entrada,
composición, COT y presión de salida. El coque se acumuló desde el día 0 hasta el día de la
corrida, manteniendo esas condiciones. Se excluyeron:

- las dos hojas del día 3, tomadas en el arranque, cuando el HRT N°3 entraba en servicio;
- la Corrida 5 del HRT N°3, que no tiene presión de entrada.

### Error absoluto medio de la caída de presión [psi]

| | Corridas | MATLAB (tesis) | Python, tubo liso | Python con rugosidad |
|---|---|---|---|---|
| HRT N°1 | 8 | 6.2 | 7.0 | 3.7 (0.4 mm; 3.2 con 0.5 mm) |
| HRT N°3 | 6 | 4.8 | 3.2 | 3.0 (0.05 mm) |

Resultados:

- **MATLAB:** acierta al final de la corrida (días 81 a 92) porque predice 16 a 36 mm de coque uniforme, es decir, 30 a 67 % del diámetro. Ese espesor no es físico: la piel superaría el límite mucho antes, y la hoja de la Corrida 1 anota que al supervisor le pareció muy alta la capa de coque. En las corridas tempranas (días 5 a 14) el MATLAB subestima la caída de presión en ~6 psi.
- **Planta:** la relación entre la caída de presión medida y la del tubo limpio casi no cambia entre el día 5 y el día 92. En el HRT N°1 es ~1.5 a los días 9-14 y 1.3-1.65 a los días 81-85. Esto indica que el coque aporta poca caída de presión durante la corrida, lo que concuerda con el modelo de coque fino (+2 a 3 psi en 90 días).
- **Diferencia entre hornos:** las tomas de presión están justo a la entrada y a la salida de cada coil, así que la diferencia está en el coil mismo. Se modela como rugosidad absoluta de los tubos (`rugosidad_mm`), con fricción de Colebrook-White en los tramos rectos.
  - HRT N°3: ≈ 0.05 mm, que es acero comercial nuevo.
  - HRT N°1: ≈ 0.4 mm (rango 0.3-0.5). Concuerda con que los coils tienen tubos de distintas edades, porque solo se reemplazan los dañados.
  - `rugosidad_mm` acepta un valor por tubo recto (lista de 10), para cuando se sepa qué tubos son nuevos y cuáles viejos.
  - Con rugosidad 0 se usa la correlación original de tubo liso. Colebrook con rugosidad casi nula da ~2 % menos fricción.
- **Ciclo:** la fricción no cambia la duración del ciclo. Con la carga típica da 90.4 a 91.0 días entre tubo liso y la fricción del HRT N°1.
- **Criterio de +5 psi:** en planta la caída de presión sube más de 5 psi en los primeros días (por ejemplo, HRT N°1 del día 3 al día 9), y aun así los hornos siguieron hasta ~90 días. Por eso este criterio no parece ser el que termina la corrida real; el que manda es la piel.

Los datos por corrida y los scripts quedan fuera del repositorio, porque son datos de planta.

## Limitaciones y siguiente paso

- **Calibración:** la duración del ciclo se basa en un solo dato, ~90 días a 1520 °F. La caída de presión ya está contrastada con 14 corridas, pero falta confirmar con registros DCS de temperatura de piel y fechas de decoking.
- **Tomas de presión:** están a la entrada y a la salida de cada coil, y no hay medición de flujo por coil.
- **Piel:** se calcula con el flux promedio. Con un factor de flux pico, el coque permitido baja.
- **Fuego del horno:** sin acoplar la zona radiante, qz no aumenta a medida que el tubo se ensucia. Eso queda para la siguiente etapa.
- **Coque inicial:** no se modela la deposición alta de los primeros días (Sundaram y Froment, 1981), ni el efecto del DMDS.

## Política de operación: COT constante o conversión constante

`simular_ciclo(..., politica="COT")` (por defecto) sostiene la COT con el fuego y la
conversión resulta. Con `politica="conversion"` el fuego se ajusta en cada paso para
sostener la conversión de etano (`conversion_obj_pct`, o la del día 0 a la COT dada si
se deja en `None`) y la COT resulta. Es la política de Plehiers, Reyniers y Froment,
IECR 29 (1990) 636, donde la conversión se fija en 63,4 % y la COT baja unos 3 °C a lo
largo de la corrida. Con carga fresca fija y conversión constante la carga combinada
queda fija desde el día 0.

Caso base de la app (4471 lb/h, vapor 1788,5 lb/h, COT 1520 °F, paso 6 días):

| Política | Conversión | COT | Fin de corrida |
|---|---|---|---|
| COT constante | 55,4 → 51,9 % | 1520 °F | 124 días (piel) |
| Conversión constante | 55,4 % | 1520 → 1530 °F | 101 días (piel) |

En este modelo la COT **sube** con conversión constante, al contrario del artículo:
aquí, a COT fija, la conversión baja con el coque (más presión), mientras que en el
artículo sube. Queda pendiente revisar por qué antes de usarlo para decidir.
