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

El factor A = 6.6e6 se calibró para que una corrida típica del HRT N°2 llegue a fin de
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

## Limitaciones y siguiente paso

- **Calibración:** se basa en un solo dato, ~90 días a 1520 °F. Falta calibrar con los 18 ciclos del HRT N°2 y con registros DCS de piel y ΔP.
- **Piel:** se calcula con el flux promedio. Con un factor de flux pico, el coque permitido baja.
- **Fuego del horno:** sin acoplar la zona radiante, qz no aumenta a medida que el tubo se ensucia. Eso queda para la siguiente etapa.
- **Coque inicial:** no se modela la deposición alta de los primeros días (Sundaram y Froment, 1981), ni el efecto del DMDS.
