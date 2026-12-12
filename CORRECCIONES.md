# Correcciones al modelo de pirólisis de etano (diciembre 2026)

Referencia: código MATLAB de la tesis (Anexo C.7), data sheet del HRT N°2 y
cromatografías de planta de sep–oct 2016. Detalle completo en el documento
"Validación del modelo de pirólisis de etano con datos de la tesis".

## Diferencias de migración MATLAB → Python corregidas

| # | Punto | Antes | Ahora |
|---|-------|-------|-------|
| 1 | Calor al gas | `Q = qz·d/de` (13 % menos calor) | `qz·π·d` sobre la superficie interna, como el MATLAB |
| 2 | Viscosidad y conductividad | Wilke usando solo la fila del agua, sin fracciones molares (µ ~20× alta) | Wilke / Mason-Saxena con fracciones molares (µ ≈ 3e-5 Pa·s a 1000 K) |
| 3 | Diámetro con coque | `(1 − 2e-3·δ_mm)·d` (estrechamiento ~9× menor) | `d − 2·δ` en área, velocidad, Re y fricción |
| 4 | hg (solo Tp) | λ del tubo y Pr con Cp molar | λ del gas y Cp másico |
| 5 | Composición de carga | Fija en el código | Editable (`composicion_carga`, fracciones másicas, se normaliza) |

## Errores heredados del MATLAB corregidos

| # | Punto | Antes | Ahora |
|---|-------|-------|-------|
| 6 | Constante de ∫Cp dT del acetileno | 7.395e5 | 1.9538e4 (valor de la integral a 298 K) |
| 7 | `sum_dydz` en dP/dz | Se calculaba antes de los balances (= 0) | Se calcula después: entra el término d(1/M)/dz |
| 8 | Pérdida en curvas | 0.8244 1/m sobre 0.803 m (2.1× la pérdida) | ξ/L_U = 0.3108/0.803 = 0.387 1/m |
| 9 | PM del agua | 18.15 | 18.015 |

## Otros cambios

- Valores por defecto = data sheet del HRT N°2 por serpentín (1184 °F, 44.85 psia,
  4471 lb/h, vapor 1788.5 lb/h, qz 22 500 BTU/h·ft²). Dan 1118 K a la salida.
- Si la presión cae por debajo de 0.3 bar, el modelo se detiene con un mensaje claro.
- La app permite editar la composición de la carga.

## Verificación

Con qz ajustado para igualar la temperatura de salida de planta:

| Caso | Dato | Antes | Ahora |
|------|------|-------|-------|
| Diseño HRT N°2 | P salida 198 kPa | Colapsa a 72 m | 188 kPa |
| Diseño HRT N°2 | Conversión 60 % | — | 67 % |
| 6 cromatografías | Error medio composición | 1.9 puntos %mol | 1.5 puntos %mol |

## Advertencias

- **Coque:** con el diámetro corregido, a carga de diseño el modelo predice bloqueo
  hidráulico a partir de unos 15–20 días. La versión anterior lo ocultaba al
  subestimar el estrechamiento. El modelo de coque (tasa constante, espesor promedio,
  precursor etano) es el siguiente punto a revisar.
- **Cinética sin cambios:** k1..k9 iguales al MATLAB.

## Propuesta aparte (NO aplicada): k5

Todas las versiones dan 3–5 veces más butadieno y 2–4 veces menos propileno que la
planta. Con k5 × 0.1 (C3H6 → C2H2 + CH4) el error en productos menores baja de 0.65
a 0.41 puntos %mol y el acetileno queda en el rango de planta. Sundaram-Froment (1977)
dan k5 = 9.814e8 (el código usa 6.81e8). Se propone un ajuste formal de k5 y k8 con
las cromatografías antes de cambiarlo.
