# Ajuste de k5 con cromatografías de planta (diciembre 2026)

La reacción 5 es C3H6 ⇌ C2H2 + CH4. El modelo heredado sobrestimaba el butadieno y el
acetileno y subestimaba el propileno. El propileno que se descompone por la reacción 5
genera acetileno, y el acetileno forma butadieno por la reacción 6.

## Método
- Se usaron 6 cromatografías del efluente de octubre de 2016, las corridas 1, 2, 4, 5, 6 y 7 del Anexo H:
  - En las corridas 1, 2 y 4 se midió el efluente común del HRT N°1 y el HRT N°3, así que se simularon ambos hornos y se mezclaron.
  - En las corridas 5, 6 y 7 se midió solo el HRT N°1.
- Cada serpentín se resolvió con el modelo actual, con su COT y su presión de salida de planta, con rugosidad 0.4 mm en el HRT N°1 y 0.05 mm en el HRT N°3.
- Se barrió un factor sobre k5 entre 0.1 y 1. También se probó bajar k6 (0.3 a 1); empeora el acetileno y se dejó k6 sin cambio.

## Resultado (promedio de las 6 corridas, %mol)

| | C2H2 | C3H6 | C4H6 | Error típico en menores | Error medio, 8 componentes |
|---|---|---|---|---|---|
| Planta | 0.15 | 0.62 | 0.30 | — | — |
| k5 del MATLAB (6.81e8) | 0.39 | 0.26 | 1.09 | ×2.4 | 1.71 puntos |
| k5 × 0.2 (1.36e8) | 0.25 | 0.94 | 0.58 | ×1.6 | 1.63 puntos |

"Error típico en menores" es el factor medio entre modelo y planta en C2H2, C3H6 y C4H6, en escala logarítmica.

El óptimo es plano entre 0.15 y 0.3. Se eligió 0.2 (`FACTOR_K5` en motor_reactor.py) porque equilibra los tres componentes.

## Efectos
- Caso por defecto (diseño): la conversión pasa de 66.8 % a 66.7 % y el etileno sube 2 %.
- Ciclo típico a COT 1520 °F: al haber más etileno hay más coque, y el ciclo bajaba de 90.4 a 88.5 días. Se recalibró A_COQUE de 6.6e6 a 6.45e6 para conservar ~90 días; el resultado es 90.8 días.

## Advertencias
- El ajuste va en contra de la literatura: Sundaram y Froment (1977) dan 9.814e8, más alto que el del código. El factor compensa otras simplificaciones del esquema molecular, por ejemplo la ausencia de reacciones de C4+ y el hecho de que la carga se calcula por mezcla. No debe leerse como una constante cinética "verdadera".
- Con 6 cromatografías, y 3 de ellas mezcla de dos hornos, el ajuste es indicativo. Conviene repetirlo con cromatografías nuevas de un solo horno.
- Para volver al valor del MATLAB, poner `FACTOR_K5 = 1.0`.

## Reajuste con k1 × 0.8 y forma de flux típica (diciembre 2026)

Tras ajustar k1 en modo acoplado (`FACTOR_K1 = 0.8`, ver ZONA_RADIANTE.md) y usar la forma de
flux típica del firebox, se repitió el barrido con las mismas 6 cromatografías. Factor total
sobre el k5 del MATLAB (k6 = 1 salvo indicación):

| k5 | k6 | C2H2 | C3H6 | C4H6 | Error típico en menores | Error medio, 8 componentes |
|---|---|---|---|---|---|---|
| Planta | | 0.15 | 0.62 | 0.30 | — | — |
| 0.05 | 1 | 0.11 | 1.77 | 0.32 | ×2.05 | 1.63 |
| 0.07 | 1 | 0.15 | 1.63 | 0.42 | ×1.75 | 1.61 |
| **0.10** | 1 | 0.19 | 1.45 | 0.55 | **×1.76** | **1.60** |
| 0.20 (anterior) | 1 | 0.28 | 1.02 | 0.87 | ×1.84 | 1.61 |
| 0.40 | 1 | 0.36 | 0.60 | 1.19 | ×1.94 | 1.63 |
| 0.10 | 0.5 | 0.31 | 1.45 | 0.43 | ×1.94 | 1.59 |
| 0.07 | 0.7 | 0.19 | 1.63 | 0.37 | ×1.83 | 1.61 |

Se eligió `FACTOR_K5 = 0.1`: el óptimo es plano entre 0.07 y 0.10 y 0.10 da el menor error
en los componentes mayores. Bajar k6 no mejora. El propileno queda alto (×2.4) con cualquier
k5 que no dispare el acetileno y el butadieno: su error viene de cómo se forma (reacciones 3-4
y carga calculada por mezcla), no de la 5. Ciclo típico a 1520 °F: 89.2 días (A_COQUE 6.15e6
sin cambio).
