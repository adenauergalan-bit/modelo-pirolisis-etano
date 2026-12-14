# Reciclo de etano y costo del gas combustible

## Reciclo (`reciclo.py`)

El etano no convertido se separa aguas abajo y vuelve al horno. Con conversión por paso
X y recuperación r (fracción del etano no convertido que vuelve):

| Magnitud | Expresión | X = 60 %, r = 1 | X = 55 %, r = 1 |
|---|---|---|---|
| Carga combinada / fresca | 1 / (1 − r(1 − X)) | 1,67 | 1,82 |
| Pasos promedio por molécula | 1 / (1 − r(1 − X)) | 1,7 | 1,8 |
| Pasos para convertir el 99,9 % | ln(0,001) / ln(r(1 − X)) | 7,5 | 8,7 |
| Pasos para convertir el 99,9999 % | ln(10⁻⁶) / ln(r(1 − X)) | 15 | 17 |

La estimación de 7 a 16 ciclos de la tesis corresponde a los pasos para convertir
prácticamente todo el etano fresco, no al promedio.

El modelo del reactor resuelve un paso con la carga **combinada** (la del DCS).
`ciclo.simular_ciclo` tiene dos modos:

- `etano_fresco_lb_h=None` (defecto): carga combinada fija. El etano fresco equivalente
  y el reciclo se calculan en cada paso.
- `etano_fresco_lb_h` dado (por serpentín): carga fresca fija. La carga combinada se
  ajusta a la conversión (el día 0 se itera; después se extrapola la conversión de los
  dos pasos anteriores). La relación vapor/HC se mantiene. Si la conversión baja, el
  reciclo crece, sube el ΔP y el ciclo se acorta.

Se supone que el etileno de la carga combinada llega con el reciclo, así que el etileno
neto es la salida menos la entrada. El rendimiento global (etileno neto / etano fresco)
lo fija la selectividad, no la conversión por paso.

## Gas combustible (`gas_combustible.py`)

**Eficiencia de la cámara radiante.** Balance de energía de la cámara por mol de gas:
PCI + calor sensible del aire = calor a los tubos + entalpía de los humos a la
temperatura de puente (tope de la cámara) + pérdida por paredes. La combustión es
completa y el exceso de aire se obtiene del O2 medido en humos (base húmeda o seca).
Cp de gases: Smith-Van Ness-Abbott, tabla C.1.

Comprobación con la hoja de diseño KTI por celda (gas 97,4 % CH4, 15 % de exceso de
aire, humos a 2080 °F, aire a 86 °F, humedad del aire 2 % mol, pérdida por paredes 1,5 %):

| | Modelo | KTI |
|---|---|---|
| Eficiencia de la cámara | 40,3 % | 40,2 % |
| O2 en humos (húmedo) | 2,46 % | 2,5 % |
| H2O / CO2 / N2 en humos | 18,2 / 8,3 / 70,3 % | 17,7 / 8,3 / 70,7 % |
| PCI del gas | 20 986 BTU/lb | 21 087 BTU/lb |

Con esos supuestos, bajar el O2 de 2,5 % a 1,5 % sube la eficiencia de 40,2 % a 43,0 %
(≈ 6,6 % menos gas).

**Línea base y desglose.** Para cada día de la corrida, con Q el calor absorbido por los
serpentines (del modelo), P el etileno neto y R el etano reciclado:

```
gas quemado            = Q / η(O2 real)
línea base             = [Q0 / (η_opt0 · P0)] · P         (día 0, tubos limpios, O2 óptimo)
exceso de O2           = Q/η(O2 real) − Q/η(O2 óptimo)
coque (eficiencia)     = Q/η_opt(t) − Q/η_opt0            gancho: T de puente por día
menor conversión       = (Q − Q0·P/P0) / η_opt0           más calor por t de etileno (reciclo)
separación del reciclo = e_sep · (R − R0·P/P0)            gancho: energía de torres
otras                  = lo que no explican las anteriores (0 con la línea base interna)
```

En el modelo actual la conversión baja durante la corrida porque el coque sube la
presión (misma COT, más presión, menos conversión). Ese efecto del coque aparece en
"menor conversión".

## Ganchos para el acople con la zona radiante

- `costo_ciclo(..., linea_base_MMBtu_t=...)`: consumo teórico optimizado [MMBtu PCI/t de
  etileno] del modelo acoplado. Lo que no expliquen las causas queda en "otras".
- `costo_ciclo(..., T_puente_por_dia=f)`: temperatura de humos al tope de la cámara por
  día. Con el modelo radiante, los tubos con coque (más calientes) subirán esta
  temperatura y bajará la eficiencia: eso llena "coque (eficiencia)".
- `energia_separacion_MMBtu_t_reciclo`: energía de torres/refrigeración por t de etano
  reciclado (0 hasta tener el dato).
- Crédito de la convectiva (vapor de alta generado con los humos) no se descuenta todavía.

## Supuestos por confirmar

- Precio del gas: 5 USD/MMBtu PCI (supuesto).
- O2 óptimo de la línea base: 1,5 % húmedo (supuesto).
- Pérdida por paredes 1,5 % y humedad del aire 2 % (ajustadas para reproducir el 40,2 % de KTI).
- 4 serpentines por horno.

## Precios y margen (`economia.py`)

Los precios son entradas de la app (sección "Precios de carga, productos y gas"). El
repositorio solo trae valores de EJEMPLO genéricos en USD. Para usar los precios de
planta sin publicarlos, cree `precios_locales.json` junto a `App.py` (está en
`.gitignore`):

```json
{"moneda": "...", "gas_por_MMBtu": 0, "por_tonelada": {"Etano": 0, "Etileno": 0, "Propileno": 0}}
```

Si la moneda del archivo no es USD, los precios de ejemplo que falten quedan en 0 para
no mezclar monedas.

Margen por día y por horno = valor de productos netos (salida − entrada) − etano fresco
− gas combustible. El etano no convertido no se cobra ni se vende: vuelve por reciclo.
H2 y CH4 sin precio propio se valoran como combustible (precio del gas × PCI); el
acetileno, como etileno (se hidrogena en el R-4100A).
