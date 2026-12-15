# Zona radiante: simulación del firebox por el método de zonas

Módulo: `firebox.py`. Base: Plehiers y Froment (1989), *Firebox simulation of olefin units*,
Chem. Eng. Comm. 80, 81-99, y Rao, Plehiers y Froment (1988), Chem. Eng. Sci. 43, 1223.

## Qué hace

1. **Geometría** (`geometria_kti`): una cámara de un horno H-4100 (celda KTI), según la hoja
   KTI de proceso y los planos de paneles de quemadores 4E-FO-F-646/647.
   - Interior 25'1" × 5'11" × 30'2"; 40 tubos verticales (4 serpentines × 10), OD 4,802 in,
     tramo recto 26,904 ft, en dos filas escalonadas con paso 13,98 in. Tubo 1 en el extremo
     (entra por arriba), tubo 10 al centro (sale al cabezal y al TLE).
   - 110 quemadores: 7 columnas × 8 niveles por pared (▽2665 a ▽9560 cada 985 mm), sin el
     nivel superior de la columna central → 55 por pared.
   - Piso interior en +2150 (plano de refractario DE.30408.00.23.001: acero del piso +1840
     más 305 mm de refractario; 9209 mm hasta +11360): quemadores entre 0,52 y 7,41 m sobre
     el piso. **Supuesto** (por confirmar): separación entre filas de tubos 0,20 m.
   - Quemadores John Zink PMS-3F de pared radiante (reemplazo 2010): en las 3 columnas
     centrales el modelo de menor capacidad (normal 0,556 MMBtu/h PCS, máx. 0,694), en las 4
     externas 0,694 (máx. 0,867); mínimo 0,370 en ambos. Ese es el reparto por defecto
     (`g["carga_quemadores"]`). `liberacion_quemador(P_psig, fila)` da la liberación por
     quemador desde la presión de gas con la curva del fabricante (leída del gráfico).
2. **Zonas**: 7 × 9 zonas de gas (una por columna de quemadores y nivel), paredes, piso,
   techo y 40 tubos × 8 bandas de altura.
3. **Áreas de intercambio directo por Monte Carlo**, una sola vez por geometría (se guardan en
   `.cache_firebox/`). Recorrido exacto por las zonas de gas; tubos como cilindros. Se fuerza
   reciprocidad y cierre (suma por fila = A o 4kV).
4. **Gas**: suma ponderada de gases grises (WSGG, Smith, Shen y Friedman 1982, pw/pc = 2).
   La presión parcial de H2O + CO2 sale de la combustión (`gas_combustible.combustion`): con
   el gas combustible y el exceso de aire que se den.
5. **Áreas totales** con reflexión difusa (tubos ε = 0,95, paredes ε = 0,60, como en
   Plehiers, Reyniers y Froment 1990).
6. **Balances de energía** por zona: radiación, convección (h = 15 W/m²K en tubos, 10 en
   paredes), combustión (PCI liberado en la zona de cada quemador; reparto por quemador
   editable: `reparto_quemadores`; `fraccion_llama_pared` pasa parte de ese calor
   directamente a la pared donde está el quemador, como la llama en disco del quemador de
   pared radiante), humos en flujo pistón hacia arriba por columna, pérdida
   por paredes (U = 1,5 W/m²K al ambiente).
7. **Acople con el serpentín** (`acoplar_serpentin`): el ciclo (`ciclo.resolver_condiciones_objetivo`)
   busca el flux medio y la presión de entrada que dan la COT; el serpentín da la piel de cada
   tubo y el calor necesario; el firebox, con esas pieles, da el fuego necesario y la **forma**
   del flux a lo largo del serpentín, que entra al modelo por `entradas["perfil_flux"]`
   (`motor_reactor.qz_local`). Se itera hasta que la forma converge (3-4 vueltas).
   Las curvas superiores no reciben calor (pasan por el techo, manual CTIP 3.1); las
   inferiores, el de la banda de abajo.

## Validación

| Caso | Resultado | Referencia |
|---|---|---|
| Horno de Plehiers y Froment (Tabla I, USF, 30,4 MW), pieles impuestas 820→930 °C | eficiencia 40,0 % | 40,7 % |
| Diseño KTI acoplado al serpentín (17 884 lb/h etano, S/F 0,4, crossover 1184 °F, COT 1553 °F), reparto de quemadores PMS-3F, piso +2400 (hoy +2150; mismas zonas), `fraccion_llama_pared` = 0 | fuego 71,8 MMBtu/h; eficiencia 40,3 %; humos al tope 2080 °F; P entrada 31,3 psig | 69,38 MMBtu/h; 40,2 %; 2080 °F; 30,15 psig |
| Igual, `fraccion_llama_pared` = 0,3 / 0,5 | eficiencia 44,9 / 47,8 %; humos 1930 / 1834 °F; pared máx. 2334 / 2429 °F | — |

Sensibilidad: la forma del flux por tubo casi no cambia con la fracción de llama en la pared
(tubo 1 ≈ 89 kW/m², tubo 10 ≈ 55 kW/m²); lo que cambia es la eficiencia y la temperatura
de humos. Con 9 niveles de zonas, la cota del piso (▽1875 o +2400) no cambia el resultado
porque cada nivel de quemadores sigue en su zona; con 18 niveles la eficiencia va de 39,9 %
(▽1875) a 42,0 % (+2400).

Diferencias conocidas:
- La piel máxima limpia da 1746 °F frente a 1885 °F calculados por KTI (KTI usa otro
  coeficiente interno y un margen de diseño); y la conversión del modelo con la COT de diseño
  es mayor que el 60 % de KTI (ver "Sobreconversión y k1" abajo).
- La temperatura máxima del gas es más alta que en el artículo porque el calor de cada
  quemador se libera en una sola zona (sin mezcla lateral). Con `fraccion_llama_pared` baja
  el gas y sube la pared; su valor se calibra con una corrida real.

## Curvas inferiores, convergencia y ajuste de k1 (dic. 2026)

**Curvas inferiores.** Las 5 curvas de abajo de cada serpentín están dentro de la cámara y
reciben flux (≈ 6 % del calor del serpentín). Antes el firebox solo tenía los tubos rectos,
así que el fuego quedaba bajo en ese 6 %. Ahora `geometria_kti(curvas_inferiores=True)`
alarga cada tubo hacia abajo media curva (misma área) y el balance se cierra con todo lo que
absorbe el serpentín dentro de la cámara (las curvas de arriba pasan por el techo).

**Convergencia del acople.** Lazo externo de 4-5 iteraciones (cambio de la forma del flux
< 3 %); lazo interno por secante, ≤ 4 pasos, error final entre el calor del firebox y el del
serpentín de 0,03-0,1 %; balance propio del firebox ~1e-4 W; COT ±0,1 °F. `acoplar_serpentin`
devuelve `convergio` y `error_calor` y avisa si se agotan las iteraciones.

**Sobreconversión y k1.** Con la forma de flux del firebox (más flux en los primeros tubos)
la conversión sube ~5 puntos frente al flux uniforme con la misma COT. Con k1 original el
modelo acoplado daba +3,9 puntos sobre la conversión de las corridas 4-7 de la tesis (por
balance de carbono); con `FACTOR_K1 = 0.8`, +0,1 (corridas: −2,4, −3,2, +4,5, +1,6). El 60 %
de la hoja KTI no se reproduce con una cinética coherente con esas corridas (diseño: 69 %),
así que se toman las corridas como referencia. La comparación del fuego con datos de
operación se guarda fuera del repositorio.

**Forma de flux típica.** Para que la corrida simple y el ciclo usen la misma cinética, si
las entradas no traen `perfil_flux` se usa `firebox.FLUX_TIPICO` (corrida típica: 3026 lb/h
por serpentín, S/F 0,32, crossover 854 °F, COT 1520 °F). `perfil_flux="uniforme"` reproduce
el flux uniforme del MATLAB. Con esto `A_COQUE` pasa a 6,15e6 (90,2 días a 1520 °F).

| Caso, tras los dos cambios | Modelo | Referencia |
|---|---|---|
| Diseño KTI, horno completo | fuego 72,5 MMBtu/h; efic. radiante 40,3 %; global 87,0 % | 69,38; 40,2 %; 86,9 % |

## Uso

```python
import motor_reactor as m, firebox as fb
ent = m.obtener_entradas_usuario()
ent.update(FeH_lb_h=4471, FeV_lb_h=1788, Tin_F=1184, dias_operacion=0)
r = fb.acoplar_serpentin(ent, COT_F=1553, exceso_aire=0.15)
r["Q_fuego_W"], r["eficiencia"], r["T_puente_K"]
# Patrón de quemadores: fracción del fuego por quemador (0 = apagado)
g = fb.geometria_kti()
reparto = [0 if q[2] > 7.0 else 1 for q in g["quemadores"]]   # p. ej. sin el nivel superior
r2 = fb.acoplar_serpentin(ent, g=g, COT_F=1553, reparto_quemadores=reparto)
```

## Pendiente

- Confirmar la separación entre filas de tubos.
- Calibrar `fraccion_llama_pared` con una corrida real (flujo de gas combustible y
  temperatura en el tope de la radiante).
- Validar con una corrida real (gas combustible, O2, temperatura en el tope de la radiante y
  en chimenea, pieles por pirómetro, quemadores en servicio).
- Acoplar la zona convectiva (bancos HTCC, HPSS, BFW y precalentador) para cerrar el balance
  hasta la chimenea y dejar la COT como entrada.
- Llevar el acople al ciclo de corrida (coque) y a la app.

# Zona convectiva y horno completo

Módulos: `convectiva.py` (bancos) y `horno.py` (lazo radiante + convectiva).

## Bancos (planos KTI PD 36277-501 a 504 y hoja de proceso de la convectiva)

De abajo hacia arriba, en el sentido de los humos:

| Banco | Tubo | Filas × tubos | Pasos | Flujo del proceso |
|---|---|---|---|---|
| HTCC (etano + vapor) | 4" Sch 40 desnudo | 10 × 4 (2 filas de choque) | 4 | contracorriente |
| HPSS (vapor AP) | 3" Sch 80 desnudo | 10 × 6 | 3 | contracorriente |
| BFW (agua de caldera) | 2" Sch 40, aletas segmentadas 4/in | 4 × 10 | 2 | equicorriente |
| PRE (precalentador de etano) | 2" Sch 40, aletas segmentadas 4/in | 4 × 10 | 5 | contracorriente |

Método: una fila = un nodo; lado humos con Zukauskas (desnudo) o ESCOA (aletado, con
eficiencia de aleta) más radiación de gas (WSGG); filas de choque con la radiación de la
cámara por la garganta (factor directo de Hottel); lado proceso con Dittus-Boelter; vapor y
agua con tablas de vapor (400-600 psia). `FACTOR_H_KTI` y `EPS_CHOQUE_KTI` se ajustaron para
reproducir los duties de la hoja KTI.

## Validación (diseño KTI por celda)

| | Modelo | KTI |
|---|---|---|
| HTCC / HPSS / BFW / PRE, duty | 12,49 / 7,64 / 8,40 / 3,91 MMBtu/h | 12,48 / 7,63 / 8,39 / 3,91 |
| Humos a la salida de cada banco | 1504 / 1134 / 712 / 507 °F | 1490 / 1103 / 673 / 468 °F |
| Salidas de proceso | crossover 1188, vapor 930, BFW 486 (11 % vapor), etano 535 °F | 1184, 932, 486 (11 %), 532 °F |
| Horno completo (`simular_horno`, COT 1553 °F) | crossover 1198 °F; fuego 71,1 MMBtu/h; eficiencia radiante 40,4 %, global 87,2 %; chimenea 517 °F | 1184 °F; 69,38; 40,2 %; 86,9 %; 468 °F |

Los humos salen de cada banco 15-40 °F más calientes que en la hoja KTI (Cp de humos y
pérdidas distintas); la eficiencia global cuadra.

## Uso

```python
import motor_reactor as m, horno
ent = m.obtener_entradas_usuario()
ent.update(FeH_lb_h=17884 / 4, FeV_lb_h=0.4 * 17884 / 4, dias_operacion=0)   # por serpentín
r = horno.simular_horno(ent, COT_F=1553, T_etano_F=149, m_BFW_lb_h=28534, T_BFW_F=289,
                        m_HPSS_lb_h=27679, P_tambor_psig=584, exceso_aire=0.15)
r["T_crossover_F"], r["eficiencia_global"], r["T_chimenea_F"]
```

## Pendiente de la convectiva

- Validar con temperaturas de humos entre bancos de la planta (falta confirmar qué tags miden
  humos y cuáles proceso).
- Caída de presión del lado proceso y de humos; tiro y damper (chimenea compartida).
