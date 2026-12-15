# Azufrados y DMDS — versión provisional (diciembre 2026)

> **Estado:** dos partes ya están calibradas con muestras de planta del ICP (agosto-septiembre de 2022):
> - los azufrados de la carga;
> - el destino del azufre del DMDS.
>
> El efecto del DMDS sobre el coque y el CO sigue tomado de la literatura. Se reemplaza cuando haya cromatografías nuevas y corridas con dosis conocida. Los data sheets del H4100 no traen azufrados. El efluente de diseño (hoja "Diseño Gas Pirolisis") solo reporta CO 0.10 % mol y CO₂ 0.06 % mol.

## Qué hace el modelo

1. **Balance de azufre del serpentín (`balance_azufre`).** Calcula los azufrados que salen a partir de dos entradas:
   - los azufrados de la carga, en ppm mol (H₂S, COS, CS₂, metil y etil mercaptano y tiofeno);
   - la dosis de DMDS, en ppm masa sobre la carga de hidrocarburo.

   El cálculo se hace por fracciones de destino del azufre, sin acoplarlo a la cinética principal, porque a nivel de ppm no cambia ni la conversión ni la selectividad. El balance de S cierra exactamente.
2. **Efecto del DMDS sobre el coque (`factor_coque_dmds`).** Multiplica la constante A del coque por un factor relativo a la *dosis de referencia*, que es la dosis de planta con la que se calibró el coque (los ~90 días). Si no se da una dosis de referencia, el factor es 1 y no hay efecto. Se aplica tanto a la corrida única como al ciclo hasta el decoking.
3. **CO del efluente (`factor_co_dmds`).** La referencia es la condición de planta de 2022: ~55 ppm mol de CO (entre 30 y 80 ppm en la entrada al R-4100A) con ~180 ppm de DMDS. Para otras dosis se escala con la curva de literatura. El data sheet de diseño daba 1000 ppm, porque no consideraba DMDS.

## Datos de planta usados (ICP, agosto-septiembre de 2022)

Valores en ppm masa, promedio con N.D. = 0.

| Corriente | H₂S | COS | CH₃SH | C₂H₅SH | CS₂ | Tiofenos | S total |
|---|---|---|---|---|---|---|---|
| Carga etano-etileno de UOP I y UOP II (13 muestras) | 1.36 (máx 4.3) | 0.03 | N.D. | N.D. | N.D. | 0.23 | 1.7 |
| Etano de Turboexpander (2 muestras) | N.D. | 0.21 | N.D. | N.D. | N.D. | N.D. | 0.2 |
| Gas de pirólisis a la salida de la T-4100 (6 muestras) | 130 | N.D. | 1.75 | 1.34 | 0.13 | 0.42 | 134 |
| Entrada al R-4100A, después del lavado cáustico (6 muestras) | 0.13 | N.D. | N.D. | N.D. | 0.74 | 1.11 | 2.0 |

Lectura de los datos:

- **El azufre del efluente viene del DMDS.** La carga aporta ~1.5 ppm de S y el efluente lleva ~125. Eso equivale a una dosis de DMDS de ~180 ppm masa sobre la carga (`DMDS_PPM_PLANTA_ESTIMADO`). Hay que confirmarla con el caudal real de inyección.
- **Destino del azufre del DMDS:** 98.2 % sale como H₂S, 0.9 % como CH₃SH, 0.6 % como C₂H₅SH, 0.1 % como CS₂ y 0.2 % como tiofeno. No se detecta COS.
- **El horno forma tiofeno y CS₂**, porque la carga casi no los trae.
- **El lavado cáustico no retira el CS₂ ni el tiofeno**, así que llegan al R-4100A (~2 ppm). Queda anotado para cuando se trabaje el problema del catalizador.

Con la dosis de 180 ppm y el caso de diseño, el modelo reproduce el efluente de la T-4100:

| ppm masa | H₂S | CH₃SH | C₂H₅SH | CS₂ | Tiofeno |
|---|---|---|---|---|---|
| Planta | 130 | 1.75 | 1.34 | 0.13 | 0.42 |
| Modelo | 129 | 1.66 | 1.43 | 0.15 | 0.79 |

## Supuestos que siguen siendo de literatura

| Tema | Valor provisional | Base |
|---|---|---|
| COS, CS₂, mercaptanos y tiofeno de la carga | COS: 50 % se hidroliza. CS₂: 70 % sale sin reaccionar. Mercaptanos: ~96 % pasa a H₂S. Tiofeno: 90 % sale sin reaccionar. | En la carga vienen en cantidades demasiado pequeñas para calibrarlos. |
| Coque y CO frente a la dosis de DMDS | Curvas de Darvishi et al. (2023), usadas solo en forma relativa a la dosis de referencia. **El factor de coque se limita a 0.5-2.0.** | Banco de pruebas de etano a 845 °C. |

## Resultados de prueba

Esta prueba se hizo con la versión anterior, antes del límite de 0.5-2.0 en el factor de coque. Carga típica, COT 1520 °F y dosis de referencia de 20 ppm:

| Dosis de DMDS | Factor de coque | Fin de corrida |
|---|---|---|
| 20 ppm (referencia) | 1.0 | 90 días |
| 50 ppm | 1.6 | 55 días |

En el caso de diseño con 50 ppm de DMDS, el efluente sale con H₂S ≈ 25 ppm mol, COS ≈ 3.6, CS₂ ≈ 0.6, CH₃SH ≈ 0.7 y tiofeno ≈ 0.3.

## Limitaciones

- **Curva de dosis:** la de Darvishi es muy pronunciada (de 0 a 20 ppm el coque cae ~9 veces) y viene de un banco de pruebas. Wang et al. (2008) encuentran el óptimo cerca de 2 ppm en planta piloto. Fuera del rango de 10 a 50 ppm el resultado es solo cualitativo.
- **Pared del tubo:** el efecto del azufre depende de la metalurgia y del estado de la pared, que cambia con la edad del tubo. Con datos de planta habrá que calibrar la curva por horno.
- **Presulfurización y coque inicial:** no se modelan todavía. Es el siguiente paso: coque en dos etapas, una catalítica inicial y otra pirolítica.
- **Otros azufrados:** no se incluyen el sulfuro de dimetilo (DMS) ni los azufrados pesados de la gasolina de pirólisis.

## Para reemplazar con datos de planta

- `CARGA_AZUFRADOS_DEFECTO_PPMMOL`: con cromatografías nuevas de la carga. Ya tiene los datos ICP de 2022.
- `DESTINO_S`: ajustarlo comparando la cromatografía de la carga con la del efluente del mismo horno.
- `COQUE_RELATIVO` y `CO_RELATIVO`: con la duración de corridas pasadas a distintas dosis y con el CO del efluente.

## Fuentes

- Wang, Reyniers, Van Geem y Marin, *Ind. Eng. Chem. Res.* 47 (2008) 1468. https://core.ac.uk/download/55789945.pdf
- Darvishi et al. (2023), dosis de DMDS en un banco de pruebas de etano. https://ojs.kmutnb.ac.th/index.php/ijst/article/download/6198/pdf_395

## Dosificación óptima y segura de DMDS (primera versión, provisional)

La app pide la **dosificación real** (en ppm masa sobre la carga o en kg/h por horno, repartido entre los 4 serpentines) y entrega la **dosis óptima pero segura** (`azufre.dosis_optima`).

Criterio: la dosis recomendada es la menor que mantiene pasivado el serpentín con la carga en su extremo **bajo** de azufrados, sin pasar los límites aguas abajo con la carga en su extremo **alto**, más un margen de seguridad.

| Criterio | Valor por defecto | Base |
|---|---|---|
| Rango de azufrados de la carga | 0× a 3× los valores de entrada | 3× ≈ máximo de H2S medido en la carga en 2022 |
| Mínimo de azufre activo (S que pasa a H2S) | 20 ppm masa de S | Mínimo de coque de Darvishi 2023 (~20 ppm de DMDS ≈ 14 ppm S) con margen |
| Margen sobre el mínimo | 20 % | Supuesto |
| CS2 + tiofeno que agrega el DMDS en la entrada del R-4100A | ≤ 0.5 ppm masa | Planta 2022: 1.85 ppm con ~180 ppm de DMDS, asociado a la desactivación |
| CO en la entrada del R-4100A | ≤ 60 ppm mol | Planta 2022: 30-80 ppm |
| H2S a la torre cáustica | ≤ 200 ppm masa | Planta 2022: ~130 ppm |

El efluente del modelo (salida de la T-4100) se lleva a la entrada del R-4100A con un factor de concentración de 1.97 (medido / modelo en 2022). El tiofeno de la carga pasa el horno casi sin cambio y no se controla con la dosis: si la carga sola supera el límite, la app lo avisa aparte.

Con los valores por defecto la ventana segura queda en 30 a 58 ppm de DMDS. La recomendada es 36 ppm, frente a los ~180 ppm equivalentes estimados en 2022. El límite superior lo fija el CS2 + tiofeno que llega al R-4100A. Todos los criterios se pueden cambiar en la app y se afinarán con datos de planta (caudal real, cromatografías, duración de corridas).

### Escala: un serpentín frente al horno y la T-4100

El modelo simula **un serpentín** (la cuarta parte de un horno). Las comparaciones con planta y los límites están en **concentración** (ppm), que no depende del número de serpentines ni de hornos mientras todos reciban la misma dosis por unidad de carga. Los flujos de azufre (g/h) se muestran por serpentín y por horno (×4), y la dosis en kg/h se convierte sobre la carga del horno (4 × la carga del serpentín). Si a la T-4100 llegan hornos con dosis distintas, o sin DMDS (por ejemplo en decoking), la concentración allí es el promedio ponderado por flujo y la dosis equivalente de ~180 ppm debe corregirse.

Operación típica (Adena, dic. 2026): **2 hornos en servicio y 1 en stand by** alimentando la T-4100. El vapor del horno en stand by condensa en el quench y no diluye el gas seco, así que los ~180 ppm equivalentes valen para cada horno en servicio si los dos reciben la misma dosis. Si solo uno tuviera inyección, su dosis sería del orden de 360 ppm.

## Perfiles de DMDS y azufrados a lo largo del serpentín (provisional)

`azufre.perfiles_azufre` integra un esquema global de dos pasos sobre el perfil T(z) y el tiempo de residencia del modelo. Las especies están en ppm y no se acoplan a la cinética principal.

1. **DMDS → 2 CH3SH**, primer orden, k1 = 2.1e13·exp(−188.6 kJ/mol / RT) s⁻¹. Ajuste a las constantes medidas por Vandeputte, Reyniers y Marin (UGent, 600-700 K) ([póster](https://core.ac.uk/download/55687198.pdf)), extrapolado a la temperatura del horno.
2. **CH3SH → H2S** (más C2H5SH, CS2 y tiofeno en la proporción medida a la salida de la T-4100), con Ea supuesta de 250 kJ/mol. A2 se ajusta para que a la salida quede el 0.9 % del S del DMDS como CH3SH.

Los azufrados de la carga siguen la misma historia térmica que el paso 2 y terminan en las conversiones de `DESTINO_S`, así que la salida coincide con el balance.

Con el caso por defecto y 180 ppm, el DMDS se descompone al 99 % en el primer metro (~650 °C, ~10 ms). El CH3SH pasa por un máximo de ~115 ppm mol en los primeros metros y se convierte a H2S entre los 10 y los 70 m. El CS2, el tiofeno y el C2H5SH crecen en la segunda mitad del serpentín. La caída leve de los ppm al final se debe al aumento de moles por el craqueo, no a consumo.

Limitaciones: la cinética del paso 1 está extrapolada desde 700 K, el paso 2 es un global ajustado a un solo punto (la salida), y no hay mecanismo radical ni interacción con la superficie (sulfuración del metal y del coque).
