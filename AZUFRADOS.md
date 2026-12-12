# Azufrados y DMDS — versión provisional (diciembre 2026)

> **Importante:** todos los números de `azufre.py` son supuestos de literatura y deben reemplazarse cuando lleguen las cromatografías de planta de la carga y del efluente. Los data sheets del H4100 no traen azufrados. El efluente de diseño (hoja "Diseño Gas Pirolisis") solo reporta CO 0.10 % mol y CO₂ 0.06 % mol.

## Qué hace el modelo

1. **Balance de azufre del serpentín (`balance_azufre`).** Calcula los azufrados que salen a partir de dos entradas:
   - los azufrados de la carga, en ppm mol (H₂S, COS, CS₂, metil y etil mercaptano y tiofeno);
   - la dosis de DMDS, en ppm masa sobre la carga de hidrocarburo.

   El cálculo se hace por fracciones de destino del azufre, sin acoplarlo a la cinética principal, porque a nivel de ppm no cambia ni la conversión ni la selectividad. El balance de S cierra exactamente.
2. **Efecto del DMDS sobre el coque (`factor_coque_dmds`).** Multiplica la constante A del coque por un factor relativo a la *dosis de referencia*, que es la dosis de planta con la que se calibró el coque (los ~90 días). Si no se da una dosis de referencia, el factor es 1 y no hay efecto. Se aplica tanto a la corrida única como al ciclo hasta el decoking.
3. **CO del efluente (`factor_co_dmds`).** Toma el CO de diseño (0.10 %) y lo multiplica por el factor relativo de la misma curva.

## Supuestos

| Tema | Valor provisional | Base |
|---|---|---|
| Azufrados en la carga (ppm mol) | H₂S 2, COS 10, CS₂ 1, CH₃SH 2, C₂H₅SH 1, tiofeno 0.5 | Orden de magnitud para etano del lado frío de la FCC tratado con amina. La especificación del PGR de la misma planta es H₂S < 2 ppm y COS < 20 ppm. |
| DMDS | Se descompone > 99 %. Su azufre sale 93 % como H₂S, 3 % como CH₃SH, 2 % como CS₂ y 2 % como COS. | Se descompone por completo antes de ~600 °C. |
| Mercaptanos | 95-97 % pasa a H₂S | Se descomponen a COT > 800 °C. |
| COS | 50 % se hidroliza a H₂S | COS + H₂O → CO₂ + H₂S, parcial. |
| CS₂ | 70 % sale sin reaccionar, 25 % como H₂S y 5 % como COS | Hidrólisis parcial. |
| Tiofeno | 90 % sale sin reaccionar | Es térmicamente muy estable. |
| Coque y CO frente a la dosis de DMDS | Curvas de banco de Darvishi et al. (2023): mínimo de coque a 20 ppm masa y de CO a 10 ppm. Se usan solo de forma relativa. | Etano a 845 °C. |

## Resultados de prueba

Con la carga típica, COT 1520 °F y dosis de referencia de 20 ppm:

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

- `CARGA_AZUFRADOS_DEFECTO_PPMMOL`: con la cromatografía de la carga.
- `DESTINO_S`: ajustarlo comparando la cromatografía de la carga con la del efluente del mismo horno.
- `COQUE_RELATIVO` y `CO_RELATIVO`: con la duración de corridas pasadas a distintas dosis y con el CO del efluente.

## Fuentes

- Wang, Reyniers, Van Geem y Marin, *Ind. Eng. Chem. Res.* 47 (2008) 1468. https://core.ac.uk/download/55789945.pdf
- Darvishi et al. (2023), dosis de DMDS en un banco de pruebas de etano. https://ojs.kmutnb.ac.th/index.php/ijst/article/download/6198/pdf_395
