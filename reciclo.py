# -*- coding: utf-8 -*-
"""
Lazo de reciclo de etano.

El etano que no se convierte en el horno sale con el efluente, se separa en las torres
aguas abajo (fondo del splitter C2) y vuelve a entrar al horno junto con la carga fresca.
El modelo del reactor resuelve un paso por el serpentín con la carga COMBINADA (fresca +
reciclo), que es la que mide el DCS a la entrada del horno.

Con conversión por paso X y una fracción r del etano no convertido que se recupera y
recicla (el resto se pierde en gas combustible o en el producto):

    carga combinada de etano  = carga fresca / (1 - r (1 - X))
    pasos promedio por molécula de etano fresco = 1 / (1 - r (1 - X))   (≈ 1/X si r = 1)
    fracción que sigue sin "salir" del lazo tras n pasos = [r (1 - X)]^n

La última expresión explica la estimación de 7 a 16 pasos de la tesis: con X = 60 %,
hacen falta ~7,5 pasos para que el 99,9 % del etano fresco haya salido del lazo y ~15
pasos para el 99,9999 %. El promedio, en cambio, es ~1,7 pasos.
"""

import math


def factor_reciclo(conversion, recuperacion=1.0):
    """Probabilidad de que una molécula de etano que entra al horno vuelva a entrar: r(1-X)."""
    X = min(max(float(conversion), 0.0), 1.0)
    r = min(max(float(recuperacion), 0.0), 1.0)
    return r * (1.0 - X)


def pasos_promedio(conversion, recuperacion=1.0):
    """Número promedio de pasos por el horno de una molécula de etano fresco."""
    a = factor_reciclo(conversion, recuperacion)
    return math.inf if a >= 1.0 else 1.0 / (1.0 - a)


def pasos_para_fraccion(conversion, fraccion_resuelta=0.999, recuperacion=1.0):
    """
    Pasos necesarios para que una fracción dada del etano fresco haya salido del lazo
    (convertida o perdida). Ej.: fraccion_resuelta=0.999 → 99,9 %.
    """
    a = factor_reciclo(conversion, recuperacion)
    if a <= 0.0:
        return 1.0
    if a >= 1.0:
        return math.inf
    return math.log(1.0 - fraccion_resuelta) / math.log(a)


def carga_combinada_desde_fresca(etano_fresco_lb_h, conversion, recuperacion=1.0):
    """Etano que entra al horno [lb/h] para una carga fresca de etano dada."""
    a = factor_reciclo(conversion, recuperacion)
    if a >= 1.0:
        raise ValueError("Con conversión nula y recuperación total el reciclo no converge.")
    return etano_fresco_lb_h / (1.0 - a)


def balance_reciclo(etano_entrada_lb_h, etano_salida_lb_h, etileno_entrada_lb_h,
                    etileno_salida_lb_h, recuperacion=1.0):
    """
    Balance del lazo a partir de un paso por el horno (carga combinada conocida).

    Supone que el etileno que trae la carga combinada viene con el reciclo (fondo del
    splitter), de modo que el etileno neto es la salida menos la entrada.
    Devuelve un diccionario con flujos en lb/h y los indicadores del lazo.
    """
    E_in = float(etano_entrada_lb_h)
    E_out = float(etano_salida_lb_h)
    X = (E_in - E_out) / E_in if E_in > 0 else 0.0
    r = min(max(float(recuperacion), 0.0), 1.0)

    reciclo = r * E_out
    perdido = (1.0 - r) * E_out
    fresco = E_in - reciclo
    etileno_neto = float(etileno_salida_lb_h) - float(etileno_entrada_lb_h)

    return {
        "Conversion_por_paso": X,
        "Etano_combinado_lb_h": E_in,
        "Etano_fresco_lb_h": fresco,
        "Etano_reciclo_lb_h": reciclo,
        "Etano_perdido_lb_h": perdido,
        "Relacion_reciclo_fresco": reciclo / fresco if fresco > 0 else math.inf,
        "Carga_combinada_sobre_fresca": E_in / fresco if fresco > 0 else math.inf,
        "Pasos_promedio": pasos_promedio(X, r),
        "Pasos_99_9_pct": pasos_para_fraccion(X, 0.999, r),
        "Pasos_99_9999_pct": pasos_para_fraccion(X, 0.999999, r),
        "Etileno_neto_lb_h": etileno_neto,
        # Rendimiento global: etileno neto por etano fresco (lo fija la selectividad)
        "Rendimiento_global_masa": etileno_neto / fresco if fresco > 0 else float("nan"),
    }
