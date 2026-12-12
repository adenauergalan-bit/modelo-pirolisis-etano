# -*- coding: utf-8 -*-
"""
Azufrados y DMDS en la pirólisis de etano  —  VERSIÓN PROVISIONAL (diciembre 2026)

Todos los valores numéricos de este módulo son SUPUESTOS DE LITERATURA mientras llegan
las cromatografías de planta (carga y efluente). Están agrupados al inicio para
reemplazarlos fácilmente. Ver AZUFRADOS.md.

Qué hace:
1. Balance de azufre: a partir de los azufrados de la carga (ppm mol) y de la dosis de
   DMDS (ppm masa sobre la carga de hidrocarburo), estima los azufrados del efluente
   con fracciones de conversión en el serpentín (no se acoplan a la cinética principal:
   a nivel de ppm no cambian conversión ni selectividad).
2. Efecto del DMDS sobre el coque: factor relativo sobre la velocidad de coque respecto
   a la dosis con la que se calibró el modelo (dosis de referencia).
3. Efecto del DMDS sobre el CO del efluente: mismo enfoque relativo.
"""

import math
import numpy as np

# -----------------------------------------------------------------------------
# SUPUESTOS PROVISIONALES
# -----------------------------------------------------------------------------
# Azufrados típicos de un etano de lado frío de FCC tratado con amina [ppm mol en la carga].
# Provisional: orden de magnitud de corrientes tratadas (la especificación del PGR de la
# misma planta es H2S < 2 ppm y COS < 20 ppm). Reemplazar con cromatografía de carga.
CARGA_AZUFRADOS_DEFECTO_PPMMOL = {
    "H2S": 2.0,
    "COS": 10.0,
    "CS2": 1.0,
    "CH3SH": 2.0,      # metil mercaptano
    "C2H5SH": 1.0,     # etil mercaptano
    "Tiofeno": 0.5,
}

ESPECIES_S = ["H2S", "COS", "CS2", "CH3SH", "C2H5SH", "Tiofeno", "DMDS"]
ATOMOS_S = {"H2S": 1, "COS": 1, "CS2": 2, "CH3SH": 1, "C2H5SH": 1, "Tiofeno": 1, "DMDS": 2}
PM_DMDS = 94.20   # CH3-S-S-CH3

# Destino de cada azufrado en el serpentín (fracción de los átomos de S que sale como
# cada especie). Provisional, de comportamiento cualitativo reportado en la literatura:
# - DMDS se descompone por completo (> 99 %) antes de ~600 °C; el azufre sale casi todo
#   como H2S, con algo de CH3SH, CS2 y COS.
# - Los mercaptanos se descomponen casi por completo a COT > 800 °C.
# - COS y CS2 se hidrolizan solo en parte con el vapor (COS + H2O -> CO2 + H2S;
#   CS2 + 2 H2O -> CO2 + 2 H2S).
# - El tiofeno es térmicamente muy estable: pasa casi sin reaccionar.
DESTINO_S = {
    #            H2S    COS    CS2    CH3SH  Tiofeno
    "H2S":     {"H2S": 1.00},
    "DMDS":    {"H2S": 0.93, "CH3SH": 0.03, "CS2": 0.02, "COS": 0.02},
    "CH3SH":   {"H2S": 0.95, "CH3SH": 0.04, "CS2": 0.01},
    "C2H5SH":  {"H2S": 0.97, "CH3SH": 0.02, "CS2": 0.01},
    "COS":     {"COS": 0.50, "H2S": 0.50},
    "CS2":     {"CS2": 0.70, "H2S": 0.25, "COS": 0.05},
    "Tiofeno": {"Tiofeno": 0.90, "H2S": 0.10},
}
ESPECIES_SALIDA = ["H2S", "COS", "CS2", "CH3SH", "Tiofeno"]

# Efecto relativo de la dosis de DMDS (ppm masa sobre la carga) sobre la velocidad de coque
# y sobre el CO. Curvas de Darvishi et al. (2023), banco de etano a 845 °C.
# Provisional: el mínimo real depende de la metalurgia y del estado del tubo (Wang et al.
# 2008 lo encuentran cerca de 2 ppm en piloto). Se usa SOLO en forma relativa.
DMDS_PPM_CURVA = np.array([0.0, 10.0, 20.0, 50.0, 75.0, 111.0, 150.0])
COQUE_RELATIVO = np.array([82.88, 58.98, 8.84, 14.43, 17.59, 18.13, 30.21])   # mg/m2.s
CO_RELATIVO = np.array([11366.0, 400.0, 2114.0, 2591.0, 2994.0, 4019.0, 6252.0])  # ppm masa

# CO del efluente de diseño (data sheet, hoja "Diseño Gas Pirolisis"): 0.10 % mol.
CO_DISENO_PCTMOL = 0.10


def _interp_log(x, xs, ys):
    """Interpolación lineal en log(y), acotada al rango de la curva."""
    x = float(np.clip(x, xs[0], xs[-1]))
    return float(np.exp(np.interp(x, xs, np.log(ys))))


def factor_coque_dmds(dmds_ppm, dmds_ppm_referencia=None):
    """
    Factor sobre la velocidad de coque por cambiar la dosis de DMDS respecto a la dosis
    con la que se calibró el modelo. Sin dosis de referencia devuelve 1.
    """
    if dmds_ppm_referencia is None or dmds_ppm is None:
        return 1.0
    return _interp_log(dmds_ppm, DMDS_PPM_CURVA, COQUE_RELATIVO) / \
        _interp_log(dmds_ppm_referencia, DMDS_PPM_CURVA, COQUE_RELATIVO)


def factor_co_dmds(dmds_ppm, dmds_ppm_referencia=None):
    if dmds_ppm_referencia is None or dmds_ppm is None:
        return 1.0
    return _interp_log(dmds_ppm, DMDS_PPM_CURVA, CO_RELATIVO) / \
        _interp_log(dmds_ppm_referencia, DMDS_PPM_CURVA, CO_RELATIVO)


def balance_azufre(FeH_g_s, PM_carga_g_mol, F_salida_mol_s, azufrados_carga_ppmmol=None,
                   dmds_ppm=0.0):
    """
    Balance de azufre del serpentín.

    FeH_g_s            : carga de hidrocarburo [g/s]
    PM_carga_g_mol     : peso molecular medio de la carga de hidrocarburo [g/mol]
    F_salida_mol_s     : flujo molar de gas seco a la salida (sin vapor) [mol/s]
    azufrados_carga_ppmmol : dict especie -> ppm mol en la carga (por defecto: supuestos)
    dmds_ppm           : DMDS en ppm masa sobre la carga de hidrocarburo

    Devuelve dict con:
      entrada_mol_s  : especie -> mol/s que entran
      salida_mol_s   : especie -> mol/s que salen
      salida_ppmmol  : especie -> ppm mol en el gas seco de salida
      S_total_entrada_g_h, S_total_salida_g_h
    """
    carga = dict(CARGA_AZUFRADOS_DEFECTO_PPMMOL)
    if azufrados_carga_ppmmol:
        carga.update(azufrados_carga_ppmmol)
    F_carga = FeH_g_s / PM_carga_g_mol

    entrada = {k: carga.get(k, 0.0) * 1e-6 * F_carga for k in ESPECIES_S if k != "DMDS"}
    entrada["DMDS"] = (dmds_ppm or 0.0) * 1e-6 * FeH_g_s / PM_DMDS

    salida = {k: 0.0 for k in ESPECIES_SALIDA}
    for esp, mol in entrada.items():
        S = mol * ATOMOS_S[esp]                 # mol de átomos de S
        for prod, frac in DESTINO_S[esp].items():
            salida[prod] += S * frac / ATOMOS_S.get(prod, 1)

    S_in = sum(entrada[k] * ATOMOS_S[k] for k in entrada) * 32.06 * 3600.0
    S_out = sum(salida[k] * ATOMOS_S.get(k, 1) for k in salida) * 32.06 * 3600.0
    ppm = {k: 1e6 * v / max(F_salida_mol_s, 1e-20) for k, v in salida.items()}
    return {
        "entrada_mol_s": entrada,
        "salida_mol_s": salida,
        "salida_ppmmol": ppm,
        "S_total_entrada_g_h": S_in,
        "S_total_salida_g_h": S_out,
    }


def tabla_azufre(resultado):
    """DataFrame legible del balance (ppm mol en gas seco y g/h de S por especie)."""
    import pandas as pd
    filas = []
    for k in ESPECIES_SALIDA:
        mol = resultado["salida_mol_s"][k]
        filas.append({
            "Especie": k,
            "Efluente ppm mol (gas seco)": resultado["salida_ppmmol"][k],
            "Azufre g/h": mol * ATOMOS_S.get(k, 1) * 32.06 * 3600.0,
        })
    return pd.DataFrame(filas)


def resumen_desde_modelo(df, e, entradas_usuario):
    """Balance de azufre y CO estimado a partir de la solución del serpentín."""
    F_carga = sum(e["FM" + k] for k in ["C2H6", "C2H4", "H2", "C3H8", "CH4", "C3H6", "C2H2", "C4H6"])
    PM_carga = e["FeH"] / max(F_carga, 1e-20)
    fin = df.iloc[-1]
    F_seco = sum(float(fin[k]) for k in ["FC2H6", "FC2H4", "FH2", "FC3H8", "FCH4", "FC3H6", "FC2H2", "FC4H6"])
    res = balance_azufre(e["FeH"], PM_carga, F_seco,
                         entradas_usuario.get("azufrados_carga_ppmmol"),
                         entradas_usuario.get("dmds_ppm", 0.0))
    ref = entradas_usuario.get("dmds_ppm_referencia")
    res["factor_coque"] = factor_coque_dmds(entradas_usuario.get("dmds_ppm"), ref)
    res["factor_CO"] = factor_co_dmds(entradas_usuario.get("dmds_ppm"), ref)
    res["CO_estimado_pctmol"] = CO_DISENO_PCTMOL * res["factor_CO"]
    return res
