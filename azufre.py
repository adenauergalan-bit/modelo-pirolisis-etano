# -*- coding: utf-8 -*-
"""
Azufrados y DMDS en la pirólisis de etano  —  VERSIÓN PROVISIONAL (diciembre 2026)

Carga y destino del DMDS calibrados con muestras ICP de planta (ago-sep 2022); el efecto
sobre el coque y el CO sigue siendo de literatura.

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
# Azufrados de la carga [ppm mol]. Base: muestras ICP ago-sep 2022 de las corrientes
# etano-etileno de UOP I y UOP II que cargan a Etileno II (13 muestras; promedio con N.D. = 0,
# convertido de ppm masa a ppm mol con PM de carga ~29.6). Turboexpander: COS ~0.2 ppm masa.
# Los tiofenos incluyen tiofeno + trimetiltiofeno.
CARGA_AZUFRADOS_DEFECTO_PPMMOL = {
    "H2S": 1.2,        # 1.36 ppm masa (máx 4.3)
    "COS": 0.05,       # 0.03-0.2 ppm masa
    "CS2": 0.0,        # N.D. en la carga
    "CH3SH": 0.0,      # N.D. en la carga (sí aparece en el lado frío de UOP I aguas arriba)
    "C2H5SH": 0.0,     # N.D.
    "DEDS": 0.02,      # dietildisulfuro 0.09 ppm masa (máx 1.2)
    "Tiofeno": 0.06,   # tiofeno 0.09 + trimetiltiofeno 0.14 ppm masa
}

ESPECIES_S = ["H2S", "COS", "CS2", "CH3SH", "C2H5SH", "DEDS", "Tiofeno", "DMDS"]
ATOMOS_S = {"H2S": 1, "COS": 1, "CS2": 2, "CH3SH": 1, "C2H5SH": 1, "DEDS": 2, "Tiofeno": 1, "DMDS": 2}
PM_S = {"H2S": 34.08, "COS": 60.07, "CS2": 76.14, "CH3SH": 48.11, "C2H5SH": 62.13,
        "DEDS": 122.25, "Tiofeno": 84.14, "DMDS": 94.20}
PM_DMDS = 94.20   # CH3-S-S-CH3

# Destino del azufre en el serpentín (fracción de átomos de S que sale como cada especie).
# DMDS: calibrado con 6 muestras del gas de pirólisis a la salida de la T-4100 (ago-sep 2022):
#   98.2 % H2S, 0.9 % CH3SH, 0.6 % C2H5SH, 0.1 % CS2, 0.2 % tiofeno; COS N.D.
#   El tiofeno y el CS2 se FORMAN en el horno (la carga casi no los trae).
# Resto de especies: supuestos de literatura (poca masa en la carga, no se pueden calibrar).
DESTINO_S = {
    "H2S":     {"H2S": 1.00},
    "DMDS":    {"H2S": 0.982, "CH3SH": 0.009, "C2H5SH": 0.006, "CS2": 0.001, "Tiofeno": 0.002},
    "DEDS":    {"H2S": 0.97, "C2H5SH": 0.02, "CH3SH": 0.01},
    "CH3SH":   {"H2S": 0.95, "CH3SH": 0.04, "CS2": 0.01},
    "C2H5SH":  {"H2S": 0.97, "CH3SH": 0.02, "CS2": 0.01},
    "COS":     {"COS": 0.50, "H2S": 0.50},
    "CS2":     {"CS2": 0.70, "H2S": 0.25, "COS": 0.05},
    "Tiofeno": {"Tiofeno": 0.90, "H2S": 0.10},
}
ESPECIES_SALIDA = ["H2S", "COS", "CS2", "CH3SH", "C2H5SH", "Tiofeno"]

# Dosis de DMDS equivalente estimada en planta (ago-sep 2022): el gas de pirólisis a la
# salida de la T-4100 trae ~125 ppm masa de S (130 ppm masa de H2S); la carga aporta ~1.5.
# => ~180 ppm masa de DMDS sobre la carga de hidrocarburo. PROVISIONAL: confirmar con el
# caudal real de inyección (parte del H2S puede quedar en el agua de quench).
DMDS_PPM_PLANTA_ESTIMADO = 180.0

# Efecto relativo de la dosis de DMDS (ppm masa sobre la carga) sobre la velocidad de coque
# y sobre el CO. Curvas de Darvishi et al. (2023), banco de etano a 845 °C.
# Provisional: el mínimo real depende de la metalurgia y del estado del tubo (Wang et al.
# 2008 lo encuentran cerca de 2 ppm en piloto). Se usa SOLO en forma relativa.
DMDS_PPM_CURVA = np.array([0.0, 10.0, 20.0, 50.0, 75.0, 111.0, 150.0])
COQUE_RELATIVO = np.array([82.88, 58.98, 8.84, 14.43, 17.59, 18.13, 30.21])   # mg/m2.s
CO_RELATIVO = np.array([11366.0, 400.0, 2114.0, 2591.0, 2994.0, 4019.0, 6252.0])  # ppm masa

# CO del efluente. Data sheet de diseño: 0.10 % mol (1000 ppm). Planta 2022: 30-80 ppm mol en
# la entrada del R-4100A (informe de operación sept. 2022; el CO no se retira en el lavado
# cáustico), con la dosis de DMDS estimada de ~180 ppm. Se usa 55 ppm como referencia.
CO_DISENO_PCTMOL = 0.10
CO_PLANTA_PPMMOL = 55.0


def _interp_log(x, xs, ys):
    """Interpolación lineal en log(y), acotada al rango de la curva."""
    x = float(np.clip(x, xs[0], xs[-1]))
    return float(np.exp(np.interp(x, xs, np.log(ys))))


# Mientras la curva no se calibre con corridas de planta, el factor se limita a este rango
# para no prometer cambios de duración de corrida mayores que lo que se puede sustentar.
FACTOR_COQUE_MIN, FACTOR_COQUE_MAX = 0.5, 2.0


def factor_coque_dmds(dmds_ppm, dmds_ppm_referencia=None):
    """
    Factor sobre la velocidad de coque por cambiar la dosis de DMDS respecto a la dosis
    con la que se calibró el modelo. Sin dosis de referencia devuelve 1. Acotado a
    [FACTOR_COQUE_MIN, FACTOR_COQUE_MAX].
    """
    if dmds_ppm_referencia is None or dmds_ppm is None:
        return 1.0
    f = _interp_log(dmds_ppm, DMDS_PPM_CURVA, COQUE_RELATIVO) / \
        _interp_log(dmds_ppm_referencia, DMDS_PPM_CURVA, COQUE_RELATIVO)
    return float(np.clip(f, FACTOR_COQUE_MIN, FACTOR_COQUE_MAX))


def factor_co_dmds(dmds_ppm, dmds_ppm_referencia=None):
    if dmds_ppm_referencia is None or dmds_ppm is None:
        return 1.0
    return _interp_log(dmds_ppm, DMDS_PPM_CURVA, CO_RELATIVO) / \
        _interp_log(dmds_ppm_referencia, DMDS_PPM_CURVA, CO_RELATIVO)


def balance_azufre(FeH_g_s, PM_carga_g_mol, F_salida_mol_s, azufrados_carga_ppmmol=None,
                   dmds_ppm=0.0, masa_gas_seco_g_s=None):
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
    masa_gas = (FeH_g_s if masa_gas_seco_g_s is None else masa_gas_seco_g_s)
    ppm_masa = {k: 1e6 * v * PM_S[k] / max(masa_gas, 1e-20) for k, v in salida.items()}
    return {
        "entrada_mol_s": entrada,
        "salida_mol_s": salida,
        "salida_ppmmol": ppm,
        "salida_ppmmasa": ppm_masa,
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
            "Efluente ppm masa (gas seco)": resultado["salida_ppmmasa"][k],
            "Azufre g/h": mol * ATOMOS_S.get(k, 1) * 32.06 * 3600.0,
        })
    return pd.DataFrame(filas)


def resumen_desde_modelo(df, e, entradas_usuario):
    """Balance de azufre y CO estimado a partir de la solución del serpentín."""
    F_carga = sum(e["FM" + k] for k in ["C2H6", "C2H4", "H2", "C3H8", "CH4", "C3H6", "C2H2", "C4H6"])
    PM_carga = e["FeH"] / max(F_carga, 1e-20)
    fin = df.iloc[-1]
    F_seco = sum(float(fin[k]) for k in ["FC2H6", "FC2H4", "FH2", "FC3H8", "FCH4", "FC3H6", "FC2H2", "FC4H6"])
    PM = {"FC2H6": 30.07, "FC2H4": 28.05, "FH2": 2.0, "FC3H8": 44.1, "FCH4": 16.04,
          "FC3H6": 42.08, "FC2H2": 26.04, "FC4H6": 54.09}
    masa_seca = sum(float(fin[k]) * PM[k] for k in PM)
    res = balance_azufre(e["FeH"], PM_carga, F_seco,
                         entradas_usuario.get("azufrados_carga_ppmmol"),
                         entradas_usuario.get("dmds_ppm", 0.0), masa_seca)
    ref = entradas_usuario.get("dmds_ppm_referencia")
    res["factor_coque"] = factor_coque_dmds(entradas_usuario.get("dmds_ppm"), ref)
    # CO: relativo a la condición de planta 2022 (~55 ppm con ~180 ppm de DMDS)
    res["factor_CO"] = factor_co_dmds(entradas_usuario.get("dmds_ppm", 0.0), DMDS_PPM_PLANTA_ESTIMADO)
    res["CO_estimado_ppmmol"] = CO_PLANTA_PPMMOL * res["factor_CO"]
    return res
