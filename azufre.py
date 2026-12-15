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
DENSIDAD_DMDS_KG_L = 1.0625   # DMDS puro a 20 °C (la planta lo reporta en L/h por horno)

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
# => ~180 ppm masa de DMDS sobre la carga de hidrocarburo (operación típica: 2 hornos en servicio
# con la misma dosis y 1 en stand by, cuyo vapor condensa en el quench). PROVISIONAL: confirmar con el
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


def tabla_azufre(resultado, n_serpentines=4):
    """DataFrame legible del balance (ppm en gas seco; g/h de S por serpentín y por horno)."""
    import pandas as pd
    filas = []
    for k in ESPECIES_SALIDA:
        mol = resultado["salida_mol_s"][k]
        filas.append({
            "Especie": k,
            "Efluente ppm mol (gas seco)": resultado["salida_ppmmol"][k],
            "Efluente ppm masa (gas seco)": resultado["salida_ppmmasa"][k],
            "Azufre g/h por serpentín": mol * ATOMOS_S.get(k, 1) * 32.06 * 3600.0,
            "Azufre g/h por horno": n_serpentines * mol * ATOMOS_S.get(k, 1) * 32.06 * 3600.0,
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


# -----------------------------------------------------------------------------
# DOSIS ÓPTIMA Y SEGURA DE DMDS  —  PRIMERA VERSIÓN (criterios provisionales)
# -----------------------------------------------------------------------------
# Idea: la dosis óptima es la MENOR dosis que mantiene pasivado el serpentín aun cuando la
# carga traiga poco azufre, sin pasar los límites aguas abajo cuando la carga traiga mucho.
#   - Mínimo (coque/CO): azufre "activo" que entra al serpentín >= S_ACTIVO_MIN_PPMW (ppm masa de
#     S sobre la carga de HC), evaluado con la carga en el extremo BAJO del rango de azufrados.
#     Activo = fracción del S de cada especie que se descompone a H2S en el serpentín (DESTINO_S).
#     Darvishi 2023: mínimo de coque cerca de 20 ppm de DMDS (~14 ppm S); se toma 20 ppm S
#     con margen. PROVISIONAL.
#   - Máximos (evaluados con la carga en el extremo ALTO del rango):
#       * CS2 + tiofeno que el DMDS agrega en la entrada del R-4100A (pasan el lavado cáustico
#         y envenenan el Pd). Planta ago-sep 2022: ~1.85 ppm masa con ~180 ppm de DMDS,
#         condición asociada a la desactivación. El modelo da el efluente de la T-4100; se escala
#         a la entrada del R-4100A con FACTOR_R4100A (medido/modelo en 2022). Límite provisional
#         0.5 ppm masa. Se limita SOLO lo que aporta el DMDS: el tiofeno de la carga pasa el
#         horno casi sin cambio y no se controla con la dosis; si la carga sola supera el límite
#         total se avisa aparte (es un problema de la carga, no de la dosificación).
#       * CO estimado en la entrada del R-4100A <= CO_MAX_PPMMOL (provisional 60 ppm).
#       * H2S a la salida de la T-4100 <= H2S_MAX_PPMW (carga a la torre cáustica; provisional
#         200 ppm masa; la planta operó en ~130).
#   - Se recomienda el mínimo robusto más un margen de seguridad, si cabe en la ventana.
CRITERIOS_DOSIS_DEFECTO = {
    "S_activo_min_ppmw": 20.0,
    "margen_seguridad": 0.20,          # +20 % sobre el mínimo robusto
    "CS2_tiofeno_DMDS_max_ppmw": 0.5,   # aporte del DMDS en la entrada del R-4100A
    "CS2_tiofeno_total_aviso_ppmw": 0.5, # aviso si la carga sola lo supera
    "CO_max_ppmmol": 60.0,
    "H2S_max_ppmw": 200.0,
    "rango_carga": (0.0, 3.0),         # multiplicador de los azufrados de la carga (bajo, alto)
}
# Entrada R-4100A medida 2022 (CS2 0.74 + tiofeno 1.11 = 1.85 ppm masa) / efluente del modelo
# con ~180 ppm de DMDS y la carga promedio (CS2 0.15 + tiofeno 0.79 = 0.94 ppm masa).
# La corriente se concentra al retirar agua, C3+ y H2S antes del reactor de acetileno.
FACTOR_R4100A = 1.85 / 0.94


def _actividad_especie(esp):
    """Fracción del azufre de la especie que queda como H2S (azufre activo para pasivar)."""
    return DESTINO_S[esp].get("H2S", 0.0)


def s_activo_ppmw(FeH_g_s, PM_carga_g_mol, azufrados_carga_ppmmol, dmds_ppm):
    """Azufre activo que entra al serpentín [ppm masa de S sobre la carga de HC]."""
    F_carga = FeH_g_s / PM_carga_g_mol
    g_s = 0.0
    for esp, ppm in azufrados_carga_ppmmol.items():
        if esp in DESTINO_S and esp != "DMDS":
            g_s += ppm * 1e-6 * F_carga * ATOMOS_S[esp] * 32.06 * _actividad_especie(esp)
    g_s += dmds_ppm * 1e-6 * FeH_g_s / PM_DMDS * 2 * 32.06 * _actividad_especie("DMDS")
    return 1e6 * g_s / FeH_g_s


def _escalar_carga(azufrados, mult):
    return {k: v * mult for k, v in azufrados.items()}


def evaluar_dosis(dmds_ppm, FeH_g_s, PM_carga_g_mol, F_seco_mol_s, masa_seca_g_s,
                  azufrados_carga_ppmmol):
    """Indicadores de una dosis con una carga dada."""
    b = balance_azufre(FeH_g_s, PM_carga_g_mol, F_seco_mol_s, azufrados_carga_ppmmol,
                       dmds_ppm, masa_seca_g_s)
    pm = b["salida_ppmmasa"]
    return {
        "S_activo_ppmw": s_activo_ppmw(FeH_g_s, PM_carga_g_mol, azufrados_carga_ppmmol, dmds_ppm),
        "H2S_ppmw": pm["H2S"],
        "CS2_tiofeno_R4100A_ppmw": (pm["CS2"] + pm["Tiofeno"]) * FACTOR_R4100A,
        "CO_ppmmol": CO_PLANTA_PPMMOL * factor_co_dmds(dmds_ppm, DMDS_PPM_PLANTA_ESTIMADO),
    }


def dosis_optima(FeH_g_s, PM_carga_g_mol, F_seco_mol_s, masa_seca_g_s,
                 azufrados_carga_ppmmol=None, criterios=None, dmds_real_ppm=None,
                 dosis_max_busqueda=500.0, paso=0.5):
    """
    Dosis de DMDS óptima pero segura [ppm masa sobre la carga de HC].

    Busca en una malla de dosis la ventana segura: dosis que cumplen el mínimo de azufre activo
    con la carga en su extremo bajo y todos los máximos con la carga en su extremo alto.
    Recomienda el mínimo de la ventana más el margen (sin salir de la ventana).

    Devuelve dict con ventana, dosis recomendada, restricción que manda en cada lado,
    indicadores en la dosis recomendada y en la real (si se da), y un aviso si no hay ventana.
    """
    crit = dict(CRITERIOS_DOSIS_DEFECTO)
    if criterios:
        crit.update(criterios)
    base = dict(CARGA_AZUFRADOS_DEFECTO_PPMMOL)
    if azufrados_carga_ppmmol:
        base.update(azufrados_carga_ppmmol)
    bajo, alto = crit["rango_carga"]
    carga_baja, carga_alta = _escalar_carga(base, bajo), _escalar_carga(base, alto)
    args = (FeH_g_s, PM_carga_g_mol, F_seco_mol_s, masa_seca_g_s)

    def cumple_min(d):
        return evaluar_dosis(d, *args, carga_baja)["S_activo_ppmw"] >= crit["S_activo_min_ppmw"]

    cs2t_carga_alta = evaluar_dosis(0.0, *args, carga_alta)["CS2_tiofeno_R4100A_ppmw"]

    def fallas_max(d):
        ev = evaluar_dosis(d, *args, carga_alta)
        fallas = []
        if ev["CS2_tiofeno_R4100A_ppmw"] - cs2t_carga_alta > crit["CS2_tiofeno_DMDS_max_ppmw"]:
            fallas.append("CS2 + tiofeno que agrega el DMDS en la entrada del R-4100A")
        if ev["CO_ppmmol"] > crit["CO_max_ppmmol"]:
            fallas.append("CO en la entrada del R-4100A")
        if ev["H2S_ppmw"] > crit["H2S_max_ppmw"]:
            fallas.append("H2S a la torre cáustica")
        return fallas

    # Ventana segura = primer tramo continuo de dosis que cumplen mínimo y máximos.
    malla = np.arange(0.0, dosis_max_busqueda + paso / 2, paso)
    d_min = d_max = limita_max = None
    for d in malla:
        ok_min, f = cumple_min(d), fallas_max(d)
        if d_min is None:
            if ok_min and not f:
                d_min = d_max = float(d)
            continue
        if f:
            limita_max = ", ".join(f)
            break
        d_max = float(d)
    if d_min is not None and limita_max is None:
        limita_max = f"límite de búsqueda ({dosis_max_busqueda:.0f} ppm)"

    res = {"criterios": crit, "dosis_min_ppm": d_min, "dosis_max_ppm": d_max,
           "restriccion_max": limita_max, "factor_R4100A": FACTOR_R4100A,
           "CS2_tiofeno_R4100A_solo_carga_alta_ppmw": cs2t_carga_alta}
    avisos = []
    if cs2t_carga_alta > crit["CS2_tiofeno_total_aviso_ppmw"]:
        avisos.append(f"Con la carga en el extremo alto, la carga sola lleva {cs2t_carga_alta:.2f} ppm masa de "
                      "CS2 + tiofeno a la entrada del R-4100A (sobre el límite), sin importar la dosis de DMDS.")
    if d_min is None:
        res["dosis_recomendada_ppm"] = None
        avisos.append("No hay ventana segura con estos criterios y este rango de azufrados en la carga: "
                      "el mínimo para pasivar choca con los máximos aguas abajo.")
    else:
        rec = math.ceil(d_min * (1.0 + crit["margen_seguridad"]) / paso) * paso
        if rec > d_max:
            avisos.append("El margen de seguridad no cabe completo en la ventana.")
            rec = d_max
        res["dosis_recomendada_ppm"] = float(rec)
        res["en_recomendada_carga_baja"] = evaluar_dosis(rec, *args, carga_baja)
        res["en_recomendada_carga_alta"] = evaluar_dosis(rec, *args, carga_alta)
    res["avisos"] = avisos
    if dmds_real_ppm is not None:
        res["dosis_real_ppm"] = float(dmds_real_ppm)
        res["en_real_carga_promedio"] = evaluar_dosis(dmds_real_ppm, *args, base)
        dentro = (d_min is not None and d_max is not None and d_min <= dmds_real_ppm <= d_max)
        res["real_dentro_ventana"] = dentro
        if res.get("dosis_recomendada_ppm"):
            res["factor_coque_recomendada_vs_real"] = factor_coque_dmds(
                res["dosis_recomendada_ppm"], dmds_real_ppm)
    return res


def dmds_kg_h_a_ppm(dmds_kg_h, FeH_total_kg_h):
    """Caudal de DMDS [kg/h] a ppm masa sobre la carga de HC que recibe ese caudal [kg/h]."""
    return 1e6 * dmds_kg_h / max(FeH_total_kg_h, 1e-20)


def dmds_ppm_a_kg_h(dmds_ppm, FeH_total_kg_h):
    return dmds_ppm * 1e-6 * FeH_total_kg_h


def dosis_optima_desde_modelo(df, e, entradas_usuario, criterios=None):
    """dosis_optima usando la solución del serpentín (flujos de salida y carga del caso)."""
    F_carga = sum(e["FM" + k] for k in ["C2H6", "C2H4", "H2", "C3H8", "CH4", "C3H6", "C2H2", "C4H6"])
    PM_carga = e["FeH"] / max(F_carga, 1e-20)
    fin = df.iloc[-1]
    PM = {"FC2H6": 30.07, "FC2H4": 28.05, "FH2": 2.0, "FC3H8": 44.1, "FCH4": 16.04,
          "FC3H6": 42.08, "FC2H2": 26.04, "FC4H6": 54.09}
    F_seco = sum(float(fin[k]) for k in PM)
    masa_seca = sum(float(fin[k]) * PM[k] for k in PM)
    return dosis_optima(e["FeH"], PM_carga, F_seco, masa_seca,
                        entradas_usuario.get("azufrados_carga_ppmmol"), criterios,
                        entradas_usuario.get("dmds_ppm"))


# -----------------------------------------------------------------------------
# PERFILES A LO LARGO DEL SERPENTÍN  —  cinética simplificada (provisional)
# -----------------------------------------------------------------------------
# El balance de arriba solo da la salida. Para ver cómo evolucionan el DMDS y los azufrados en z
# se usa un esquema global de dos pasos, de primer orden (las especies están a nivel de ppm y no
# afectan la cinética principal), integrado sobre el perfil T(z) y el tiempo de residencia del
# modelo:
#   1) DMDS -> 2 CH3SH            k1 = A1·exp(-Ea1/RT)
#      Ajuste a las constantes de primer orden medidas por Vandeputte, Reyniers y Marin (UGent)
#      a 600-700 K y 0.1 bar (8.1e-4 s-1 a 600 K, 0.18 s-1 a 700 K). Extrapolado a T de horno.
#   2) CH3SH -> H2S (+ C2H5SH, CS2, tiofeno en la proporción medida a la salida de la T-4100)
#      k2 = A2·exp(-Ea2/RT); Ea2 supuesto 250 kJ/mol (ruptura C-S asistida por radicales);
#      A2 se ajusta para que a la salida quede el 0.9 % del S del DMDS como CH3SH (planta 2022).
# Los azufrados de la carga siguen la misma "historia térmica" que el paso 2: su conversión en z
# es 1-(1-X_salida)^(I(z)/I(L)), con I = ∫k2 dt, y X_salida tomado de DESTINO_S.
A1_DMDS = 2.1e13      # s-1
EA1_DMDS = 188.6e3    # J/mol
EA2_CH3SH = 250.0e3   # J/mol (supuesto)
R_GAS = 8.314


def _tiempo_residencia(df, e):
    """Tiempo acumulado de residencia [s] a lo largo del serpentín."""
    cols = ["FC2H6", "FC2H4", "FH2", "FC3H8", "FCH4", "FC3H6", "FC2H2", "FC4H6", "FC", "FH2O"]
    FT = df[cols].sum(axis=1).to_numpy()
    T = df["T_K"].to_numpy()
    P = df["P_Pa"].to_numpy()
    z = df["z_m"].to_numpy()
    d_int = e["d"] * (1.0 - df["Reduccion_diam_pct"].to_numpy() / 100.0) if "Reduccion_diam_pct" in df else e["d"]
    A = math.pi * np.asarray(d_int) ** 2 / 4.0
    v = FT * R_GAS * T / (P * A)
    inv_v = 1.0 / np.maximum(v, 1e-9)
    t = np.concatenate([[0.0], np.cumsum(0.5 * (inv_v[1:] + inv_v[:-1]) * np.diff(z))])
    return t, v


def _integral_k(t, T, A, Ea):
    k = A * np.exp(-Ea / (R_GAS * T))
    return np.concatenate([[0.0], np.cumsum(0.5 * (k[1:] + k[:-1]) * np.diff(t))])


def _dmds_dos_pasos(t, T, A2):
    """Fracciones de S del DMDS como DMDS, CH3SH y convertido por el paso 2, en cada punto."""
    k1 = A1_DMDS * np.exp(-EA1_DMDS / (R_GAS * T))
    k2 = A2 * np.exp(-EA2_CH3SH / (R_GAS * T))
    x_d, x_m, x_c = [1.0], [0.0], [0.0]
    for i in range(1, len(t)):
        dt = t[i] - t[i - 1]
        a, b = 0.5 * (k1[i] + k1[i - 1]), 0.5 * (k2[i] + k2[i - 1])
        d_new = x_d[-1] * math.exp(-a * dt)
        formado = x_d[-1] - d_new
        # CH3SH: implícito en el paso (estable con pasos largos)
        m_new = (x_m[-1] + formado) * math.exp(-b * dt)
        x_c.append(x_c[-1] + (x_m[-1] + formado - m_new))
        x_d.append(d_new)
        x_m.append(m_new)
    return np.array(x_d), np.array(x_m), np.array(x_c)


def ajustar_A2(t, T, fraccion_CH3SH_salida=None):
    """A2 tal que a la salida quede la fracción medida de S del DMDS como CH3SH."""
    from scipy.optimize import brentq
    objetivo = DESTINO_S["DMDS"]["CH3SH"] if fraccion_CH3SH_salida is None else fraccion_CH3SH_salida
    f = lambda logA: _dmds_dos_pasos(t, T, 10.0 ** logA)[1][-1] - objetivo
    return 10.0 ** brentq(f, 5.0, 25.0)


def perfiles_azufre(df, e, entradas_usuario):
    """
    Perfiles a lo largo de z de DMDS y azufrados (ppm mol en gas seco, sin vapor).
    Devuelve (DataFrame, info) con columnas z_m, t_ms y una por especie.
    """
    import pandas as pd
    t, v = _tiempo_residencia(df, e)
    T = df["T_K"].to_numpy()
    A2 = ajustar_A2(t, T)
    x_d, x_m, x_c = _dmds_dos_pasos(t, T, A2)
    I2 = _integral_k(t, T, A2, EA2_CH3SH)
    prog = I2 / max(I2[-1], 1e-30)

    carga = dict(CARGA_AZUFRADOS_DEFECTO_PPMMOL)
    if entradas_usuario.get("azufrados_carga_ppmmol"):
        carga.update(entradas_usuario["azufrados_carga_ppmmol"])
    F_carga = sum(e["FM" + k] for k in ["C2H6", "C2H4", "H2", "C3H8", "CH4", "C3H6", "C2H2", "C4H6"])
    FeH = e["FeH"]
    dmds_ppm = entradas_usuario.get("dmds_ppm", 0.0) or 0.0

    seco = ["FC2H6", "FC2H4", "FH2", "FC3H8", "FCH4", "FC3H6", "FC2H2", "FC4H6"]
    F_seco = df[seco].sum(axis=1).to_numpy()

    n = len(t)
    S = {k: np.zeros(n) for k in ESPECIES_SALIDA + ["DMDS", "DEDS"]}   # mol/s de átomos de S

    # DMDS
    S_dmds = dmds_ppm * 1e-6 * FeH / PM_DMDS * 2.0
    S["DMDS"] += S_dmds * x_d
    S["CH3SH"] += S_dmds * x_m
    dest = DESTINO_S["DMDS"]
    resto = 1.0 - dest["CH3SH"]
    for prod in ["H2S", "C2H5SH", "CS2", "Tiofeno"]:
        S[prod] += S_dmds * x_c * dest.get(prod, 0.0) / resto

    # Azufrados de la carga: conversión con la historia térmica del paso 2
    for esp, ppm in carga.items():
        if esp not in DESTINO_S or esp == "DMDS":
            continue
        S0 = ppm * 1e-6 * F_carga * ATOMOS_S[esp]
        sin_reaccionar = DESTINO_S[esp].get(esp, 0.0)
        frac_rest = (sin_reaccionar ** prog) if sin_reaccionar > 0 else (1.0 - prog)
        if esp in S:
            S[esp] += S0 * frac_rest
        convertido = 1.0 - frac_rest
        otros = {p: f for p, f in DESTINO_S[esp].items() if p != esp}
        tot = sum(otros.values())
        for prod, f in otros.items():
            S[prod] += S0 * convertido * f / max(tot, 1e-30)

    out = pd.DataFrame({"z_m": df["z_m"].to_numpy(), "t_ms": 1000.0 * t})
    for k in ["DMDS", "DEDS"] + ESPECIES_SALIDA:
        mol = S[k] / ATOMOS_S.get(k, 1)
        out[k] = 1e6 * mol / np.maximum(F_seco, 1e-20)
    k1 = A1_DMDS * np.exp(-EA1_DMDS / (R_GAS * T))
    i99 = int(np.argmax(x_d < 0.01)) if (x_d < 0.01).any() else None
    info = {"A2": A2, "tiempo_residencia_ms": 1000.0 * t[-1],
            "z_DMDS_99pct_m": float(df["z_m"].iloc[i99]) if i99 is not None else None,
            "T_DMDS_99pct_K": float(T[i99]) if i99 is not None else None,
            "k1_entrada_s": float(k1[0])}
    return out, info


def fig_perfiles_azufre(perf, info=None):
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7, 4.2))
    estilos = {"DMDS": "-", "H2S": "-", "CH3SH": "--", "C2H5SH": "--", "CS2": ":", "Tiofeno": ":", "COS": "-."}
    for k, ls in estilos.items():
        y = perf[k].to_numpy()
        if y.max() > 1e-4:
            ax.plot(perf["z_m"], np.maximum(y, 1e-4), ls, label=k, lw=1.8)
    ax.set_yscale("log")
    ax.set_ylim(1e-3, None)
    ax.set_xlabel("Longitud del serpentín z [m]")
    ax.set_ylabel("ppm mol en gas seco")
    ax.set_title("DMDS y azufrados a lo largo del serpentín (provisional)")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(ncol=4, fontsize=8)
    if info and info.get("z_DMDS_99pct_m") is not None:
        ax.axvline(info["z_DMDS_99pct_m"], color="gray", lw=0.8)
    fig.tight_layout()
    return fig
