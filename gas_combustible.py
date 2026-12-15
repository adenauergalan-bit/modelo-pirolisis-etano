# -*- coding: utf-8 -*-
"""
Consumo de gas combustible del horno y su costo, con desglose por causa.

Idea (Adena, 2026-12-14): cuando se acople la zona radiante con la convectiva, el
consumo teórico optimizado será la LÍNEA BASE. Todo lo que se queme por encima se
atribuye a causas: exceso de O2, capa de coque, disminución de conversión (más
reciclo), y otras que se irán agregando.

Mientras la zona radiante no esté acoplada:
- El calor absorbido por los serpentines sale del modelo del reactor (qz).
- La eficiencia de la cámara radiante se calcula con un balance de energía simple de la
  cámara: el combustible (PCI) más el calor sensible del aire entran; los humos salen a la
  temperatura de puente (bridgewall, tope de la cámara); hay una pérdida por paredes.
  Con los datos de diseño KTI (gas 97 % CH4, 15 % de exceso de aire, humos a 2080 °F)
  este balance da la eficiencia de diseño de la cámara (40,2 %).
- El efecto del coque sobre la eficiencia (tubos más calientes → humos más calientes)
  necesita el modelo radiante acoplado. Queda como gancho: la temperatura de puente puede
  variar con el día de corrida (argumento T_puente_por_dia).

Desglose del exceso sobre la línea base, por día de corrida (en MMBtu/h de PCI):
    total(t) = Q(t)/η_real(t)
    base(t)  = [Q0 / (η_opt0 · P0)] · P(t)        (consumo específico del día 0, limpio y con O2 óptimo)
    exceso de O2                 = Q/η_real − Q/η_opt(t)
    coque, eficiencia radiante   = Q/η_opt(t) − Q/η_opt0          (gancho: T de puente)
    menor conversión/selectividad = (Q − Q0·P/P0)/η_opt0          (más calor absorbido por t de etileno:
                                                                    el calor se va en etano que vuelve por
                                                                    reciclo y en subproductos)
    separación del reciclo (gancho) = e_sep · (R − R0·P/P0)        (energía de torres por etano reciclado extra)
    total − base = suma de las causas
donde Q es el calor absorbido, P el etileno neto y R el etano reciclado.
"""

import math

import numpy as np

# --------------------------------------------------------------------------------------
# Datos de componentes
# --------------------------------------------------------------------------------------
# PCI a 25 °C [kJ/mol], agua como vapor; S → SO2
PCI_KJ_MOL = {
    "CH4": 802.3, "C2H6": 1428.6, "C2H4": 1323.0, "C3H8": 2043.1, "C3H6": 1926.4,
    "C4H10": 2657.3, "H2": 241.8, "CO": 283.0, "H2S": 518.0,
    "CO2": 0.0, "N2": 0.0, "O2": 0.0, "H2O": 0.0,
}
# Átomos (C, H, S, O) por molécula
ATOMOS = {
    "CH4": (1, 4, 0, 0), "C2H6": (2, 6, 0, 0), "C2H4": (2, 4, 0, 0), "C3H8": (3, 8, 0, 0),
    "C3H6": (3, 6, 0, 0), "C4H10": (4, 10, 0, 0), "H2": (0, 2, 0, 0), "CO": (1, 0, 0, 1),
    "H2S": (0, 2, 1, 0), "CO2": (1, 0, 0, 2), "N2": (0, 0, 0, 0), "O2": (0, 0, 0, 2),
    "H2O": (0, 2, 0, 1),
}
PM = {
    "CH4": 16.043, "C2H6": 30.069, "C2H4": 28.054, "C3H8": 44.096, "C3H6": 42.080,
    "C4H10": 58.122, "H2": 2.016, "CO": 28.010, "H2S": 34.081, "CO2": 44.010,
    "N2": 28.014, "O2": 31.999, "H2O": 18.015, "Ar": 39.948, "SO2": 64.066,
}
# Capacidad calorífica de gases ideales, Cp/R = A + B T + D / T² (Smith-Van Ness-Abbott, tabla C.1)
CP_GAS = {
    "N2": (3.280, 0.593e-3, 0.040e5),
    "O2": (3.639, 0.506e-3, -0.227e5),
    "CO2": (5.457, 1.045e-3, -1.157e5),
    "H2O": (3.470, 1.450e-3, 0.121e5),
    "SO2": (5.699, 0.801e-3, -1.015e5),
    "Ar": (2.500, 0.0, 0.0),
}
R_KJ = 8.314462618e-3   # kJ/mol·K
T_REF_K = 298.15

# Aire seco (% mol)
AIRE_SECO = {"N2": 0.7809, "O2": 0.2095, "Ar": 0.0093, "CO2": 0.0003}

# Gas combustible de diseño KTI (% vol): N2 1,1; O2 0,2; CH4 97,4; C2H6 1,3
GAS_DISENO_KTI = {"CH4": 97.4, "C2H6": 1.3, "N2": 1.1, "O2": 0.2}

# Condiciones de diseño de la cámara radiante (hoja KTI por celda)
T_PUENTE_DISENO_F = 2080.0      # humos al tope de la cámara
EXCESO_AIRE_DISENO = 0.15
EFICIENCIA_RADIANTE_DISENO = 0.402
PERDIDA_PAREDES_DEFECTO = 0.015  # fracción del PCI; con ella el balance da ~40 % en diseño

BTU_POR_KJ = 0.947817
LB_POR_KG = 2.20462262
SERPENTINES_POR_HORNO = 4        # ver hornos-diseno: la carga DCS de un horno va a 4 serpentines


def F_a_K(T_F):
    return (T_F - 32.0) * 5.0 / 9.0 + 273.15


def _h_sensible(especie, T_K):
    """Entalpía sensible [kJ/mol] desde 25 °C hasta T."""
    A, B, D = CP_GAS[especie]
    T0 = T_REF_K
    return R_KJ * (A * (T_K - T0) + 0.5 * B * (T_K ** 2 - T0 ** 2) - D * (1.0 / T_K - 1.0 / T0))


def _normalizar(comp):
    tot = sum(v for v in comp.values() if v > 0)
    if tot <= 0:
        raise ValueError("La composición del gas combustible está vacía.")
    return {k: v / tot for k, v in comp.items() if v > 0}


# --------------------------------------------------------------------------------------
# Combustión
# --------------------------------------------------------------------------------------
def combustion(gas_combustible=None, exceso_aire=None, O2_humos_pct=None, base_O2="humeda",
               humedad_aire_frac_mol=0.02):
    """
    Combustión completa de 1 mol de gas combustible.

    Indique exceso_aire (fracción, 0.15 = 15 %) o el O2 medido en humos [% mol], en base
    húmeda (analizador in situ) o seca (extractivo). Devuelve los moles de aire y de humos
    por mol de combustible, la composición de humos, el PCI y el exceso de aire.
    """
    y = _normalizar(gas_combustible or GAS_DISENO_KTI)
    for k in y:
        if k not in ATOMOS:
            raise ValueError(f"Componente de gas combustible no reconocido: {k}")

    C = sum(y[k] * ATOMOS[k][0] for k in y)
    H = sum(y[k] * ATOMOS[k][1] for k in y)
    S = sum(y[k] * ATOMOS[k][2] for k in y)
    O = sum(y[k] * ATOMOS[k][3] for k in y)
    O2_esteq = C + H / 4.0 + S - O / 2.0          # mol O2 / mol combustible
    pci = sum(y[k] * PCI_KJ_MOL[k] for k in y)    # kJ/mol combustible
    pm = sum(y[k] * PM[k] for k in y)

    # Aire húmedo por mol de O2 que aporta
    w = humedad_aire_frac_mol
    aire_por_O2 = 1.0 / (AIRE_SECO["O2"] * (1.0 - w))

    def humos(ea):
        aire = O2_esteq * (1.0 + ea) * aire_por_O2
        seco = aire * (1.0 - w)
        n = {
            "CO2": C + seco * AIRE_SECO["CO2"],
            "H2O": H / 2.0 + aire * w,
            "SO2": S,
            "O2": O2_esteq * ea,
            "N2": y.get("N2", 0.0) + seco * AIRE_SECO["N2"],
            "Ar": seco * AIRE_SECO["Ar"],
        }
        return aire, n

    if exceso_aire is None:
        if O2_humos_pct is None:
            exceso_aire = EXCESO_AIRE_DISENO
        else:
            # O2 en humos es lineal en ea: O2 = ea·O2e ; total = n0 + ea·O2e·aire_por_O2·(…)
            x = O2_humos_pct / 100.0
            _, n0 = humos(0.0)
            _, n1 = humos(1.0)
            def total(n):
                t = sum(n.values())
                return t - n["H2O"] if base_O2 == "seca" else t
            t0, dt = total(n0), total(n1) - total(n0)
            # x·(t0 + ea·dt) = ea·O2e
            exceso_aire = x * t0 / (O2_esteq - x * dt)
            if exceso_aire < 0:
                raise ValueError("O2 en humos fuera de rango.")

    aire, n = humos(exceso_aire)
    n_tot = sum(n.values())
    comp = {k: 100.0 * v / n_tot for k, v in n.items()}
    seco = n_tot - n["H2O"]
    return {
        "exceso_aire": exceso_aire,
        "O2_humos_humedo_pct": 100.0 * n["O2"] / n_tot,
        "O2_humos_seco_pct": 100.0 * n["O2"] / seco,
        "aire_mol_por_mol": aire,
        "humos_mol_por_mol": n,
        "humos_comp_pct": comp,
        "PCI_kJ_mol": pci,
        "PCI_BTU_lb": pci / pm * BTU_POR_KJ * 1000.0 / LB_POR_KG,
        "PM_combustible": pm,
        "humedad_aire_frac_mol": w,
    }


def eficiencia_radiante(T_puente_F=T_PUENTE_DISENO_F, T_aire_F=86.0, perdida_paredes=PERDIDA_PAREDES_DEFECTO,
                        **kw_combustion):
    """
    Fracción del PCI que absorben los serpentines radiantes.

    Balance de la cámara: PCI + calor sensible del aire = calor a los tubos + entalpía de
    los humos a la temperatura de puente + pérdida por paredes.
    """
    comb = combustion(**kw_combustion)
    Tg = F_a_K(T_puente_F)
    Ta = F_a_K(T_aire_F)
    w = comb["humedad_aire_frac_mol"]
    aire = comb["aire_mol_por_mol"]
    h_aire = aire * ((1 - w) * (AIRE_SECO["N2"] * _h_sensible("N2", Ta) + AIRE_SECO["O2"] * _h_sensible("O2", Ta)
                                + AIRE_SECO["Ar"] * _h_sensible("Ar", Ta) + AIRE_SECO["CO2"] * _h_sensible("CO2", Ta))
                     + w * _h_sensible("H2O", Ta))
    h_humos = sum(nv * _h_sensible(k, Tg) for k, nv in comb["humos_mol_por_mol"].items())
    eta = (comb["PCI_kJ_mol"] + h_aire - h_humos) / comb["PCI_kJ_mol"] - perdida_paredes
    comb["eficiencia_radiante"] = eta
    comb["fraccion_humos"] = h_humos / comb["PCI_kJ_mol"]
    return comb


# --------------------------------------------------------------------------------------
# Costo y desglose por causa a lo largo del ciclo
# --------------------------------------------------------------------------------------
PARAMETROS_DEFECTO = {
    "gas_combustible": dict(GAS_DISENO_KTI),   # % mol
    "O2_humos_pct": 2.5,           # O2 medido (diseño KTI 2,5 % húmedo ≈ 15 % exceso de aire)
    "O2_optimo_pct": 1.5,          # O2 objetivo de la línea base (editable; confirmar con planta)
    "base_O2": "humeda",
    "T_puente_F": T_PUENTE_DISENO_F,
    "T_aire_F": 86.0,
    "humedad_aire_frac_mol": 0.02,
    "perdida_paredes": PERDIDA_PAREDES_DEFECTO,
    "precio_gas_por_MMBtu": 5.0,   # EJEMPLO en USD/MMBtu PCI; el precio de planta va como entrada (ver economia.py)
    "serpentines_por_horno": SERPENTINES_POR_HORNO,
    "recuperacion_reciclo": 1.0,
    # Gancho: energía de separación (torres, refrigeración) por tonelada de etano reciclado,
    # en MMBtu equivalentes de gas. 0 = no se contabiliza hasta tener el dato.
    "energia_separacion_MMBtu_t_reciclo": 0.0,
}

W_A_BTU_H = 3.412141633


def integrar_en_dias(tabla, columna, dia_fin=None):
    """Integral en días de una columna de la tabla del ciclo (trapecios), cortada en dia_fin."""
    d = tabla["Dia"].to_numpy(dtype=float)
    d_fin = d[-1] if dia_fin is None else min(float(dia_fin), d[-1])
    if len(d) < 2 or d_fin <= d[0]:
        return 0.0
    malla = np.linspace(d[0], d_fin, 400)
    v = np.interp(malla, d, tabla[columna].to_numpy(dtype=float))
    return float(np.sum(0.5 * (v[1:] + v[:-1]) * np.diff(malla)))


def costo_ciclo(tabla, parametros=None, T_puente_por_dia=None, linea_base_MMBtu_t=None, dia_fin=None):
    """
    Agrega a la tabla del ciclo (de ciclo.simular_ciclo) el consumo de gas por horno, la
    línea base y el desglose del exceso por causa. Devuelve (tabla_nueva, resumen).

    T_puente_por_dia: función día → T de puente [°F]. Gancho para el acople con la zona
                      radiante (efecto del coque sobre la eficiencia). None = constante.
    linea_base_MMBtu_t: consumo específico de la línea base [MMBtu PCI por t de etileno neto].
                        Gancho para el valor teórico optimizado del modelo acoplado.
                        None = día 0 de la corrida, tubos limpios y O2 óptimo.
    dia_fin: día de fin de corrida (resumen de simular_ciclo); los acumulados se cortan ahí.
    """
    p = dict(PARAMETROS_DEFECTO)
    p.update(parametros or {})
    n = p["serpentines_por_horno"]
    kw = dict(gas_combustible=p["gas_combustible"], base_O2=p["base_O2"],
              humedad_aire_frac_mol=p["humedad_aire_frac_mol"])

    def eta(dia, O2):
        Tb = T_puente_por_dia(dia) if T_puente_por_dia else p["T_puente_F"]
        return eficiencia_radiante(T_puente_F=Tb, T_aire_F=p["T_aire_F"], perdida_paredes=p["perdida_paredes"],
                                   O2_humos_pct=O2, **kw)

    t = tabla.copy()
    dia0 = t["Dia"].iloc[0]
    comb_real0 = eta(dia0, p["O2_humos_pct"])
    eta_opt0 = eta(dia0, p["O2_optimo_pct"])["eficiencia_radiante"]
    pci_btu_lb = comb_real0["PCI_BTU_lb"]

    Q = t["Calor_MW_serpentin"] * n * W_A_BTU_H            # MMBtu/h absorbidos por horno
    P = t["Etileno_neto_lb_h"] * n                         # lb/h de etileno neto por horno
    R = t["Etano_reciclo_lb_h"] * n
    Q0, P0, R0 = Q.iloc[0], P.iloc[0], R.iloc[0]

    eta_real = [eta(d, p["O2_humos_pct"])["eficiencia_radiante"] for d in t["Dia"]]
    eta_opt = [eta(d, p["O2_optimo_pct"])["eficiencia_radiante"] for d in t["Dia"]]
    t["Eficiencia_radiante_pct"] = [100.0 * x for x in eta_real]
    t["Calor_absorbido_MMBtu_h"] = Q
    t["Gas_quemado_MMBtu_h"] = Q / eta_real
    t["Gas_quemado_lb_h"] = t["Gas_quemado_MMBtu_h"] * 1e6 / pci_btu_lb
    t["Etileno_neto_t_d"] = P * 24.0 / 2204.62

    if linea_base_MMBtu_t is None:
        esp_base = Q0 / (eta_opt0 * P0 / 2204.62)           # MMBtu/t etileno
    else:
        esp_base = float(linea_base_MMBtu_t)
    base = esp_base * P / 2204.62
    t["Linea_base_MMBtu_h"] = base

    t["Exceso_O2_MMBtu_h"] = Q / eta_real - Q / eta_opt
    t["Coque_eficiencia_MMBtu_h"] = Q / eta_opt - Q / eta_opt0
    # En el modelo actual la conversión baja en la corrida porque el coque sube la presión
    # (misma COT, más presión → menos conversión); ese efecto del coque queda aquí.
    t["Menor_conversion_MMBtu_h"] = (Q - Q0 * P / P0) / eta_opt0
    t["Separacion_reciclo_MMBtu_h"] = p["energia_separacion_MMBtu_t_reciclo"] * (R - R0 * P / P0) / 2204.62
    causas = ["Exceso_O2_MMBtu_h", "Coque_eficiencia_MMBtu_h",
              "Menor_conversion_MMBtu_h", "Separacion_reciclo_MMBtu_h"]
    explicado = t[causas].sum(axis=1)
    # Si la línea base viene de fuera, la diferencia con el día 0 queda en "Otras / sin explicar"
    t["Otras_MMBtu_h"] = (t["Gas_quemado_MMBtu_h"] + t["Separacion_reciclo_MMBtu_h"]) - base - explicado
    causas.append("Otras_MMBtu_h")
    t["Exceso_total_MMBtu_h"] = t[causas].sum(axis=1)
    t["Gas_por_t_etileno_MMBtu_t"] = t["Gas_quemado_MMBtu_h"] / (P / 2204.62)

    precio = p.get("precio_gas_USD_MMBtu", p["precio_gas_por_MMBtu"])   # nombre anterior aceptado
    t["Costo_gas_d"] = t["Gas_quemado_MMBtu_h"] * 24.0 * precio
    t["Costo_exceso_d"] = t["Exceso_total_MMBtu_h"] * 24.0 * precio

    # Acumulados en la corrida (trapecios en días); cada fila vale hasta la siguiente
    d_tab = t["Dia"].to_numpy(dtype=float)
    d_fin = d_tab[-1] if dia_fin is None else min(float(dia_fin), d_tab[-1])

    def integral(col):
        return integrar_en_dias(t, col, dia_fin)

    resumen = {
        "PCI_gas_BTU_lb": pci_btu_lb,
        "exceso_aire_real_pct": 100.0 * comb_real0["exceso_aire"],
        "eficiencia_radiante_real_pct": 100.0 * eta_real[0],
        "eficiencia_radiante_optima_pct": 100.0 * eta_opt0,
        "linea_base_MMBtu_t": esp_base,
        "dias": float(d_fin - dia0),
        "gas_total_MMBtu": 24.0 * integral("Gas_quemado_MMBtu_h"),
        "etileno_total_t": integral("Etileno_neto_t_d"),
        "costo_gas_total": integral("Costo_gas_d"),
        "costo_exceso_total": integral("Costo_exceso_d"),
        "exceso_por_causa_MMBtu": {c.replace("_MMBtu_h", ""): 24.0 * integral(c) for c in causas},
        "exceso_por_causa_costo": {c.replace("_MMBtu_h", ""): 24.0 * precio * integral(c) for c in causas},
        "precio_gas_por_MMBtu": precio,
        "serpentines_por_horno": n,
    }
    return t, resumen
