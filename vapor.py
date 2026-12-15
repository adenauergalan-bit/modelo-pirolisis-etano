# -*- coding: utf-8 -*-
"""
Recuperación de calor en la convectiva y balance de vapor de alta presión de un horno.

Circuito de vapor de cada horno (KTI): el agua de caldera (BFW) se precalienta en el banco BFW
de la convectiva y entra al tambor; del tambor circula al TLE (E-4100), que enfría el
efluente del serpentín desde la COT y genera vapor saturado; el vapor saturado sale del tambor
al HPSS de la convectiva, donde se sobrecalienta (vapor HP). Una fracción del agua se purga
(blowdown) como líquido saturado.

Balance de masa del tambor:   BFW = vapor + purga
Balance de energía (agua):    Q_BFW + Q_TLE = vapor·(h_g − h_BFW) + purga·(h_f − h_BFW)
Vapor teórico: el que resulta de ese balance con el Q_TLE del lado proceso (efluente de la COT
a la salida del TLE) y el Q_BFW de la convectiva. Para que sea consistente, la convectiva se
vuelve a resolver con BFW = vapor/(1 − purga) y HPSS = vapor teórico (la radiante y el HTCC no
cambian, porque están aguas arriba del HPSS en el recorrido del flue gas).

Eficiencia de recuperación por banco (tres medidas):
  - % de la energía liberada: Q_banco / energía liberada (PCI) (la suma de los cuatro es la eficiencia de la convectiva;
    KTI: 46,7 % de diseño).
  - Recuperación del calor del flue gas: Q_banco / calor del flue gas que entra al banco,
    referido a la temperatura ambiente (qué parte de lo que queda en el flue gas toma el banco).
  - Efectividad: Q_banco / Q máximo posible, con Q máximo = flue gas enfriado hasta la
    temperatura de entrada del fluido del banco (criterio de intercambiador).
"""

import numpy as np
import pandas as pd

import convectiva as cv
import informe

BTU_H_POR_W = 3.412141633
LBH = cv.LB / 3600.0
PURGA_DISENO = 0.03            # KTI: BFW 28 534 lb/h frente a 27 679 lb/h de vapor (3,0 %)
T_AMBIENTE_F = 60.0
NOMBRES_BANCO = {"HTCC": "HTCC (mezcla etano + vapor)", "HPSS": "HPSS (sobrecalentador vapor HP)",
                 "BFW": "BFW (agua de caldera)", "PRE": "Precalentador de etano"}


def h_liquido_btu_lb(T_F):
    return float(np.interp(T_F, cv._T_LIQ_F, cv._H_LIQ))


def h_g_btu_lb(P_psia):
    return float(np.interp(P_psia, cv._P_SAT, cv._HG_SAT))


def _calor_humos_W(m_h, Cp_g, T_alto_K, T_bajo_K, n=60):
    T = np.linspace(T_bajo_K, T_alto_K, n)
    return float(m_h * np.trapezoid([Cp_g(t) for t in T], T))


def _T_entrada_proceso_K(res, nombre):
    if nombre == "HTCC":
        return res["convectiva"].get("T_mezcla_HTCC_K", res["procesos"]["HTCC"]["T_in_K"])
    return res["procesos"][nombre]["T_in_K"]


def eficiencia_bancos(res, conv=None):
    """Tabla de recuperación de calor por banco a partir de horno.simular_horno."""
    conv = conv or res["convectiva"]
    m_h, Cp_g, Q_f = res["m_humos_kg_s"], conv["Cp_humos"], res["Q_fuego_W"]
    T_amb = cv.F_a_K(T_AMBIENTE_F)
    filas = []
    for nombre in ("HTCC", "HPSS", "BFW", "PRE"):
        b = conv[nombre]
        Tg_in, Tg_out = b["T_humos_K"][0], b["T_humos_sale_K"]
        Tp_in = _T_entrada_proceso_K(res, nombre)
        Q = b["Q_W"]
        disp = _calor_humos_W(m_h, Cp_g, Tg_in, T_amb)
        q_max = _calor_humos_W(m_h, Cp_g, Tg_in, Tp_in)
        filas.append({
            "Banco": NOMBRES_BANCO[nombre],
            "Duty [MMBtu/h]": Q * BTU_H_POR_W / 1e6,
            "% de la energía liberada": 100 * Q / Q_f,
            "Flue gas entra [°F]": cv.K_a_F(Tg_in), "Flue gas sale [°F]": cv.K_a_F(Tg_out),
            "Fluido entra [°F]": cv.K_a_F(Tp_in), "Fluido sale [°F]": cv.K_a_F(b["T_proc_sale_K"]),
            "Fracción de vapor a la salida": b.get("x_sale", 0.0),
            "Recuperación del calor del flue gas [%]": 100 * Q / disp,
            "Efectividad [%]": 100 * Q / q_max,
        })
    tab = pd.DataFrame(filas)
    Q_rad = res["radiante"]["firebox"]["Q_absorbido_W"]
    Q_conv = conv["Q_total_W"]
    tot = {"Banco": "TOTAL convectiva", "Duty [MMBtu/h]": Q_conv * BTU_H_POR_W / 1e6,
           "% de la energía liberada": 100 * Q_conv / Q_f,
           "Flue gas entra [°F]": tab["Flue gas entra [°F]"].iloc[0], "Flue gas sale [°F]": tab["Flue gas sale [°F]"].iloc[-1],
           "Recuperación del calor del flue gas [%]": 100 * Q_conv / _calor_humos_W(
               m_h, Cp_g, conv["HTCC"]["T_humos_K"][0], T_amb)}
    tab = pd.concat([tab, pd.DataFrame([tot])], ignore_index=True)
    resumen = pd.DataFrame([
        {"Concepto": "Energía liberada (PCI)", "Valor": Q_f * BTU_H_POR_W / 1e6, "Unidad": "MMBtu/h"},
        {"Concepto": "Absorbido en la radiante", "Valor": Q_rad * BTU_H_POR_W / 1e6, "Unidad": "MMBtu/h"},
        {"Concepto": "Absorbido en la convectiva", "Valor": Q_conv * BTU_H_POR_W / 1e6, "Unidad": "MMBtu/h"},
        {"Concepto": "Eficiencia radiante", "Valor": 100 * Q_rad / Q_f, "Unidad": "%"},
        {"Concepto": "Eficiencia convectiva (% de la energía liberada)", "Valor": 100 * Q_conv / Q_f, "Unidad": "%"},
        {"Concepto": "Eficiencia global", "Valor": 100 * (Q_rad + Q_conv) / Q_f, "Unidad": "%"},
        {"Concepto": "Pérdida por chimenea (flue gas) + paredes", "Valor": 100 * (1 - (Q_rad + Q_conv) / Q_f), "Unidad": "%"},
        {"Concepto": "Temperatura de chimenea", "Valor": cv.K_a_F(conv["T_chimenea_K"]), "Unidad": "°F"},
    ])
    return tab, resumen


def calor_tle_W(df, T_sale_TLE_F, n_serp=4):
    """Calor que entrega el efluente en el TLE: de la COT (última fila del serpentín) a la
    temperatura de salida del TLE, sin reacción (solo calor sensible), para el horno."""
    fin = df.iloc[-1]
    T1, T2 = float(fin["T_K"]), cv.F_a_K(T_sale_TLE_F)
    q = sum(float(fin[k]) * (informe._h_kJ_mol(k, T1) - informe._h_kJ_mol(k, T2)) * 1e3
            for k in informe.HF298)
    return q * n_serp


def _resolver_convectiva(res, m_vapor_lb_h, m_BFW_lb_h):
    procesos = {k: dict(v) for k, v in res["procesos"].items()}
    procesos["HPSS"]["m_kg_s"] = m_vapor_lb_h * LBH
    procesos["BFW"]["m_kg_s"] = m_BFW_lb_h * LBH
    if "T_mezcla_HTCC_K" in res["convectiva"]:
        procesos["HTCC"]["T_in_K"] = res["convectiva"]["T_mezcla_HTCC_K"]
    return cv.simular_convectiva(res["radiante"]["T_puente_K"], res["m_humos_kg_s"], res["combustion"],
                                 procesos, **(res.get("kw_convectiva") or {}))


def balance_vapor(res, T_sale_TLE_F, m_vapor_medido_lb_h=None, m_BFW_medido_lb_h=None,
                  T_vapor_HP_medido_F=None, purga_frac=PURGA_DISENO, n_serp=4, iter_max=10):
    """
    Balance de vapor HP del horno. res: resultado de horno.simular_horno (con el BFW y el vapor
    al HPSS medidos como entradas, o los de diseño). Devuelve dict con tablas y valores.
    """
    P = res["P_tambor_psia"]
    T_BFW = res["T_BFW_F"]
    hg, hf, hb = h_g_btu_lb(P), h_liquido_btu_lb(cv.T_sat_F(P)), h_liquido_btu_lb(T_BFW)
    q_tle = calor_tle_W(res["radiante"]["serpentin"], T_sale_TLE_F, n_serp) * BTU_H_POR_W   # Btu/h
    por_lb_bfw = (1 - purga_frac) * (hg - hb) + purga_frac * (hf - hb)

    # vapor teórico autoconsistente (BFW y HPSS de la convectiva con el vapor teórico)
    conv = res["convectiva"]
    m_v = (q_tle + conv["BFW"]["Q_W"] * BTU_H_POR_W) / por_lb_bfw * (1 - purga_frac)
    for _ in range(iter_max):
        conv = _resolver_convectiva(res, m_v, m_v / (1 - purga_frac))
        m_new = (q_tle + conv["BFW"]["Q_W"] * BTU_H_POR_W) / por_lb_bfw * (1 - purga_frac)
        if abs(m_new - m_v) < 5.0:
            m_v = m_new
            break
        m_v = 0.5 * (m_v + m_new)
    conv_teo = _resolver_convectiva(res, m_v, m_v / (1 - purga_frac))
    q_bfw_teo = conv_teo["BFW"]["Q_W"] * BTU_H_POR_W
    m_bfw_teo = m_v / (1 - purga_frac)

    conv_med = res["convectiva"]
    T_HP_med_mod = cv.K_a_F(conv_med["HPSS"]["T_proc_sale_K"])
    T_HP_teo = cv.K_a_F(conv_teo["HPSS"]["T_proc_sale_K"])

    filas = [
        ("Presión del tambor", P - 14.696, "psig"),
        ("T de saturación", cv.T_sat_F(P), "°F"),
        ("T del agua de caldera (BFW) a la convectiva", T_BFW, "°F"),
        ("Purga supuesta", 100 * purga_frac, "% del BFW"),
        ("Calor del TLE (efluente COT → salida TLE)", q_tle / 1e6, "MMBtu/h"),
        ("  T de salida del TLE", T_sale_TLE_F, "°F"),
        ("Calor del banco BFW (caso teórico)", q_bfw_teo / 1e6, "MMBtu/h"),
        ("Calor del HPSS (caso teórico)", conv_teo["HPSS"]["Q_W"] * BTU_H_POR_W / 1e6, "MMBtu/h"),
        ("Vapor HP teórico", m_v, "lb/h"),
        ("BFW teórico", m_bfw_teo, "lb/h"),
        ("T vapor HP del modelo con el vapor teórico", T_HP_teo, "°F"),
    ]
    out = {"vapor_teorico_lb_h": m_v, "BFW_teorico_lb_h": m_bfw_teo, "Q_TLE_MMBtu_h": q_tle / 1e6,
           "T_HP_teorico_F": T_HP_teo, "convectiva_teorica": conv_teo}
    if m_vapor_medido_lb_h is not None:
        filas += [("Vapor HP medido", m_vapor_medido_lb_h, "lb/h"),
                  ("Vapor medido / teórico", 100 * m_vapor_medido_lb_h / m_v, "%"),
                  ("T vapor HP del modelo con el vapor medido", T_HP_med_mod, "°F")]
        out["vapor_medido_vs_teorico_pct"] = 100 * m_vapor_medido_lb_h / m_v
    if m_BFW_medido_lb_h is not None:
        filas += [("BFW medido", m_BFW_medido_lb_h, "lb/h"),
                  ("BFW medido / teórico", 100 * m_BFW_medido_lb_h / m_bfw_teo, "%")]
    if m_vapor_medido_lb_h is not None and m_BFW_medido_lb_h is not None:
        purga_impl = m_BFW_medido_lb_h - m_vapor_medido_lb_h
        filas += [("Cierre de masa del tambor: BFW − vapor (= purga + acumulación)", purga_impl, "lb/h"),
                  ("  como % del BFW medido", 100 * purga_impl / m_BFW_medido_lb_h, "%")]
        out["cierre_masa_pct"] = 100 * purga_impl / m_BFW_medido_lb_h
        q_med = m_vapor_medido_lb_h * (hg - hb) + max(purga_impl, 0.0) * (hf - hb)
        filas += [("Calor que exige el vapor medido (agua → vapor saturado)", q_med / 1e6, "MMBtu/h"),
                  ("Calor disponible (TLE + BFW, caso medido)", (q_tle + conv_med["BFW"]["Q_W"] * BTU_H_POR_W) / 1e6,
                   "MMBtu/h")]
    if T_vapor_HP_medido_F is not None:
        filas += [("T vapor HP medida", T_vapor_HP_medido_F, "°F")]
    out["tabla"] = pd.DataFrame(filas, columns=["Concepto", "Valor", "Unidad"])
    return out
