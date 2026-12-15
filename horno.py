# -*- coding: utf-8 -*-
"""
Horno completo: cámara radiante (firebox.py + serpentín) acoplada a la convectiva
(convectiva.py).

Lazo: con una temperatura de crossover supuesta, la radiante (con la COT objetivo) da el fuego,
la temperatura de humos al tope y el flujo de humos; la convectiva, con esos humos, calienta el
etano (PRE), la mezcla con el vapor de dilución y el HTCC, que da un crossover nuevo. Se itera
hasta que el crossover converge. Todas las cargas son por horno (4 serpentines).
"""

import numpy as np

import convectiva as cv
import firebox as fb
import gas_combustible as gc

SERPENTINES = 4


def simular_horno(entradas, COT_F, T_etano_F=149.0, T_vapor_dil_F=None, m_BFW_lb_h=28534.0,
                  T_BFW_F=289.0, m_HPSS_lb_h=27679.0, P_tambor_psig=584.0, exceso_aire=0.15,
                  gas_combustible=None, T_crossover_F=1184.0, g=None, max_iter=8, tol_F=2.0,
                  verbose=True, kw_firebox=None, kw_convectiva=None):
    """
    entradas: entradas del serpentín (motor_reactor), con FeH_lb_h y FeV_lb_h POR SERPENTÍN.
    m_BFW_lb_h, T_BFW_F: agua de caldera al BFW; m_HPSS_lb_h: vapor saturado del tambor al
        HPSS (incluye el que genera el TLE); P_tambor_psig: presión del tambor.
    T_vapor_dil_F: temperatura del vapor de dilución antes de la mezcla; None = la que da la
        mezcla de diseño KTI (etano 532 °F + vapor → 485 °F).
    """
    kw_firebox = kw_firebox or {}
    kw_convectiva = kw_convectiva or {}
    LBH = cv.LB / 3600.0
    m_et = entradas["FeH_lb_h"] * SERPENTINES * LBH
    m_vap = entradas["FeV_lb_h"] * SERPENTINES * LBH
    if T_vapor_dil_F is None:
        # vapor que con etano a 532 °F da 485 °F (hoja KTI): balance de entalpía
        pe = cv.Proceso("gas", {"C2H6": 1.0})
        pv = cv.Proceso("gas", {"H2O": 1.0})
        pm = cv.Proceso("gas", {"C2H6": 17884 / 25038, "H2O": 1 - 17884 / 25038})
        h_obj = pm.h(cv.F_a_K(485.0)) * 25038 - pe.h(cv.F_a_K(532.0)) * 17884
        T_vapor_dil_F = cv.K_a_F(pv.T_de_h(h_obj / (25038 - 17884))[0])
    g = g or fb.geometria_kti()
    comb = gc.combustion(gas_combustible=gas_combustible, exceso_aire=exceso_aire)
    n_h = comb["humos_mol_por_mol"]
    kg_humos_por_mol = sum(n * gc.PM[k] for k, n in n_h.items()) * 1e-3
    pci = comb["PCI_kJ_mol"] * 1e3

    P_psia = P_tambor_psig + 14.696
    Tx = T_crossover_F
    historia = []
    for it in range(max_iter):
        ent = dict(entradas, Tin_F=Tx)
        rad = fb.acoplar_serpentin(ent, g=g, COT_F=COT_F, gas_combustible=gas_combustible,
                                   exceso_aire=exceso_aire, verbose=False, **kw_firebox)
        m_humos = rad["Q_fuego_W"] / pci * kg_humos_por_mol
        procesos = {
            "PRE": dict(m_kg_s=m_et, T_in_K=cv.F_a_K(T_etano_F), frac_masa={"C2H6": 1.0}),
            "dilucion": dict(m_kg_s=m_vap, T_K=cv.F_a_K(T_vapor_dil_F)),
            "HTCC": dict(m_kg_s=m_et + m_vap, T_in_K=None,
                         frac_masa={"C2H6": m_et / (m_et + m_vap), "H2O": m_vap / (m_et + m_vap)}),
            "HPSS": dict(m_kg_s=m_HPSS_lb_h * LBH, T_in_K=cv.F_a_K(cv.T_sat_F(P_psia)), P_psia=P_psia),
            "BFW": dict(m_kg_s=m_BFW_lb_h * LBH, T_in_K=cv.F_a_K(T_BFW_F), P_psia=P_psia),
        }
        conv = cv.simular_convectiva(rad["T_puente_K"], m_humos, comb, procesos, **kw_convectiva)
        Tx_new = cv.K_a_F(conv["HTCC"]["T_proc_sale_K"])
        historia.append((Tx, Tx_new))
        if verbose:
            print(f"it {it}: crossover supuesto {Tx:.0f} °F → calculado {Tx_new:.0f} °F; "
                  f"fuego {rad['Q_fuego_W'] * 3.412141633e-6:.1f} MMBtu/h; "
                  f"puente {cv.K_a_F(rad['T_puente_K']):.0f} °F; chimenea {cv.K_a_F(conv['T_chimenea_K']):.0f} °F")
        if abs(Tx_new - Tx) < tol_F:
            Tx = Tx_new
            break
        Tx = Tx + 0.8 * (Tx_new - Tx)
    Q_f = rad["Q_fuego_W"]
    Q_rad = rad["firebox"]["Q_absorbido_W"]
    Q_conv = conv["Q_total_W"]
    return dict(radiante=rad, convectiva=conv, T_crossover_F=Tx, Q_fuego_W=Q_f,
                eficiencia_radiante=Q_rad / Q_f, eficiencia_global=(Q_rad + Q_conv) / Q_f,
                T_chimenea_F=cv.K_a_F(conv["T_chimenea_K"]), T_vapor_dil_F=T_vapor_dil_F,
                historia=historia, m_humos_kg_s=m_humos, combustion=comb, procesos=procesos,
                P_tambor_psia=P_psia, T_BFW_F=T_BFW_F, m_BFW_lb_h=m_BFW_lb_h, m_HPSS_lb_h=m_HPSS_lb_h,
                kw_convectiva=kw_convectiva)
