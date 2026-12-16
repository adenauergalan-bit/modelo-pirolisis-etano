# -*- coding: utf-8 -*-
"""
Informe de operación del horno (Excel) a partir de una corrida del serpentín.

Hojas: Resumen, Entradas, Balance de masa, Balance de energía, Caída de presión, Perfiles y
Azufre-DMDS. El modelo simula un serpentín; el horno tiene n_serpentines iguales en paralelo,
así que los flujos y calores del horno son los del serpentín por n_serpentines.

Balance de energía del serpentín: entalpía de gas ideal (calor de formación a 25 °C + calor
sensible, Smith-Van Ness-Abbott, tabla C.1) a la entrada y a la salida, frente al calor
absorbido que el modelo integra a lo largo del serpentín. El cierre muestra la consistencia
entre estas propiedades y las del modelo. Cámara: la energía liberada se estima con la eficiencia
radiante del balance de la cámara (gas_combustible.eficiencia_radiante), con el O2, el gas y
la temperatura del flue gas que se den.
"""

import io
import math

import numpy as np
import pandas as pd

import motor_reactor as m
import gas_combustible as gc

R_KJ = 8.314462618e-3
BTU_H_POR_W = 3.412141633
P_ATM_PSI = 14.696                 # psig = psia − P_ATM_PSI (nivel del mar, como la hoja KTI)
# Calor de formación a 25 °C [kJ/mol] (gas ideal; coque como grafito; agua como vapor)
HF298 = {"FC2H6": -83.82, "FC2H4": 52.51, "FH2": 0.0, "FC3H8": -104.68, "FCH4": -74.52,
         "FC3H6": 20.42, "FC2H2": 227.48, "FC4H6": 109.24, "FC": 0.0, "FH2O": -241.82}
# Cp/R = A + B T + C T² + D/T²
CP = {"FC2H6": (1.131, 19.225e-3, -5.561e-6, 0.0), "FC2H4": (1.424, 14.394e-3, -4.392e-6, 0.0),
      "FH2": (3.249, 0.422e-3, 0.0, 0.083e5), "FC3H8": (1.213, 28.785e-3, -8.824e-6, 0.0),
      "FCH4": (1.702, 9.081e-3, -2.164e-6, 0.0), "FC3H6": (1.637, 22.706e-3, -6.915e-6, 0.0),
      "FC2H2": (6.132, 1.952e-3, 0.0, -1.299e5), "FC4H6": (2.734, 26.786e-3, -8.882e-6, 0.0),
      "FC": (1.771, 0.771e-3, 0.0, -0.867e5), "FH2O": (3.470, 1.450e-3, 0.0, 0.121e5)}
NOMBRES = {"FC2H6": "Etano", "FC2H4": "Etileno", "FH2": "Hidrógeno", "FC3H8": "Propano",
           "FCH4": "Metano", "FC3H6": "Propileno", "FC2H2": "Acetileno", "FC4H6": "Butadieno",
           "FC": "Coque", "FH2O": "Agua"}
PM = {"FC2H6": 30.07, "FC2H4": 28.05, "FH2": 2.016, "FC3H8": 44.10, "FCH4": 16.04, "FC3H6": 42.08,
      "FC2H2": 26.04, "FC4H6": 54.09, "FC": 12.011, "FH2O": 18.015}
ATOMOS_CH = {"FC2H6": (2, 6), "FC2H4": (2, 4), "FH2": (0, 2), "FC3H8": (3, 8), "FCH4": (1, 4),
             "FC3H6": (3, 6), "FC2H2": (2, 2), "FC4H6": (4, 6), "FC": (1, 0), "FH2O": (0, 2)}


def _h_kJ_mol(esp, T):
    A, B, C, D = CP[esp]
    T0 = 298.15
    sens = R_KJ * (A * (T - T0) + B / 2 * (T**2 - T0**2) + C / 3 * (T**3 - T0**3) - D * (1 / T - 1 / T0))
    return HF298[esp] + sens


def _H_W(fila):
    T = float(fila["T_K"])
    return sum(float(fila[k]) * _h_kJ_mol(k, T) * 1e3 for k in HF298)


def _H_sensible_W(fila):
    T = float(fila["T_K"])
    return sum(float(fila[k]) * (_h_kJ_mol(k, T) - HF298[k]) * 1e3 for k in HF298)


def calor_absorbido_W(df, e, c):
    """Calor que recibe el serpentín [W]: integral de qz(z)·π·d a lo largo del serpentín."""
    z = df["z_m"].to_numpy()
    q = np.array([m.qz_local(zi, c) * math.pi * e["d"] for zi in z])
    return float(np.trapezoid(q, z))


def balance_masa(df, n_serp):
    ini, fin = df.iloc[0], df.iloc[-1]
    filas = []
    for k, nom in NOMBRES.items():
        a, b = float(ini[k]) * PM[k], float(fin[k]) * PM[k]           # g/s
        filas.append({"Componente": nom,
                      "Entrada serpentín [lb/h]": a * 7.93664, "Salida serpentín [lb/h]": b * 7.93664,
                      "Entrada horno [lb/h]": a * 7.93664 * n_serp, "Salida horno [lb/h]": b * 7.93664 * n_serp})
    tab = pd.DataFrame(filas)
    tot_in, tot_out = tab["Entrada serpentín [lb/h]"].sum(), tab["Salida serpentín [lb/h]"].sum()
    tab["% masa entrada"] = 100 * tab["Entrada serpentín [lb/h]"] / tot_in
    tab["% masa salida"] = 100 * tab["Salida serpentín [lb/h]"] / tot_out
    seco_out = tot_out - tab.loc[tab["Componente"].isin(["Agua", "Coque"]), "Salida serpentín [lb/h]"].sum()
    tab["% masa salida base seca"] = np.where(tab["Componente"].isin(["Agua", "Coque"]), np.nan,
                                              100 * tab["Salida serpentín [lb/h]"] / seco_out)
    total = {"Componente": "TOTAL", "Entrada serpentín [lb/h]": tot_in, "Salida serpentín [lb/h]": tot_out,
             "Entrada horno [lb/h]": tot_in * n_serp, "Salida horno [lb/h]": tot_out * n_serp,
             "% masa entrada": 100.0, "% masa salida": 100.0}
    tab = pd.concat([tab, pd.DataFrame([total])], ignore_index=True)
    C_in = sum(float(ini[k]) * ATOMOS_CH[k][0] for k in HF298)
    C_out = sum(float(fin[k]) * ATOMOS_CH[k][0] for k in HF298)
    H_in = sum(float(ini[k]) * ATOMOS_CH[k][1] for k in HF298)
    H_out = sum(float(fin[k]) * ATOMOS_CH[k][1] for k in HF298)
    cierres = pd.DataFrame([
        {"Balance": "Masa total", "Entrada": tot_in, "Salida": tot_out, "Unidad": "lb/h por serpentín",
         "Cierre [%]": 100 * (tot_out - tot_in) / tot_in},
        {"Balance": "Carbono", "Entrada": C_in, "Salida": C_out, "Unidad": "mol/s por serpentín",
         "Cierre [%]": 100 * (C_out - C_in) / C_in},
        {"Balance": "Hidrógeno (átomos)", "Entrada": H_in, "Salida": H_out, "Unidad": "mol/s por serpentín",
         "Cierre [%]": 100 * (H_out - H_in) / H_in},
    ])
    return tab, cierres


def balance_energia(df, e, c, n_serp, combustion_kw=None):
    ini, fin = df.iloc[0], df.iloc[-1]
    Q = calor_absorbido_W(df, e, c)
    H_in, H_out = _H_W(ini), _H_W(fin)
    Hs_in, Hs_out = _H_sensible_W(ini), _H_sensible_W(fin)
    dH_reac = (H_out - Hs_out) - (H_in - Hs_in)
    filas = [
        ("Calor absorbido por el serpentín (integral de qz)", Q),
        ("Entalpía de entrada (formación + sensible)", H_in),
        ("Entalpía de salida (formación + sensible)", H_out),
        ("  Aumento de calor sensible", Hs_out - Hs_in),
        ("  Calor de reacción (endotérmico)", dH_reac),
        ("Aumento de entalpía del proceso", H_out - H_in),
        ("Diferencia (calor absorbido − aumento de entalpía)", Q - (H_out - H_in)),
    ]
    tab = pd.DataFrame([{"Concepto": n, "Serpentín [MMBtu/h]": v * BTU_H_POR_W / 1e6,
                         "Horno [MMBtu/h]": v * BTU_H_POR_W / 1e6 * n_serp,
                         "Serpentín [kW]": v / 1e3} for n, v in filas])
    tab["% del calor absorbido"] = 100 * tab["Serpentín [kW]"] / (Q / 1e3)
    camara = None
    if combustion_kw is not None:
        kw = dict(combustion_kw)
        T_puente_F = kw.pop("T_puente_F", gc.T_PUENTE_DISENO_F)
        T_aire_F = kw.pop("T_aire_F", 86.0)
        perdida = kw.pop("perdida_paredes", gc.PERDIDA_PAREDES_DEFECTO)
        comb = gc.eficiencia_radiante(T_puente_F=T_puente_F, T_aire_F=T_aire_F, perdida_paredes=perdida, **kw)
        eta = comb["eficiencia_radiante"]
        Q_horno = Q * n_serp
        fuego = Q_horno / eta
        gas_lb_h = fuego * BTU_H_POR_W / comb["PCI_BTU_lb"]
        camara = pd.DataFrame([
            {"Concepto": "Calor absorbido en la radiante (horno)", "Valor": Q_horno * BTU_H_POR_W / 1e6, "Unidad": "MMBtu/h"},
            {"Concepto": "Eficiencia radiante (balance de cámara)", "Valor": 100 * eta, "Unidad": "%"},
            {"Concepto": "Energía liberada requerida (PCI)", "Valor": fuego * BTU_H_POR_W / 1e6, "Unidad": "MMBtu/h"},
            {"Concepto": "Calor que sale con el flue gas al tope de la cámara", "Valor": fuego * comb["fraccion_humos"] * BTU_H_POR_W / 1e6, "Unidad": "MMBtu/h"},
            {"Concepto": "Pérdida de calor por paredes (refractario)", "Valor": fuego * perdida * BTU_H_POR_W / 1e6, "Unidad": "MMBtu/h"},
            {"Concepto": "Gas combustible", "Valor": gas_lb_h, "Unidad": "lb/h"},
            {"Concepto": "PCI del gas", "Valor": comb["PCI_BTU_lb"], "Unidad": "Btu/lb"},
            {"Concepto": "Exceso de aire", "Valor": 100 * comb["exceso_aire"], "Unidad": "%"},
            {"Concepto": "O2 en el flue gas (base húmeda)", "Valor": comb["O2_humos_humedo_pct"], "Unidad": "% mol"},
            {"Concepto": "Temperatura del flue gas al tope (supuesta)", "Valor": T_puente_F, "Unidad": "°F"},
        ])
    return tab, camara


def caida_presion(df):
    z = df["z_m"].to_numpy()
    P = df["P_psi"].to_numpy() - P_ATM_PSI          # manométrica, como el DCS
    T = df["T_F"].to_numpy()
    curvas = m.CURVAS_Z
    tramos = []
    for k in range(len(curvas) + 1):
        a = 0.0 if k == 0 else curvas[k - 1][1]
        b = curvas[k][0] if k < len(curvas) else z[-1]
        tramos.append((f"Tubo {k + 1}", a, b))
        if k < len(curvas):
            tramos.append((f"Curva {k + 1}-{k + 2}", curvas[k][0], curvas[k][1]))
    filas = []
    for nombre, a, b in tramos:
        Pa, Pb = np.interp(a, z, P), np.interp(b, z, P)
        filas.append({"Tramo": nombre, "z inicio [m]": a, "z fin [m]": b,
                      "P entrada [psig]": Pa, "P salida [psig]": Pb, "ΔP [psi]": Pa - Pb,
                      "T entrada [°F]": np.interp(a, z, T), "T salida [°F]": np.interp(b, z, T)})
    tab = pd.DataFrame(filas)
    tot = {"Tramo": "TOTAL", "z inicio [m]": z[0], "z fin [m]": z[-1], "P entrada [psig]": P[0],
           "P salida [psig]": P[-1], "ΔP [psi]": P[0] - P[-1]}
    tab = pd.concat([tab, pd.DataFrame([tot])], ignore_index=True)
    es_curva = tab["Tramo"].str.startswith("Curva")
    resumen = pd.DataFrame([
        {"Concepto": "ΔP total del serpentín", "psi": P[0] - P[-1]},
        {"Concepto": "ΔP en tubos rectos", "psi": tab.loc[tab["Tramo"].str.startswith("Tubo"), "ΔP [psi]"].sum()},
        {"Concepto": "ΔP en curvas", "psi": tab.loc[es_curva, "ΔP [psi]"].sum()},
    ])
    return tab, resumen


def informe_operacion_excel(df, e, c, entradas, n_serpentines=4, combustion_kw=None,
                            azufre_tabla=None, dosis=None, dmds_L_h=None, densidad_dmds=None,
                            convectiva_vapor=None):
    """Devuelve los bytes de un Excel con el informe completo de la operación del horno.

    convectiva_vapor: opcional, dict con las tablas de vapor.eficiencia_bancos ("bancos",
    "resumen") y de vapor.balance_vapor ("vapor"); agrega las hojas Convectiva y Balance de vapor.
    """
    n = n_serpentines
    bm, cierres = balance_masa(df, n)
    be, camara = balance_energia(df, e, c, n, combustion_kw)
    dp, dp_res = caida_presion(df)
    ini, fin = df.iloc[0], df.iloc[-1]
    FeH = float(entradas.get("FeH_lb_h", 0.0))
    FeV = float(entradas.get("FeV_lb_h", 0.0))
    Q = calor_absorbido_W(df, e, c)
    res = [
        ("Carga de hidrocarburo por horno (entrada)", FeH * n, "lb/h"),
        ("Vapor de dilución por horno (entrada)", FeV * n, "lb/h"),
        ("Serpentines por horno", n, ""),
        ("Carga de hidrocarburo por serpentín", FeH, "lb/h"),
        ("Vapor de dilución por serpentín", FeV, "lb/h"),
        ("Relación vapor/carga", FeV / FeH if FeH else float("nan"), "lb/lb"),
        ("Temperatura de entrada (crossover)", float(ini["T_F"]), "°F"),
        ("Temperatura de salida (COT)", float(fin["T_F"]), "°F"),
        ("Presión de entrada", float(ini["P_psi"]) - P_ATM_PSI, "psig"),
        ("Presión de salida", float(fin["P_psi"]) - P_ATM_PSI, "psig"),
        ("Caída de presión del serpentín", float(ini["P_psi"] - fin["P_psi"]), "psi"),
        ("Conversión de etano", float(fin["Conversion_etano_pct"]), "%"),
        ("Etileno por horno", float(fin["Etileno_lb_h"]) * n, "lb/h"),
        ("Hidrógeno por horno", float(fin["Hidrogeno_lb_h"]) * n, "lb/h"),
        ("Rendimiento de etileno (masa sobre carga HC)", 100 * float(fin["Etileno_lb_h"]) / FeH if FeH else float("nan"), "%"),
        ("Temperatura de piel máxima", float(df["Tp_F"].max()), "°F"),
        ("Espesor de coque máximo", float(df["Coke_mm"].max()), "mm"),
        ("Calor absorbido por horno", Q * n * BTU_H_POR_W / 1e6, "MMBtu/h"),
        ("Flux medio sobre superficie interna", float(entradas.get("qz_BTU_h_ft2", float("nan"))), "Btu/h·ft²"),
        ("Días de operación (coque)", float(entradas.get("dias_operacion", 0.0)), "d"),
    ]
    if camara is not None:
        res += [("Energía liberada requerida (PCI)", float(camara.loc[2, "Valor"]), "MMBtu/h"),
                ("Gas combustible estimado", float(camara.loc[5, "Valor"]), "lb/h"),
                ("Eficiencia radiante", float(camara.loc[1, "Valor"]), "%")]
    if dmds_L_h is not None:
        res.append(("DMDS inyectado por horno", dmds_L_h, "L/h"))
    if dosis is not None and dosis.get("dosis_recomendada_ppm") is not None and densidad_dmds:
        kg_h = dosis["dosis_recomendada_ppm"] * 1e-6 * FeH * n * 0.45359237
        res.append(("DMDS recomendado por horno", kg_h / densidad_dmds, "L/h"))
    if convectiva_vapor is not None:
        rv = convectiva_vapor["resumen"].set_index("Concepto")["Valor"]
        vv = convectiva_vapor["vapor"].set_index("Concepto")["Valor"]
        res += [("Horno completo: eficiencia convectiva (% de la energía liberada)", float(rv["Eficiencia convectiva (% de la energía liberada)"]), "%"),
                ("Horno completo: eficiencia global", float(rv["Eficiencia global"]), "%"),
                ("Horno completo: temperatura de chimenea", float(rv["Temperatura de chimenea"]), "°F"),
                ("Vapor HP teórico", float(vv["Vapor HP teórico"]), "lb/h")]
        for k, u in [("Vapor medido / teórico", "%"), ("  como % del BFW medido", "%")]:
            if k in vv:
                nombre = "Cierre de masa del tambor (BFW − vapor)" if k.startswith("  ") else k
                res.append((nombre, float(vv[k]), u))
    resumen = pd.DataFrame(res, columns=["Variable", "Valor", "Unidad"])
    entradas_tab = pd.DataFrame([{"Entrada": k, "Valor": str(v)} for k, v in entradas.items()])
    cols_perfil = ["z_m", "T_F", "Tp_F", "P_psi", "Conversion_etano_pct", "Coke_mm",
                   "Etano_lb_h", "Etileno_lb_h", "Hidrogeno_lb_h", "Metano_lb_h", "Propileno_lb_h",
                   "Acetileno_lb_h", "Butadieno_lb_h"]
    perfiles = df[[col for col in cols_perfil if col in df.columns]]

    buf = io.BytesIO()
    with pd.ExcelWriter(buf, engine="openpyxl") as w:
        resumen.to_excel(w, sheet_name="Resumen", index=False)
        entradas_tab.to_excel(w, sheet_name="Entradas", index=False)
        bm.to_excel(w, sheet_name="Balance de masa", index=False)
        cierres.to_excel(w, sheet_name="Balance de masa", index=False, startrow=len(bm) + 3)
        be.to_excel(w, sheet_name="Balance de energía", index=False)
        if camara is not None:
            camara.to_excel(w, sheet_name="Balance de energía", index=False, startrow=len(be) + 3)
        dp_res.to_excel(w, sheet_name="Caída de presión", index=False)
        dp.to_excel(w, sheet_name="Caída de presión", index=False, startrow=len(dp_res) + 3)
        if convectiva_vapor is not None:
            convectiva_vapor["resumen"].to_excel(w, sheet_name="Convectiva", index=False)
            convectiva_vapor["bancos"].to_excel(w, sheet_name="Convectiva", index=False,
                                                startrow=len(convectiva_vapor["resumen"]) + 3)
            convectiva_vapor["vapor"].to_excel(w, sheet_name="Balance de vapor", index=False)
        perfiles.to_excel(w, sheet_name="Perfiles", index=False)
        if azufre_tabla is not None:
            azufre_tabla.to_excel(w, sheet_name="Azufre-DMDS", index=False)
        if dosis is not None:
            d = {k: v for k, v in dosis.items() if not isinstance(v, (dict, list))}
            pd.DataFrame([{"Variable": k, "Valor": str(v)} for k, v in d.items()]).to_excel(
                w, sheet_name="Azufre-DMDS", index=False,
                startrow=(len(azufre_tabla) + 3) if azufre_tabla is not None else 0)
        for hoja in w.book.worksheets:
            for col in hoja.columns:
                ancho = max(len(str(celda.value or "")) for celda in col)
                hoja.column_dimensions[col[0].column_letter].width = min(max(10, ancho + 2), 60)
    return buf.getvalue(), dict(resumen=resumen, balance_masa=bm, cierres=cierres, balance_energia=be,
                                camara=camara, caida_presion=dp, caida_presion_resumen=dp_res)
