# -*- coding: utf-8 -*-
"""
Pirolisis de Etano - Port fiel desde MATLAB a Python
Versión actualizada con:
- Entradas del usuario en unidades inglesas
- qz como variable de entrada
- Balance de masa en extremos (entrada/salida)
- Tabla en consola
- Exportación a Excel con hoja adicional de balance

Notas:
- Base: código MATLAB de la tesis (Anexo C.7) con correcciones verificadas
  (ver CORRECCIONES.md): calor qz*pi*d sobre la superficie interna, viscosidad y
  conductividad de mezcla por Wilke con fracciones molares, diámetro con coque
  d - 2*espesor, constante de Cp del acetileno, término d(1/M)/dz en dP/dz,
  pérdida en curvas y PM del agua.
- La cinética (k1..k9) se conserva igual al MATLAB. k5 = 6.81e8 difiere del valor
  de Sundaram-Froment (9.814e8); su ajuste con datos de planta queda como
  propuesta aparte.
- qz = flux de calor sobre la superficie INTERNA del tubo.
- Se conserva solve_ivp(BDF) para aproximar ode15s de MATLAB.
- Las salidas se reportan en unidades inglesas.
"""

import math
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

# -----------------------------------------------------------------------------
# CONFIGURACIÓN DE PLOTS
# -----------------------------------------------------------------------------
plt.rcParams.update({
    "figure.figsize": (14, 9),
    "figure.dpi": 120,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "axes.titlesize": 13,
    "axes.labelsize": 11,
    "legend.fontsize": 9,
    "lines.linewidth": 2.2,
    "font.size": 10,
})

# -----------------------------------------------------------------------------
# UTILIDADES DE UNIDADES
# -----------------------------------------------------------------------------
LB_PER_G = 1.0 / 453.59237
G_PER_LB = 453.59237

M_TO_FT = 3.280839895
FT_TO_M = 1.0 / M_TO_FT

PA_TO_PSI = 1.0 / 6894.757293168361
PSI_TO_PA = 6894.757293168361

K_TO_F_SCALE = 9.0 / 5.0
K_TO_F_OFFSET = -459.67

BTU_H_FT2_TO_W_M2 = 3.15459075
W_M2_TO_BTU_H_FT2 = 1.0 / BTU_H_FT2_TO_W_M2

def K_to_F(Tk):
    return Tk * K_TO_F_SCALE + K_TO_F_OFFSET

def F_to_K(Tf):
    return (Tf + 459.67) * 5.0 / 9.0

def Pa_to_psi(Pa):
    return Pa * PA_TO_PSI

def psi_to_Pa(psi):
    return psi * PSI_TO_PA

def mols_to_lbh(mol_s, mw_g_mol):
    # mol/s * g/mol = g/s ; *3600 -> g/h ; /453.59237 -> lb/h
    return mol_s * mw_g_mol * 3600.0 * LB_PER_G

def lbh_to_mols(lb_h, mw_g_mol):
    # lb/h -> g/h -> g/s -> mol/s
    return (lb_h * G_PER_LB / 3600.0) / mw_g_mol

def qz_btu_h_ft2_to_w_m2(qz_btu_h_ft2):
    return qz_btu_h_ft2 * BTU_H_FT2_TO_W_M2

def qz_w_m2_to_btu_h_ft2(qz_w_m2):
    return qz_w_m2 * W_M2_TO_BTU_H_FT2

def safe_pos(x, eps=1e-20):
    return np.maximum(x, eps)

# -----------------------------------------------------------------------------
# PARÁMETROS GEOMÉTRICOS Y DE CARGA
# -----------------------------------------------------------------------------
PM_H2O = 18.015  # g/mol (el MATLAB usaba 18.15)

# Serpentín HRT N°2: tramos rectos y 9 curvas en U (Tabla C.6.12 de la tesis)
CURVAS_Z = [
    (8.79, 9.594), (17.794, 18.597), (26.797, 27.601), (35.801, 36.604),
    (44.804, 45.608), (53.808, 54.611), (62.811, 63.615), (71.815, 72.618),
    (80.818, 81.622),
]

# Pérdida por curva de Nekrasov: xi = 0.3108 (tesis, Anexo C.6, rb = 0.12 m).
# El término xi/(pi*rb) vale sobre una longitud pi*rb = 0.377 m; repartido sobre la
# longitud de cada U del modelo (0.803 m) da xi/0.803 = 0.387 1/m. El MATLAB aplicaba
# 0.8244 1/m sobre 0.803 m, es decir 2.1 veces la pérdida por curva.
XI_CURVA = 0.3108
LONGITUD_CURVA = 0.803

def qz_local(z, c):
    """
    Flux local sobre la superficie interna [W/m2]. Sin perfil: qz constante. Con perfil
    (c["qz_perfil"] = (z, factor), factor de forma con media 1 sobre el serpentín, que
    viene de la simulación del firebox, firebox.py) el flux es qz·factor(z): qz sigue
    siendo el flux medio y el ciclo lo sigue ajustando para la COT.
    """
    perfil = c.get("qz_perfil")
    if perfil is None:
        return c["qz"]
    return c["qz"] * float(np.interp(z, perfil[0], perfil[1]))


def en_curva(z):
    return any(a < z < b for a, b in CURVAS_Z)

N_TUBOS = len(CURVAS_Z) + 1   # tramos rectos del serpentín (10)

def indice_tubo(z):
    """Tramo recto (0..N_TUBOS-1) al que pertenece z; una curva cuenta con el tubo anterior."""
    return sum(1 for a, b in CURVAS_Z if z >= b)

def rugosidad_local_m(z, e):
    """Rugosidad absoluta [m] en z: un valor para todo el serpentín o uno por tubo."""
    r = e.get("rugosidad_m", 0.0)
    if np.ndim(r) == 0:
        return float(r)
    return float(r[min(indice_tubo(z), len(r) - 1)])

def factor_darcy(Re, rug_rel):
    """
    Factor de fricción de Darcy. Tubo liso (rug_rel = 0): correlación original del modelo,
    f = 0.184 Re^-0.2. Tubo rugoso: Colebrook-White, resuelta por iteración de punto fijo.
    """
    if rug_rel <= 0.0:
        return 0.184 * Re**(-0.2)
    x = 1.0 / math.sqrt(0.184 * Re**(-0.2))
    for _ in range(8):
        x = -2.0 * math.log10(rug_rel / 3.7 + 2.51 * x / Re)
    return 1.0 / x**2

# Factor sobre k5 ajustado con las cromatografías de planta (1.0 = valor del MATLAB)
FACTOR_K5 = 0.1
# Factor sobre k1 (C2H6 -> C2H4 + H2) ajustado con la conversión de las corridas 4-7 de la
# tesis simuladas con el perfil de flux del firebox (ver ZONA_RADIANTE.md): con 1.0 el
# modelo acoplado da +3.9 puntos de conversión sobre la planta; con 0.8, +0.1.
FACTOR_K1 = 0.8

# Cinética de coque (ver condiciones_constantes)
A_COQUE = 6.15e6       # [kg/m2.h / (mol/m3)^n], calibrado: ~90 días a carga típica y COT 1520 °F
                       # (con FACTOR_K1 = 0.8 y la forma de flux típica; antes 6.45e6 con flux uniforme)
EA_COQUE = 2.24e5      # J/mol
N_COQUE = 1.34

# Criterios de fin de corrida del HRT (tesis, cap. 3)
T_PIEL_MAX_K = 1324.0          # 1925 °F
DELTA_PIN_MAX_PA = 5.0 * 6894.757293168361   # +5 psi en la presión de entrada

# Composición másica de la carga por defecto: data sheet del HRT N°2 (diseño, 60 % conv.)
COMPOSICION_CARGA_DEFECTO = {
    "C2H6": 0.97164, "C2H4": 0.00364, "H2": 0.0, "C3H8": 0.01598,
    "CH4": 0.00581, "C3H6": 0.00294, "C2H2": 0.0, "C4H6": 0.0,
}

# -----------------------------------------------------------------------------
# ENTRADAS DEL USUARIO
# -----------------------------------------------------------------------------
def obtener_entradas_usuario():
    """
    Ajusta aquí las variables principales de operación.
    Unidades:
    - Tin_F           : °F
    - Pin_psi         : psi
    - FeH_lb_h        : lb/h de carga hidrocarburo
    - FeV_lb_h        : lb/h de vapor de agua
    - dias_operacion  : días
    - qz_BTU_h_ft2    : BTU/h-ft²
    """
    # Valores por defecto: data sheet del HRT N°2 por serpentín (diseño, 60 % de conversión).
    # qz = 22500 BTU/h-ft2 (~71 kW/m2 sobre la superficie interna) da ~1118 K a la salida.
    entradas = {
        "Tin_F": 1184.0,            # 913 K
        "Pin_psi": 44.85,           # psia (30.15 psig)
        "FeH_lb_h": 4471.0,         # 17884 lb/h por horno / 4 serpentines
        "FeV_lb_h": 1788.5,         # vapor/carga = 0.40
        "dias_operacion": 0.0,      # días
        "qz_BTU_h_ft2": 22500.0,    # flux sobre la superficie interna
        "rugosidad_mm": 0.0,        # 0 = liso; número o lista por tubo (ver MODELO_COQUE.md)
        # Azufrados y DMDS (provisional, ver AZUFRADOS.md)
        "dmds_ppm": 0.0,              # ppm masa sobre la carga de hidrocarburo
        "dmds_ppm_referencia": None,  # dosis con la que se calibró el coque (None = sin efecto)
        "azufrados_carga_ppmmol": None,  # None = supuestos de literatura de azufre.py
        "composicion_carga": dict(COMPOSICION_CARGA_DEFECTO),  # fracciones másicas
    }
    return entradas

# -----------------------------------------------------------------------------
# CONDICIONES Y CONSTANTES
# -----------------------------------------------------------------------------
def condiciones_constantes(Tin, qz_w_m2):
    c = {}

    c["R"] = 8.314472  # J/mol/K = Pa.m3/mol/K

    # ko [s-1 o L*mol-1*s-1] según MATLAB
    c["ko1"] = 4.65e13 * FACTOR_K1
    c["ko2"] = 3.85e11
    c["ko3"] = 5.89e10
    c["ko4"] = 4.69e10
    # k5 (C3H6 <-> C2H2 + CH4): el MATLAB usaba 6.81e8 (Sundaram-Froment da 9.814e8).
    # Ajustado contra 6 cromatografías de planta (oct. 2016): ver AJUSTE_K5.md.
    c["ko5"] = 6.81e8 * FACTOR_K5
    c["ko6"] = 1.03e9
    c["ko7"] = 6.37e23
    c["ko8"] = 7.08e10
    c["ko9"] = 1.93e7

    c["Ea1"] = 2.73e5
    c["Ea2"] = 2.73e5
    c["Ea3"] = 2.15e5
    c["Ea4"] = 2.12e5
    c["Ea5"] = 1.54e5
    c["Ea6"] = 1.73e5
    c["Ea7"] = 5.3e5
    c["Ea8"] = 2.53e5
    c["Ea9"] = 208600.0

    c["pmH2"]   = 2.00
    c["pmCH4"]  = 16.04
    c["pmC2H2"] = 26.04
    c["pmC2H4"] = 28.05
    c["pmC2H6"] = 30.07
    c["pmC3H6"] = 42.08
    c["pmC3H8"] = 44.10
    c["pmC4H6"] = 54.09
    c["pmH2O"]  = PM_H2O
    c["pmC"]    = 12.00

    c["pmj"] = np.array([
        c["pmH2"], c["pmCH4"], c["pmC2H2"], c["pmC2H4"], c["pmC2H6"],
        c["pmC3H6"], c["pmC3H8"], c["pmH2O"], c["pmC4H6"]
    ], dtype=float)

    # qz: flux de calor sobre la superficie INTERNA del tubo [W/m2]
    c["qz"] = qz_w_m2
    c["Fr_curva"] = XI_CURVA / LONGITUD_CURVA
    c["DensiC"] = 1600.0          # densidad del coque [kg/m3] (tesis)
    # Cinética de coque (pared): rc [kg/m2.h] = A * exp(-Ea/(R*Ts)) * C_C2H4^n
    # Precursor etileno, Ea y n de Yancheshmeh y Haghighi (2013); A calibrado para que
    # una corrida típica del HRT N°2 llegue a fin de corrida en ~90 días (ver ciclo.py).
    c["A_coque"] = A_COQUE
    c["Ea_coque"] = EA_COQUE
    c["n_coque"] = N_COQUE
    c["bolt"] = 5.67e-8
    c["lant"] = 29.6

    c["lanc"] = (0.973 + 0.00634 * (Tin - 273.0)) * (1.0 - 0.5 ** (2.0 / 3.0))
    c["lang"] = -31.74e-3 + 22.011e-5 * Tin - 19.23e-8 * Tin**2 + 16.64e-11 * Tin**3
    return c


def condiciones_entrada(c, entradas_usuario):
    e = {}

    # -------------------------------
    # Conversión de entradas del usuario
    # -------------------------------
    e["Tin"] = F_to_K(entradas_usuario["Tin_F"])
    e["dt"]  = entradas_usuario["dias_operacion"]
    e["Pin"] = psi_to_Pa(entradas_usuario["Pin_psi"])

    # Se convierten a g/s porque el modelo original MATLAB trabaja así
    e["FeH"] = entradas_usuario["FeH_lb_h"] * G_PER_LB / 3600.0
    e["FeV"] = entradas_usuario["FeV_lb_h"] * G_PER_LB / 3600.0

    e["Th"]  = 1374.0

    # Composición másica de la carga (editable desde entradas_usuario["composicion_carga"])
    comp = dict(COMPOSICION_CARGA_DEFECTO)
    comp.update(entradas_usuario.get("composicion_carga", {}) or {})
    total = sum(comp.values())
    if total <= 0:
        raise ValueError("La composición de la carga debe sumar más de 0.")
    for clave in COMPOSICION_CARGA_DEFECTO:
        e["X" + clave] = comp.get(clave, 0.0) / total
    if e["XC2H6"] <= 0:
        raise ValueError("La carga debe contener etano.")
    e["XC"] = 0.0

    e["AH"]   = 167.0
    e["lant"] = 29.6
    e["d"]    = 0.108
    e["de"]   = 0.108 + 0.0156
    e["L"]    = 90.41
    # Rugosidad absoluta de los tubos [mm]: un número para todo el serpentín o una lista
    # con un valor por tubo recto (N_TUBOS). 0 = tubo liso (correlación original).
    # Ajustada por horno con las corridas de planta (ver MODELO_COQUE.md).
    rug = entradas_usuario.get("rugosidad_mm", 0.0) or 0.0
    if np.ndim(rug) == 0:
        e["rugosidad_m"] = float(rug) / 1000.0
    else:
        rug = [float(x) / 1000.0 for x in rug]
        if len(rug) != N_TUBOS:
            raise ValueError(f"La rugosidad por tubo debe tener {N_TUBOS} valores.")
        e["rugosidad_m"] = np.array(rug)

    e["pmH2"]   = 2.00
    e["pmCH4"]  = 16.04
    e["pmC2H2"] = 26.04
    e["pmC2H4"] = 28.05
    e["pmC2H6"] = 30.07
    e["pmC3H6"] = 42.08
    e["pmC3H8"] = 44.10
    e["pmC4H6"] = 54.09
    e["pmH2O"]  = PM_H2O
    e["pmC"]    = 12.00

    e["FMC2H6"] = e["XC2H6"] * e["FeH"] / e["pmC2H6"]
    e["FMC2H4"] = e["XC2H4"] * e["FeH"] / e["pmC2H4"]
    e["FMH2"]   = e["XH2"]   * e["FeH"] / e["pmH2"]
    e["FMC3H8"] = e["XC3H8"] * e["FeH"] / e["pmC3H8"]
    e["FMCH4"]  = e["XCH4"]  * e["FeH"] / e["pmCH4"]
    e["FMC3H6"] = e["XC3H6"] * e["FeH"] / e["pmC3H6"]
    e["FMC2H2"] = e["XC2H2"] * e["FeH"] / e["pmC2H2"]
    e["FMC4H6"] = e["XC4H6"] * e["FeH"] / e["pmC4H6"]
    e["FMC"]    = e["XC"]    * e["FeH"] / e["pmC"]
    e["FMV"]    = e["FeV"] / e["pmH2O"]

    e["FMT"] = (
        e["FMC2H6"] + e["FMC2H4"] + e["FMH2"] + e["FMC3H8"] + e["FMCH4"] +
        e["FMC3H6"] + e["FMC2H2"] + e["FMC4H6"] + e["FMC"] + e["FMV"]
    )

    e["PME"] = (
        e["FMC2H6"] * e["pmC2H6"] + e["FMC2H4"] * e["pmC2H4"] + e["FMH2"] * 2.0 +
        e["FMC3H8"] * e["pmC3H8"] + e["FMCH4"] * e["pmCH4"] + e["FMC3H6"] * e["pmC3H6"] +
        e["FMC2H2"] * e["pmC2H2"] + e["FMC4H6"] * e["pmC4H6"] + e["FMC"] * e["pmC"] +
        e["FMV"] * e["pmH2O"]
    ) / (1000.0 * e["FMT"])

    Tin = e["Tin"]
    R = c["R"]

    e["ECpC2H6"] = R * (1.131 + 19.225e-3 * Tin - 5.561e-6 * Tin**2)
    e["ECpC2H4"] = R * (1.424 + 14.394e-3 * Tin - 4.392e-6 * Tin**2)
    e["ECpH2"]   = R * (3.249 + 0.422e-3 * Tin + 0.083e5 * Tin**(-2))
    e["ECpC3H8"] = R * (1.213 + 28.785e-3 * Tin - 8.824e-6 * Tin**2)
    e["ECpCH4"]  = R * (1.702 + 9.081e-3 * Tin - 2.164e-6 * Tin**2)
    e["ECpC3H6"] = R * (1.637 + 22.706e-3 * Tin - 6.915e-6 * Tin**2)
    e["ECpC2H2"] = R * (6.132 + 1.952e-3 * Tin - 1.299e5 * Tin**(-2))
    e["ECpC4H6"] = R * (2.734 + 26.786e-3 * Tin - 8.882e-6 * Tin**2)
    e["ECpC"]    = R * (1.771 + 0.771e-3 * Tin - 0.867e5 * Tin**(-2))
    e["ECpH2O"]  = R * (3.47 + 1.450e-3 * Tin + 0.121e5 * Tin**(-2))

    e["ECpprom"] = (
        e["FMC2H6"] * e["ECpC2H6"] + e["FMC2H4"] * e["ECpC2H4"] + e["FMH2"] * e["ECpH2"] +
        e["FMC3H8"] * e["ECpC3H8"] + e["FMCH4"] * e["ECpCH4"] + e["FMC3H6"] * e["ECpC3H6"] +
        e["FMC2H2"] * e["ECpC2H2"] + e["FMC4H6"] * e["ECpC4H6"] + e["FMV"] * e["ECpH2O"] +
        e["FMC"] * e["ECpC"]
    ) / e["FMT"]

    e["dg"] = e["Pin"] * e["PME"] / (c["R"] * e["Tin"])
    e["vg"] = 4.0 * e["FMT"] * e["PME"] / (math.pi * e["d"]**2)

    e["muC2H6"] = (
        -0.4813e-7 + 3.438e-8 * e["Tin"] - 0.90981e-11 * e["Tin"]**2 +
        1.1542e-15 * e["Tin"]**3
    )

    e["REE"] = e["dg"] * e["vg"] * e["d"] / e["muC2H6"]
    e["PrE"] = e["muC2H6"] * e["ECpprom"] / c["lang"]
    e["NuE"] = 0.023 * e["REE"]**0.8 * e["PrE"]**(1.0 / 3.0)
    e["hgE"] = e["NuE"] * c["lang"] / e["d"]

    e["R11"] = 1.0 / (e["hgE"] * math.pi * e["d"] * e["L"])
    e["R21"] = math.log(e["de"] / e["d"]) / (2.0 * math.pi * c["lant"] * e["L"])
    e["RT1"] = e["R11"] + e["R21"]
    e["Tpin"] = math.pi * e["d"] * e["L"] * c["qz"] * e["RT1"] + e["Tin"]

    return e


def condiciones_estadoinicial(e):
    y0 = np.zeros(12, dtype=float)
    y0[0]  = e["XC2H6"] * e["FeH"] / 30.07
    y0[1]  = e["XC2H4"] * e["FeH"] / 28.05
    y0[2]  = e["XH2"]   * e["FeH"] / 2.0
    y0[3]  = e["XC3H8"] * e["FeH"] / 44.1
    y0[4]  = e["XCH4"]  * e["FeH"] / 16.04
    y0[5]  = e["XC3H6"] * e["FeH"] / 42.08
    y0[6]  = e["XC2H2"] * e["FeH"] / 26.04
    y0[7]  = e["XC4H6"] * e["FeH"] / 54.09
    y0[8]  = e["XC"]    * e["FeH"] / 12.0
    y0[9]  = e["FeV"]   / PM_H2O
    y0[10] = e["Tin"]
    y0[11] = e["Pin"]
    return y0

# -----------------------------------------------------------------------------
# PROPIEDADES DE TRANSPORTE
# -----------------------------------------------------------------------------
# Orden de especies en pmj y en las correlaciones:
#   H2, CH4, C2H2, C2H4, C2H6, C3H6, C3H8, H2O, C4H6
def propiedades_puras(T):
    """Viscosidad [Pa.s] y conductividad [W/m.K] de cada especie pura (polinomios cúbicos en T)."""
    amuj = np.array([1.7611, 1.2603, -13.0846, -8.5954, -0.4813, -12.6908, -9.1536, 22.8211, 10.2673]) * 1e-7
    bmuj = np.array([3.4165, 4.3804, 4.3901, 4.3062, 3.4380, 3.8471, 3.5910, 1.7387, 2.6820]) * 1e-8
    cmuj = np.array([-1.8368, -2.4322, -1.8922, -2.0448, -0.90981, -1.7939, -1.8324, 3.2465, 4.0929]) * 1e-11
    dmuj = np.array([5.1147, 7.0981, 4.5670, 5.3453, 1.1542, 4.7431, 5.4096, -14.334, -0.016194]) * 1e-15
    muj = np.maximum(amuj + bmuj * T + cmuj * T**2 + dmuj * T**3, 1e-12)

    alangj = np.array([8.0990, -1.869, -17.600, -17.600, -31.74, -7.584, 1.8580, 7.341, -28.440]) * 1e-3
    blangj = np.array([66.8900, 8.727, 12.000, 12.000, 22.01, 6.101, -0.4698, -1.013, 12.550]) * 1e-5
    clangj = np.array([-0.4158, 11.790, 3.335, 3.335, -19.23, 9.966, 21.7700, 18.010, 7.286]) * 1e-8
    dlangj = np.array([15.6200, -3.614, -1.366, -1.366, 16.64, -3.840, -8.4090, -9.100, -5.109]) * 1e-11
    lambj = np.maximum(alangj + blangj * T + clangj * T**2 + dlangj * T**3, 1e-12)
    return muj, lambj


def propiedades_mezcla(T, xj, pmj):
    """
    Viscosidad y conductividad de la mezcla con la regla de Wilke (Mason-Saxena
    para la conductividad), ponderada con las fracciones molares xj.

    Corrige la versión anterior, que usaba solo la fila del agua, no usaba
    fracciones molares y daba una viscosidad ~20 veces mayor a la real.
    """
    muj, lambj = propiedades_puras(T)
    xj = np.asarray(xj, dtype=float)
    xj = xj / max(xj.sum(), 1e-20)
    mi, mj = np.meshgrid(muj, muj, indexing="ij")
    Mi, Mj = np.meshgrid(pmj, pmj, indexing="ij")
    phi = (1.0 + (mi / mj)**0.5 * (Mj / Mi)**0.25)**2 / (8.0 * (1.0 + Mi / Mj))**0.5
    den = phi @ xj
    mum = float(np.sum(xj * muj / den))
    lamb_mix = float(np.sum(xj * lambj / den))
    return max(mum, 1e-12), max(lamb_mix, 1e-12)


def fracciones_para_propiedades(FC2H6, FC2H4, FH2, FC3H8, FCH4, FC3H6, FC2H2, FC4H6, FH2O):
    """Flujos molares reordenados como pmj: H2, CH4, C2H2, C2H4, C2H6, C3H6, C3H8, H2O, C4H6."""
    return np.array([FH2, FCH4, FC2H2, FC2H4, FC2H6, FC3H6, FC3H8, FH2O, FC4H6], dtype=float)


def espesor_coque(z, e):
    """Espesor local de coque [m] a partir del perfil e["perfil_espesor"] = (z_m, espesor_m)."""
    perfil = e.get("perfil_espesor")
    if perfil is None:
        return 0.0
    return float(np.interp(z, perfil[0], perfil[1]))


def estado_local(z, T, P, F, e, c):
    """
    Propiedades y transferencia de calor locales en la posición z.
    F = flujos molares [C2H6, C2H4, H2, C3H8, CH4, C3H6, C2H2, C4H6, C, H2O] (mol/s).

    - Diámetro libre: d - 2*espesor(z), con el espesor local acumulado en el ciclo.
    - Calor por unidad de longitud: Q' = qz*pi*d (d del tubo limpio): lo fija el fuego
      del horno, no el coque.
    - Ts: temperatura de la superficie del coque (gobierna la deposición).
    - Tpiel: temperatura de piel externa del tubo metálico.
    - rc: velocidad de deposición de coque [kg/m2.h].
    """
    FC2H6, FC2H4, FH2, FC3H8, FCH4, FC3H6, FC2H2, FC4H6, FC, FH2O = F
    FT = max(sum(F), 1e-20)
    PM = (
        FC2H6*30.07 + FC2H4*28.05 + FH2*2.0 + FC3H8*44.1 + FCH4*16.04 +
        FC3H6*42.08 + FC2H2*26.04 + FC4H6*54.09 + FC*12.0 + FH2O*PM_H2O
    ) / (1000.0 * FT)
    dens_gas = P * PM / (c["R"] * T)

    espesor = espesor_coque(z, e)
    d_eff = max(e["d"] - 2.0 * espesor, 1e-3)
    vel_gas = (4.0 * FT * PM) / (math.pi * d_eff**2 * dens_gas)

    xj = fracciones_para_propiedades(FC2H6, FC2H4, FH2, FC3H8, FCH4, FC3H6, FC2H2, FC4H6, FH2O)
    mum, lamb_mix = propiedades_mezcla(T, xj, c["pmj"])
    Re = d_eff * dens_gas * vel_gas / mum

    # Fr = f_Darcy / (2 d). Con rugosidad 0 es la correlación original 0.092 Re^-0.2 / d.
    Fr = factor_darcy(Re, rugosidad_local_m(z, e) / d_eff) / (2.0 * d_eff)
    if en_curva(z):
        Fr += c["Fr_curva"]

    R = c["R"]
    Cp_molar = (
        FC2H6 * R * (1.131 + 19.225e-3 * T - 5.561e-6 * T**2) +
        FC2H4 * R * (1.424 + 14.394e-3 * T - 4.392e-6 * T**2) +
        FH2   * R * (3.249 + 0.422e-3 * T + 0.083e5 * T**(-2)) +
        FC3H8 * R * (1.213 + 28.785e-3 * T - 8.824e-6 * T**2) +
        FCH4  * R * (1.702 + 9.081e-3 * T - 2.164e-6 * T**2) +
        FC3H6 * R * (1.637 + 22.706e-3 * T - 6.915e-6 * T**2) +
        FC2H2 * R * (6.132 + 1.952e-3 * T - 1.299e5 * T**(-2)) +
        FC4H6 * R * (2.734 + 26.786e-3 * T - 8.882e-6 * T**2) +
        FH2O  * R * (3.47 + 1.450e-3 * T + 0.121e5 * T**(-2)) +
        FC    * R * (1.771 + 0.771e-3 * T - 0.867e5 * T**(-2))
    ) / FT
    Pr = (Cp_molar / PM) * mum / lamb_mix
    Nu = 0.023 * Re**0.8 * Pr**(1.0 / 3.0) * (e["muC2H6"] / mum)**0.14
    hg = Nu * lamb_mix / d_eff

    Q_lin = qz_local(z, c) * math.pi * e["d"]              # W/m
    Ts = T + Q_lin / (hg * math.pi * d_eff)
    lanc = (0.973 + 0.00634 * (Ts - 273.0)) * (1.0 - 0.5**(2.0 / 3.0))
    T_metal_int = Ts + Q_lin * math.log(e["d"] / d_eff) / (2.0 * math.pi * lanc)
    Tpiel = T_metal_int + Q_lin * math.log(e["de"] / e["d"]) / (2.0 * math.pi * c["lant"])

    C_C2H4 = (FC2H4 / FT) * P / (R * T)                    # mol/m3
    rc = c["A_coque"] * math.exp(-c["Ea_coque"] / (R * Ts)) * max(C_C2H4, 0.0)**c["n_coque"]

    return dict(PM=PM, dens_gas=dens_gas, espesor=espesor, d_eff=d_eff, vel_gas=vel_gas,
                mum=mum, lamb_mix=lamb_mix, Re=Re, Fr=Fr, hg=hg, Q_lin=Q_lin,
                Ts=Ts, Tpiel=Tpiel, rc=rc)

# -----------------------------------------------------------------------------
# SISTEMA DE ECUACIONES (CORE PROTEGIDO)
# -----------------------------------------------------------------------------
def sistem_pirop(z, y, c, e):
    dydz = np.zeros(12, dtype=float)

    FC2H6 = max(y[0], 0.0)
    FC2H4 = max(y[1], 0.0)
    FH2   = max(y[2], 0.0)
    FC3H8 = max(y[3], 0.0)
    FCH4  = max(y[4], 0.0)
    FC3H6 = max(y[5], 0.0)
    FC2H2 = max(y[6], 0.0)
    FC4H6 = max(y[7], 0.0)
    FC    = max(y[8], 0.0)
    FH2O  = max(y[9], 1e-20)
    T     = max(y[10], 300.0)
    P     = max(y[11], 1.0)

    k1 = c["ko1"] * math.exp(-c["Ea1"] / (c["R"] * T))
    k2 = c["ko2"] * math.exp(-c["Ea2"] / (c["R"] * T))
    k3 = c["ko3"] * math.exp(-c["Ea3"] / (c["R"] * T))
    k4 = c["ko4"] * math.exp(-c["Ea4"] / (c["R"] * T))
    k5 = c["ko5"] * math.exp(-c["Ea5"] / (c["R"] * T))
    k6 = c["ko6"] * math.exp(-c["Ea6"] / (c["R"] * T))
    k7 = c["ko7"] * math.exp(-c["Ea7"] / (c["R"] * T))
    k8 = c["ko8"] * math.exp(-c["Ea8"] / (c["R"] * T))

    KK1 = 8.9e-3 / math.exp((-136330.0 / 8.314) * ((1.0 / 1048.0) - (1.0 / T)))
    KK5 = 9.85e-3 / math.exp((-133450.0 / 8.314) * ((1.0 / 1048.0) - (1.0 / T)))

    FT = max(np.sum(y[0:10]), 1e-20)

    Ctot = P / (c["R"] * T)
    r1 = k1 * ((FC2H6 / FT) * Ctot - ((FC2H4 * FH2) / (1000.0 * KK1 * FT**2)) * (Ctot**2))
    r2 = k2 * ((FC2H6 / FT) * Ctot)
    r3 = k3 * ((FC3H8 / FT) * Ctot)
    r4 = k4 * ((FC3H8 / FT) * Ctot)
    r5 = k5 * ((FC3H6 / FT) * Ctot - ((FC2H2 * FCH4) / (1000.0 * KK5 * FT**2)) * (Ctot**2))
    r6 = k6 * ((FC2H2 * FC2H4 / FT**2) * (Ctot**2))
    r7 = k7 * ((FC2H6 / FT) * Ctot)
    r8 = k8 * ((FC2H6 * FC2H4 / FT**2) * (Ctot**2))

    CpC2H6 = c["R"] * (1.131 + 19.225e-3 * T - 5.561e-6 * T**2)
    CpC2H4 = c["R"] * (1.424 + 14.394e-3 * T - 4.392e-6 * T**2)
    CpH2   = c["R"] * (3.249 + 0.422e-3 * T + 0.083e5 * T**(-2))
    CpC3H8 = c["R"] * (1.213 + 28.785e-3 * T - 8.824e-6 * T**2)
    CpCH4  = c["R"] * (1.702 + 9.081e-3 * T - 2.164e-6 * T**2)
    CpC3H6 = c["R"] * (1.637 + 22.706e-3 * T - 6.915e-6 * T**2)
    CpC2H2 = c["R"] * (6.132 + 1.952e-3 * T - 1.299e5 * T**(-2))
    CpC4H6 = c["R"] * (2.734 + 26.786e-3 * T - 8.882e-6 * T**2)
    CpC    = c["R"] * (1.771 + 0.771e-3 * T - 0.867e5 * T**(-2))
    CpH2O  = c["R"] * (3.47 + 1.450e-3 * T + 0.121e5 * T**(-2))

    suma_FTCp = (
        FC2H6 * CpC2H6 + FC2H4 * CpC2H4 + FH2 * CpH2 + FC3H8 * CpC3H8 +
        FCH4 * CpCH4 + FC3H6 * CpC3H6 + FC2H2 * CpC2H2 + FC4H6 * CpC4H6 +
        FH2O * CpH2O + FC * CpC
    )

    Cpprom = suma_FTCp / FT

    IcpdtC2H6 = c["R"] * (1.131*T + 19.225e-3/2*T**2 - 5.561e-6/3*T**3) - 9.4914e3
    IcpdtC2H4 = c["R"] * (1.424*T + 14.394e-3/2*T**2 - 4.392e-6/3*T**3) - 8.5196e3
    IcpdtH2   = c["R"] * (3.249*T + 0.422e-3/2*T**2 - 0.083e5*T**(-1)) - 7.9739e3
    IcpdtC3H8 = c["R"] * (1.213*T + 28.785e-3/2*T**2 - 8.824e-6/3*T**3) - 1.2984e4
    IcpdtCH4  = c["R"] * (1.702*T + 9.081e-3/2*T**2 - 2.164e-6/3*T**3) - 7.4104e3
    IcpdtC3H6 = c["R"] * (1.637*T + 22.706e-3/2*T**2 - 6.915e-6/3*T**3) - 1.1931e4
    IcpdtC2H2 = c["R"] * (6.132*T + 1.952e-3/2*T**2 + 1.299e5*T**(-1)) - 1.9538e4  # antes 7.395e5 (error heredado)
    IcpdtC4H6 = c["R"] * (2.734*T + 26.786e-3/2*T**2 - 8.882e-6/3*T**3) - 1.6011e4
    IcpdtC    = c["R"] * (1.771*T + 0.771e-3/2*T**2 + 0.867e5*T**(-1)) - 7.0913e3
    IcpdtH2O  = c["R"] * (3.47*(T-e["Tin"]) + 1.450e-3/2*(T**2-e["Tin"]**2) - 0.121e5*(T**(-1)-e["Tin"]**(-1)))

    dH01 = 136330.0
    dH02 = -11560.0
    dH03 = 124390.0
    dH04 = 82670.0
    dH05 = 133250.0
    dH06 = -170750.0
    dH07 = 71110.0
    dH08 = -23500.0
    dH09 = 52510.0

    dIcpdt1 = IcpdtH2 + IcpdtC2H4 - IcpdtC2H6
    dIcpdt2 = IcpdtCH4 + IcpdtC3H8 - 2.0 * IcpdtC2H6
    dIcpdt3 = IcpdtH2 + IcpdtC3H6 - IcpdtC3H8
    dIcpdt4 = IcpdtCH4 + IcpdtC2H4 - IcpdtC3H8
    dIcpdt5 = IcpdtCH4 + IcpdtC2H2 - IcpdtC3H6
    dIcpdt6 = IcpdtC4H6 - (IcpdtC2H4 + IcpdtC2H2)
    dIcpdt7 = 2.0 * IcpdtCH4 + IcpdtC2H4 - 2.0 * IcpdtC2H6
    dIcpdt8 = IcpdtCH4 + IcpdtC3H6 - (IcpdtC2H4 + IcpdtC2H6)
    dIcpdt9 = IcpdtC - IcpdtC2H4

    dH1 = dH01 + dIcpdt1
    dH2 = dH02 + dIcpdt2
    dH3 = dH03 + dIcpdt3
    dH4 = dH04 + dIcpdt4
    dH5 = dH05 + dIcpdt5
    dH6 = dH06 + dIcpdt6
    dH7 = dH07 + dIcpdt7
    dH8 = dH08 + dIcpdt8
    dH9 = dH09 + dIcpdt9

    suma_rdH = r1*dH1 + r2*dH2 + r3*dH3 + r4*dH4 + r5*dH5 + r6*dH6 + r7*dH7 + r8*dH8

    loc = estado_local(z, T, P, [FC2H6, FC2H4, FH2, FC3H8, FCH4, FC3H6, FC2H2, FC4H6, FC, FH2O], e, c)
    PM, dens_gas, d_eff, vel_gas, Fr = loc["PM"], loc["dens_gas"], loc["d_eff"], loc["vel_gas"], loc["Fr"]

    A = math.pi * d_eff**2 / 4.0

    dydz[0] = A * (-r1 - 2.0*r2 - 2.0*r7 - r8)
    dydz[1] = A * (r1 + r4 - r6 + r7 - r8)
    dydz[2] = A * (r1 + r3)
    dydz[3] = A * (r2 - r3 - r4)
    dydz[4] = A * (r2 + r4 + r5 + 2.0*r7 + r8)
    dydz[5] = A * (r3 - r5 + r8)
    dydz[6] = A * (r5 - r6)
    dydz[7] = A * r6
    # Coque depositado acumulado [mol C/s] (rc en kg/m2.h -> mol/m2.s)
    dydz[8] = math.pi * d_eff * loc["rc"] / (3600.0 * 0.012)
    dydz[9] = 0.0

    # Balance de energía: calor por unidad de longitud Q' = qz * pi * d (qz = flux
    # referido a la superficie interna del tubo limpio).
    dydz[10] = (loc["Q_lin"] + A * (-suma_rdH)) / suma_FTCp

    # Cantidad de movimiento (Froment-Bischoff). sum_dydz se calcula DESPUÉS de los
    # balances de masa; antes valía 0 y se perdía el término d(1/M)/dz.
    sum_dydz = np.sum(dydz[0:10])
    denom = ((1.0 / (P * PM)) - (P / (c["R"] * T * (dens_gas * vel_gas)**2)))
    dydz[11] = (
        ((4.0 * sum_dydz) / (math.pi * d_eff**2 * dens_gas * vel_gas) + (((1.0 / T) * dydz[10] + Fr) / PM))
    ) / denom

    return dydz

# -----------------------------------------------------------------------------
# SIMULACIÓN
# -----------------------------------------------------------------------------
class ColapsoPresion(RuntimeError):
    """La presión cae por debajo de 0.3 bar dentro del serpentín."""


def preparar_modelo(entradas_usuario, qz_w_m2=None, Pin_Pa=None, perfil_espesor=None):
    """Arma constantes (c), entradas (e) y estado inicial (y0)."""
    if qz_w_m2 is None:
        qz_w_m2 = qz_btu_h_ft2_to_w_m2(entradas_usuario["qz_BTU_h_ft2"])
    Tin = F_to_K(entradas_usuario["Tin_F"])
    c = condiciones_constantes(Tin, qz_w_m2)
    e = condiciones_entrada(c, entradas_usuario)
    if Pin_Pa is not None:
        e["Pin"] = Pin_Pa
    # Efecto provisional del DMDS sobre el coque, relativo a la dosis de calibración (azufre.py)
    import azufre
    c["factor_coque_dmds"] = azufre.factor_coque_dmds(
        entradas_usuario.get("dmds_ppm"), entradas_usuario.get("dmds_ppm_referencia"))
    c["A_coque"] *= c["factor_coque_dmds"]
    e["perfil_espesor"] = perfil_espesor
    # Forma del flux a lo largo del serpentín (firebox.py). Sin la clave "perfil_flux" se usa
    # la forma típica de la celda KTI (firebox.FLUX_TIPICO), con la que se ajustó FACTOR_K1;
    # "uniforme" o None = flux uniforme (como el MATLAB de la tesis).
    perfil = entradas_usuario.get("perfil_flux", "tipico")
    if isinstance(perfil, str):
        if perfil == "uniforme":
            perfil = None
        else:
            import firebox
            perfil = firebox.perfil_tipico(e["L"])
    c["qz_perfil"] = perfil
    y0 = condiciones_estadoinicial(e)
    return c, e, y0


def integrar(c, e, y0, n_puntos=500, rtol=1e-6):
    """Integra el serpentín. Lanza ColapsoPresion si la presión cae por debajo de 0.3 bar."""
    zf = e["L"]

    def colapso_presion(z, y):
        return y[11] - 3.0e4
    colapso_presion.terminal = True

    sol = solve_ivp(
        fun=lambda z, y: sistem_pirop(z, y, c, e),
        t_span=(0.0, zf),
        y0=y0,
        method="BDF",
        t_eval=np.linspace(0.0, zf, n_puntos),
        rtol=rtol,
        atol=1e-9,
        max_step=0.5,
        events=colapso_presion,
    )
    z_fin = sol.t[-1] if sol.t.size else 0.0
    if sol.status == 1 or (not sol.success and z_fin < zf - 1e-6):
        z_alcanzado = sol.t_events[0][0] if sol.t_events and len(sol.t_events[0]) else z_fin
        raise ColapsoPresion(
            f"La presión colapsa a z = {z_alcanzado:.1f} m de {zf:.1f} m (bloqueo hidráulico). "
            "Revise la presión de entrada, el flujo o el coque acumulado."
        )
    if not sol.success:
        raise RuntimeError(f"Falló la integración: {sol.message}")
    return sol


def tasa_coque_perfil(z, y, e, c):
    """Velocidad local de deposición de coque rc(z) [kg/m2.h] para una solución dada."""
    rc = np.empty(len(z))
    for i, zi in enumerate(z):
        F = np.maximum(y[0:10, i], 0.0)
        F[9] = max(F[9], 1e-20)
        rc[i] = estado_local(zi, y[10, i], y[11, i], F, e, c)["rc"]
    return rc


def avanzar_espesor(perfil, z, rc, dias, c):
    """Suma al perfil de espesor [m] lo depositado en 'dias' días con la tasa rc(z) [kg/m2.h]."""
    if perfil is None:
        perfil = (z, np.zeros_like(z))
    esp = np.interp(z, perfil[0], perfil[1]) + rc * 24.0 * dias / c["DensiC"]
    return (np.asarray(z, dtype=float), esp)


def resolver_reactor_core(entradas_usuario, perfil_espesor=None):
    """
    Resuelve el serpentín con las entradas del usuario (qz y presión de entrada fijos).

    Si dias_operacion > 0 y no se da un perfil de coque, el coque se acumula por pasos
    de hasta 2 días con qz y presión de entrada constantes. Para simular un ciclo
    controlando la temperatura de salida, use ciclo.simular_ciclo().
    """
    c, e, y0 = preparar_modelo(entradas_usuario, perfil_espesor=perfil_espesor)
    dias = float(entradas_usuario.get("dias_operacion", 0.0) or 0.0)

    print("Iniciando integración...")
    if perfil_espesor is None and dias > 0:
        n_pasos = max(1, int(math.ceil(dias / 2.0)))
        paso = dias / n_pasos
        perfil = None
        for _ in range(n_pasos):
            e["perfil_espesor"] = perfil
            sol = integrar(c, e, y0, n_puntos=200, rtol=1e-5)
            rc = tasa_coque_perfil(sol.t, sol.y, e, c)
            perfil = avanzar_espesor(perfil, sol.t, rc, paso, c)
        e["perfil_espesor"] = perfil

    sol = integrar(c, e, y0)
    print("Integración terminada.")
    df = construir_resultados(sol.t, sol.y, e, c)
    return df, e, c

# -----------------------------------------------------------------------------
# RESULTADOS
# -----------------------------------------------------------------------------
def construir_resultados(z, y, e, c):
    cols = [
        "FC2H6", "FC2H4", "FH2", "FC3H8", "FCH4", "FC3H6",
        "FC2H2", "FC4H6", "FC", "FH2O", "T_K", "P_Pa"
    ]
    df = pd.DataFrame(y.T, columns=cols)
    df.insert(0, "z_m", z)

    locales = []
    for i, zi in enumerate(z):
        F = np.maximum(y[0:10, i], 0.0)
        F[9] = max(F[9], 1e-20)
        locales.append(estado_local(zi, max(y[10, i], 300.0), max(y[11, i], 1.0), F, e, c))

    df["Tp_K"] = [l["Tpiel"] for l in locales]          # piel externa del tubo
    df["Ts_coque_K"] = [l["Ts"] for l in locales]       # superficie del coque
    df["Coke_mm"] = [1000.0 * l["espesor"] for l in locales]
    df["Coke_g_m2_h"] = [1000.0 * l["rc"] for l in locales]
    df["Reduccion_diam_pct"] = [100.0 * 2.0 * l["espesor"] / e["d"] for l in locales]
    df["Coke_g_s"] = 12.0 * df["FC"]                     # coque depositándose, acumulado en z

    FT = df[["FC2H6","FC2H4","FH2","FC3H8","FCH4","FC3H6","FC2H2","FC4H6","FC","FH2O"]].sum(axis=1)

    df["Etano_lb_h"]      = mols_to_lbh(df["FC2H6"], 30.07)
    df["Etileno_lb_h"]    = mols_to_lbh(df["FC2H4"], 28.05)
    df["Hidrogeno_lb_h"]  = mols_to_lbh(df["FH2"], 2.0)
    df["Propano_lb_h"]    = mols_to_lbh(df["FC3H8"], 44.10)
    df["Metano_lb_h"]     = mols_to_lbh(df["FCH4"], 16.04)
    df["Propileno_lb_h"]  = mols_to_lbh(df["FC3H6"], 42.08)
    df["Acetileno_lb_h"]  = mols_to_lbh(df["FC2H2"], 26.04)
    df["Butadieno_lb_h"]  = mols_to_lbh(df["FC4H6"], 54.09)
    df["Coque_lb_h"]      = mols_to_lbh(df["FC"], 12.00)
    df["Agua_lb_h"]       = mols_to_lbh(df["FH2O"], PM_H2O)

    df["Etano_vv_pct"]      = 100.0 * df["FC2H6"] / safe_pos(FT)
    df["Etileno_vv_pct"]    = 100.0 * df["FC2H4"] / safe_pos(FT)
    df["Hidrogeno_vv_pct"]  = 100.0 * df["FH2"]   / safe_pos(FT)
    df["Propano_vv_pct"]    = 100.0 * df["FC3H8"] / safe_pos(FT)
    df["Metano_vv_pct"]     = 100.0 * df["FCH4"]  / safe_pos(FT)
    df["Propileno_vv_pct"]  = 100.0 * df["FC3H6"] / safe_pos(FT)
    df["Acetileno_vv_pct"]  = 100.0 * df["FC2H2"] / safe_pos(FT)
    df["Butadieno_vv_pct"]  = 100.0 * df["FC4H6"] / safe_pos(FT)
    df["Coque_vv_pct"]      = 100.0 * df["FC"]    / safe_pos(FT)
    df["Agua_vv_pct"]       = 100.0 * df["FH2O"]  / safe_pos(FT)

    df["T_F"] = K_to_F(df["T_K"])
    df["Tp_F"] = K_to_F(df["Tp_K"])
    df["P_psi"] = Pa_to_psi(df["P_Pa"])
    df["z_ft"] = df["z_m"] * M_TO_FT

    F0_eth = e["XC2H6"] * e["FeH"] / 30.07
    df["Conversion_etano_pct"] = ((F0_eth - df["FC2H6"]) / F0_eth) * 100.0

    return df

# -----------------------------------------------------------------------------
# BALANCE DE MASA EN EXTREMOS
# -----------------------------------------------------------------------------
def construir_balance_masa_extremos(df):
    componentes = [
        ("Etano",      "FC2H6", 30.07),
        ("Etileno",    "FC2H4", 28.05),
        ("Hidrogeno",  "FH2",    2.00),
        ("Propano",    "FC3H8", 44.10),
        ("Metano",     "FCH4",  16.04),
        ("Propileno",  "FC3H6", 42.08),
        ("Acetileno",  "FC2H2", 26.04),
        ("Butadieno",  "FC4H6", 54.09),
        ("Coque",      "FC",    12.00),
        ("Agua",       "FH2O",  PM_H2O),
    ]

    fila_in = df.iloc[0]
    fila_out = df.iloc[-1]

    total_mol_in = sum(float(fila_in[col]) for _, col, _ in componentes)
    total_mol_out = sum(float(fila_out[col]) for _, col, _ in componentes)

    total_mass_in = sum(float(fila_in[col]) * mw for _, col, mw in componentes)
    total_mass_out = sum(float(fila_out[col]) * mw for _, col, mw in componentes)

    registros = []
    for nombre, col, mw in componentes:
        Fmol_in = float(fila_in[col])
        Fmol_out = float(fila_out[col])

        Fmass_in_g_s = Fmol_in * mw
        Fmass_out_g_s = Fmol_out * mw

        xmol_in = Fmol_in / total_mol_in if total_mol_in > 0 else 0.0
        xmol_out = Fmol_out / total_mol_out if total_mol_out > 0 else 0.0

        xmass_in = Fmass_in_g_s / total_mass_in if total_mass_in > 0 else 0.0
        xmass_out = Fmass_out_g_s / total_mass_out if total_mass_out > 0 else 0.0

        registros.append({
            "Componente": nombre,
            "F_mol_Entrada_mol_s": Fmol_in,
            "F_mol_Salida_mol_s": Fmol_out,
            "F_mas_Entrada_lb_h": mols_to_lbh(Fmol_in, mw),
            "F_mas_Salida_lb_h": mols_to_lbh(Fmol_out, mw),
            "x_mol_Entrada": xmol_in,
            "x_mol_Salida": xmol_out,
            "x_mas_Entrada": xmass_in,
            "x_mas_Salida": xmass_out,
        })

    balance_df = pd.DataFrame(registros)

    totales = pd.DataFrame([{
        "Componente": "TOTAL",
        "F_mol_Entrada_mol_s": balance_df["F_mol_Entrada_mol_s"].sum(),
        "F_mol_Salida_mol_s": balance_df["F_mol_Salida_mol_s"].sum(),
        "F_mas_Entrada_lb_h": balance_df["F_mas_Entrada_lb_h"].sum(),
        "F_mas_Salida_lb_h": balance_df["F_mas_Salida_lb_h"].sum(),
        "x_mol_Entrada": balance_df["x_mol_Entrada"].sum(),
        "x_mol_Salida": balance_df["x_mol_Salida"].sum(),
        "x_mas_Entrada": balance_df["x_mas_Entrada"].sum(),
        "x_mas_Salida": balance_df["x_mas_Salida"].sum(),
    }])

    balance_df = pd.concat([balance_df, totales], ignore_index=True)
    return balance_df

def imprimir_balance_masa_consola(balance_df):
    print("\n" + "="*110)
    print("BALANCE DE MASA EN EXTREMOS DEL REACTOR")
    print("="*110)

    df_show = balance_df.copy()

    columnas_num = [
        "F_mol_Entrada_mol_s", "F_mol_Salida_mol_s",
        "F_mas_Entrada_lb_h", "F_mas_Salida_lb_h",
        "x_mol_Entrada", "x_mol_Salida",
        "x_mas_Entrada", "x_mas_Salida"
    ]

    for col in columnas_num:
        df_show[col] = df_show[col].map(lambda x: f"{x:,.6f}")

    print(df_show.to_string(index=False))
    print("="*110)

# -----------------------------------------------------------------------------
# GRÁFICAS
# -----------------------------------------------------------------------------
def estilo_ejes(ax, title, xlabel, ylabel):
    ax.set_title(title, fontweight="bold")
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.grid(True, alpha=0.25)

def plot_panel_principal(df):
    fig, axs = plt.subplots(2, 2, figsize=(15, 10))
    fig.suptitle("Pirolisis de Etano - Panel Ejecutivo (Unidades Inglesas)", fontsize=16, fontweight="bold")

    ax = axs[0, 0]
    ax.plot(df["z_ft"], df["Etano_lb_h"], label="Etano [lb/h]")
    ax.plot(df["z_ft"], df["Etileno_lb_h"], label="Etileno [lb/h]")
    estilo_ejes(ax, "Etano y Etileno", "Longitud del reactor [ft]", "Flujo másico [lb/h]")
    ax.legend()

    ax = axs[0, 1]
    ax2 = ax.twinx()
    ax.plot(df["z_ft"], df["Coke_g_m2_h"], label="Coque [g/m²·h]")
    ax2.plot(df["z_ft"], df["Coke_g_s"], label="Coque [g/s]")
    estilo_ejes(ax, "Formación de coque", "Longitud del reactor [ft]", "g/m²·h")
    ax2.set_ylabel("g/s")
    lines1, labels1 = ax.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, labels1 + labels2, loc="upper left")

    ax = axs[1, 0]
    ax.plot(df["z_ft"], df["Hidrogeno_lb_h"], label="H₂ [lb/h]")
    estilo_ejes(ax, "Producción de Hidrógeno", "Longitud del reactor [ft]", "Flujo másico [lb/h]")
    ax.legend()

    ax = axs[1, 1]
    ax.plot(df["z_ft"], df["Propano_lb_h"], label="Propano [lb/h]")
    estilo_ejes(ax, "Propano", "Longitud del reactor [ft]", "Flujo másico [lb/h]")
    ax.legend()

    fig.tight_layout()
    fig.savefig("01_panel_ejecutivo_ingles.png", bbox_inches="tight")
    plt.show()

def plot_subproductos(df):
    fig, axs = plt.subplots(2, 2, figsize=(15, 10))
    fig.suptitle("Subproductos - Unidades Inglesas", fontsize=16, fontweight="bold")

    ax = axs[0, 0]
    ax.plot(df["z_ft"], df["Metano_lb_h"], label="Metano [lb/h]")
    estilo_ejes(ax, "Metano", "Longitud del reactor [ft]", "Flujo másico [lb/h]")
    ax.legend()

    ax = axs[0, 1]
    ax.plot(df["z_ft"], df["Propileno_lb_h"], label="Propileno [lb/h]")
    estilo_ejes(ax, "Propileno", "Longitud del reactor [ft]", "Flujo másico [lb/h]")
    ax.legend()

    ax = axs[1, 0]
    ax.plot(df["z_ft"], df["Acetileno_lb_h"], label="Acetileno [lb/h]")
    estilo_ejes(ax, "Acetileno", "Longitud del reactor [ft]", "Flujo másico [lb/h]")
    ax.legend()

    ax = axs[1, 1]
    ax.plot(df["z_ft"], df["Butadieno_lb_h"], label="Butadieno [lb/h]")
    estilo_ejes(ax, "Butadieno", "Longitud del reactor [ft]", "Flujo másico [lb/h]")
    ax.legend()

    fig.tight_layout()
    fig.savefig("02_subproductos_ingles.png", bbox_inches="tight")
    plt.show()

def plot_termico_hidraulico(df):
    fig, axs = plt.subplots(3, 2, figsize=(16, 13))
    fig.suptitle("Térmico e Hidráulico - Unidades Inglesas", fontsize=16, fontweight="bold")

    ax = axs[0, 0]
    ax.plot(df["z_ft"], df["Coke_mm"], label="Espesor coque [mm]")
    estilo_ejes(ax, "Espesor de coque", "Longitud del reactor [ft]", "mm")
    ax.legend()

    ax = axs[0, 1]
    ax.plot(df["z_ft"], df["Agua_lb_h"], label="Agua [lb/h]")
    estilo_ejes(ax, "Vapor de agua", "Longitud del reactor [ft]", "Flujo másico [lb/h]")
    ax.legend()

    ax = axs[1, 0]
    ax.plot(100.0 * df["z_m"] / df["z_m"].iloc[-1], df["Reduccion_diam_pct"], label="Reducción diámetro [%]")
    estilo_ejes(ax, "Reducción de diámetro", "Longitud del reactor [%]", "%")
    ax.legend()

    ax = axs[1, 1]
    ax.plot(df["z_ft"], df["P_psi"], label="Presión [psi]")
    estilo_ejes(ax, "Perfil de presión", "Longitud del reactor [ft]", "psi")
    ax.legend()

    ax = axs[2, 0]
    ax.plot(df["z_ft"], df["T_F"], label="Temperatura proceso [°F]")
    ax.plot(df["z_ft"], df["Tp_F"], label="Temperatura piel [°F]")
    estilo_ejes(ax, "Temperaturas", "Longitud del reactor [ft]", "°F")
    ax.legend()

    ax = axs[2, 1]
    ax.plot(100.0 * df["z_m"] / df["z_m"].iloc[-1], df["Conversion_etano_pct"], label="Conversión de etano [%]")
    estilo_ejes(ax, "Conversión del etano", "Longitud del reactor [%]", "%")
    ax.legend()

    fig.tight_layout()
    fig.savefig("03_termico_hidraulico_ingles.png", bbox_inches="tight")
    plt.show()

def plot_composiciones(df):
    fig, axs = plt.subplots(2, 2, figsize=(15, 10))
    fig.suptitle("Composición volumétrica - % v/v", fontsize=16, fontweight="bold")

    ax = axs[0, 0]
    ax.plot(df["z_ft"], df["Etano_vv_pct"], label="Etano")
    ax.plot(df["z_ft"], df["Etileno_vv_pct"], label="Etileno")
    estilo_ejes(ax, "Etano y Etileno", "Longitud del reactor [ft]", "% v/v")
    ax.legend()

    ax = axs[0, 1]
    ax.plot(df["z_ft"], df["Hidrogeno_vv_pct"], label="H₂")
    ax.plot(df["z_ft"], df["Propano_vv_pct"], label="Propano")
    estilo_ejes(ax, "H₂ y Propano", "Longitud del reactor [ft]", "% v/v")
    ax.legend()

    ax = axs[1, 0]
    ax.plot(df["z_ft"], df["Metano_vv_pct"], label="Metano")
    ax.plot(df["z_ft"], df["Propileno_vv_pct"], label="Propileno")
    estilo_ejes(ax, "Metano y Propileno", "Longitud del reactor [ft]", "% v/v")
    ax.legend()

    ax = axs[1, 1]
    ax.plot(df["z_ft"], df["Acetileno_vv_pct"], label="Acetileno")
    ax.plot(df["z_ft"], df["Butadieno_vv_pct"], label="Butadieno")
    estilo_ejes(ax, "Acetileno y Butadieno", "Longitud del reactor [ft]", "% v/v")
    ax.legend()

    fig.tight_layout()
    fig.savefig("04_composiciones_vv.png", bbox_inches="tight")
    plt.show()

# -----------------------------------------------------------------------------
# EXPORTACIÓN
# -----------------------------------------------------------------------------
def exportar_excel(df, balance_df, entradas_usuario):
    export_cols = [
        "z_m", "z_ft",
        "FC2H6", "FC2H4", "FH2", "FC3H8", "FCH4", "FC3H6", "FC2H2", "FC4H6", "FC", "FH2O",
        "Etano_lb_h", "Etileno_lb_h", "Hidrogeno_lb_h", "Propano_lb_h", "Metano_lb_h",
        "Propileno_lb_h", "Acetileno_lb_h", "Butadieno_lb_h", "Coque_lb_h", "Agua_lb_h",
        "Etano_vv_pct", "Etileno_vv_pct", "Hidrogeno_vv_pct", "Propano_vv_pct",
        "Metano_vv_pct", "Propileno_vv_pct", "Acetileno_vv_pct", "Butadieno_vv_pct", "Coque_vv_pct", "Agua_vv_pct",
        "Coke_mm", "Coke_g_s", "Coke_g_m2_h", "Reduccion_diam_pct",
        "T_K", "Tp_K", "T_F", "Tp_F", "P_Pa", "P_psi", "Conversion_etano_pct"
    ]
    df_out = df[export_cols].copy()

    resumen_entradas = pd.DataFrame({
        "Variable": list(entradas_usuario.keys()),
        "Valor": [str(v) if isinstance(v, dict) else v for v in entradas_usuario.values()]
    })

    with pd.ExcelWriter("ResultsPiro_python_ingles.xlsx", engine="openpyxl") as writer:
        df_out.to_excel(writer, sheet_name="Perfil_Reactor", index=False)
        balance_df.to_excel(writer, sheet_name="Balance_Extremos", index=False)
        resumen_entradas.to_excel(writer, sheet_name="Entradas_Usuario", index=False)

# -----------------------------------------------------------------------------
# PROGRAMA PRINCIPAL
# -----------------------------------------------------------------------------
def Pirolisis_Etano_MaximizarH2():
    entradas_usuario = obtener_entradas_usuario()

    df, e, c = resolver_reactor_core(entradas_usuario)
    balance_df = construir_balance_masa_extremos(df)

    print("Generando gráficas...")
    plot_panel_principal(df)
    plot_subproductos(df)
    plot_termico_hidraulico(df)
    plot_composiciones(df)

    imprimir_balance_masa_consola(balance_df)

    print("\nExportando Excel...")
    exportar_excel(df, balance_df, entradas_usuario)

    print("\nResumen final:")
    print(f"Conversión final etano     = {df['Conversion_etano_pct'].iloc[-1]:.2f} %")
    print(f"Temperatura final proceso  = {df['T_F'].iloc[-1]:.2f} °F")
    print(f"Temperatura final piel     = {df['Tp_F'].iloc[-1]:.2f} °F")
    print(f"Presión final              = {df['P_psi'].iloc[-1]:.2f} psi")
    print(f"H₂ final                   = {df['Hidrogeno_lb_h'].iloc[-1]:.2f} lb/h")
    print(f"Etileno final              = {df['Etileno_lb_h'].iloc[-1]:.2f} lb/h")
    print(f"qz usado                   = {entradas_usuario['qz_BTU_h_ft2']:.2f} BTU/h-ft²")
    print(f"Días de operación          = {entradas_usuario['dias_operacion']:.4f} días")

    print("\nArchivos generados:")
    print(" - ResultsPiro_python_ingles.xlsx")
    print(" - 01_panel_ejecutivo_ingles.png")
    print(" - 02_subproductos_ingles.png")
    print(" - 03_termico_hidraulico_ingles.png")
    print(" - 04_composiciones_vv.png")

    return df, balance_df

if __name__ == "__main__":
    df_resultados, balance_masa = Pirolisis_Etano_MaximizarH2()