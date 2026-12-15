# -*- coding: utf-8 -*-
"""
Límites de operación del horno para revisar si una COT pedida es alcanzable:

- Flux de calor: el qz del modelo es el flux medio sobre la superficie INTERNA del serpentín;
  la hoja KTI da el flux sobre la superficie EXTERNA. Se convierte con d_int/d_ext y se compara
  con el promedio de diseño (17 580 BTU/h·ft²) y con el flux medio del tubo más cargado
  (~28 000 BTU/h·ft², tubo 1, hoja KTI 2).
- Quemadores John Zink PMS-3F: capacidad máxima y normal según los quemadores en servicio
  (filas externas y centrales), en base PCI del gas combustible, y presión de cabezal que
  haría falta para entregar la energía pedida (curvas del fabricante, firebox.CURVA_PMS3F).
"""

import numpy as np

import firebox as fb
import gas_combustible as gc

FLUX_DISENO_PROM_EXT = 17580.0      # BTU/h·ft², área externa (hoja KTI)
FLUX_DISENO_TUBO_MAX_EXT = 28000.0  # BTU/h·ft², media del tubo más cargado (hoja KTI 2, leída del gráfico)
TOLERANCIA_TUBO = 1.05              # se avisa por encima de +5 % (el valor de diseño es aproximado)
P_CABEZAL_MAX_PSIG = 29.7           # presión máxima de las curvas del fabricante (gas A)
_g = fb.geometria_kti()
N_EXTERNAS = sum(1 for q in _g["quemadores"] if not q[4])
N_CENTRALES = sum(1 for q in _g["quemadores"] if q[4])
H_VAP_KJ_MOL = 44.01                # calor latente del agua a 25 °C


def relacion_pci_pcs(gas_combustible=None):
    """PCI/PCS del gas: PCS = PCI + agua formada × calor latente."""
    y = gc._normalizar(gas_combustible or gc.GAS_DISENO_KTI)
    pci = gc.combustion(gas_combustible=gas_combustible, exceso_aire=0.15)["PCI_kJ_mol"]
    agua = sum(f * gc.ATOMOS[k][1] / 2.0 for k, f in y.items() if k != "H2O")
    return pci / (pci + agua * H_VAP_KJ_MOL)


def capacidad_quemadores(n_ext=N_EXTERNAS, n_cen=N_CENTRALES, gas_combustible=None):
    """Capacidad normal y máxima de los quemadores en servicio [MMBtu/h, PCI]."""
    r = relacion_pci_pcs(gas_combustible)
    Q = fb.QUEMADOR_PMS3F
    normal = n_ext * Q["externa"]["normal"] + n_cen * Q["central"]["normal"]
    maximo = n_ext * Q["externa"]["maximo"] + n_cen * Q["central"]["maximo"]
    minimo = (n_ext + n_cen) * Q["externa"]["minimo"]
    return dict(normal_PCI=normal * r, maximo_PCI=maximo * r, minimo_PCI=minimo * r, relacion_PCI_PCS=r)


def presion_cabezal_requerida(Q_PCI_MMBtu_h, n_ext=N_EXTERNAS, n_cen=N_CENTRALES, gas_combustible=None):
    """Presión de gas en el cabezal [psig] que da la energía pedida con los quemadores en servicio,
    según las curvas del fabricante (gas de diseño A; para otro gas es aproximada)."""
    if n_ext + n_cen <= 0:
        return float("nan")
    Q_pcs = Q_PCI_MMBtu_h / relacion_pci_pcs(gas_combustible)

    def total(P):
        return n_ext * fb.liberacion_quemador(P, "externa") + n_cen * fb.liberacion_quemador(P, "central")

    lo, hi = 0.0, 60.0
    if total(hi) < Q_pcs:
        return float("inf")
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if total(mid) < Q_pcs:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def flux_externo(qz_int_btu_h_ft2, perfil, d_int, d_ext, L_total):
    """Flux medio externo y flux medio del tubo más cargado [BTU/h·ft²], con la forma del flux."""
    ext = qz_int_btu_h_ft2 * d_int / d_ext
    if perfil is None:
        return ext, ext
    z, f = perfil
    rectos, _ = fb._tramos_serpentin(L_total)
    medias = []
    for a, b in rectos:
        zz = np.linspace(a, b, 200)
        medias.append(float(np.interp(zz, z, f).mean()))
    return ext, ext * max(medias)


def evaluar(qz_int_btu_h_ft2, perfil, d_int, d_ext, L_total, energia_PCI_MMBtu_h,
            n_ext=N_EXTERNAS, n_cen=N_CENTRALES, gas_combustible=None):
    """Tabla de límites y lista de alertas (nivel, texto)."""
    prom, tubo_max = flux_externo(qz_int_btu_h_ft2, perfil, d_int, d_ext, L_total)
    cap = capacidad_quemadores(n_ext, n_cen, gas_combustible)
    P_req = presion_cabezal_requerida(energia_PCI_MMBtu_h, n_ext, n_cen, gas_combustible)
    filas = [
        ("Flux medio sobre superficie interna (qz del modelo)", qz_int_btu_h_ft2, None, "BTU/h·ft²"),
        ("Flux medio sobre superficie externa", prom, FLUX_DISENO_PROM_EXT, "BTU/h·ft²"),
        ("Flux medio del tubo más cargado (externo)", tubo_max, FLUX_DISENO_TUBO_MAX_EXT, "BTU/h·ft²"),
        ("Energía liberada requerida (PCI)", energia_PCI_MMBtu_h, cap["maximo_PCI"], "MMBtu/h"),
        ("Capacidad normal de los quemadores en servicio (PCI)", cap["normal_PCI"], None, "MMBtu/h"),
        ("Quemadores en servicio (externos + centrales)", n_ext + n_cen, N_EXTERNAS + N_CENTRALES, ""),
        ("Presión de cabezal requerida (curva del fabricante)", P_req, P_CABEZAL_MAX_PSIG, "psig"),
    ]
    alertas = []
    if energia_PCI_MMBtu_h > cap["maximo_PCI"]:
        alertas.append(("error", f"La energía requerida ({energia_PCI_MMBtu_h:.1f} MMBtu/h PCI) supera la capacidad "
                                 f"máxima de los {n_ext + n_cen} quemadores en servicio ({cap['maximo_PCI']:.1f}). "
                                 "La COT pedida no es alcanzable: hay que bajar la COT o la carga, o poner más quemadores."))
    elif not np.isfinite(P_req) or P_req > P_CABEZAL_MAX_PSIG:
        alertas.append(("error", f"La presión de cabezal requerida ({P_req:.1f} psig) supera el máximo de la curva "
                                 f"({P_CABEZAL_MAX_PSIG} psig)."))
    elif energia_PCI_MMBtu_h > cap["normal_PCI"]:
        alertas.append(("info", f"La energía requerida supera la capacidad normal de los quemadores "
                                   f"({cap['normal_PCI']:.1f} MMBtu/h PCI); quedan operando por encima de su punto normal, dentro del máximo."))
    if energia_PCI_MMBtu_h < cap["minimo_PCI"]:
        alertas.append(("warning", f"La energía requerida está por debajo del mínimo estable de los quemadores en "
                                   f"servicio ({cap['minimo_PCI']:.1f} MMBtu/h PCI): sobran quemadores."))
    if tubo_max > FLUX_DISENO_TUBO_MAX_EXT * TOLERANCIA_TUBO:
        alertas.append(("warning", f"El flux del tubo más cargado ({tubo_max:,.0f} BTU/h·ft²) supera en más de 5 % el de "
                                   f"diseño (≈{FLUX_DISENO_TUBO_MAX_EXT:,.0f})."))
    elif prom > FLUX_DISENO_PROM_EXT:
        alertas.append(("warning", f"El flux medio externo ({prom:,.0f} BTU/h·ft²) supera el promedio de diseño "
                                   f"({FLUX_DISENO_PROM_EXT:,.0f})."))
    import pandas as pd
    tab = pd.DataFrame([{"Variable": a, "Modelo": v, "Límite / diseño": lim, "Unidad": u,
                         "% del límite": (100 * v / lim) if lim else None} for a, v, lim, u in filas])
    return tab, alertas
