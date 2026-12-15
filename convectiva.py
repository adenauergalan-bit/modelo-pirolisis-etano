# -*- coding: utf-8 -*-
"""
Zona convectiva de un horno H-4100 (celda KTI): cuatro bancos de tubos horizontales en flujo
cruzado con los humos que suben desde la cámara radiante.

Orden en el sentido de los humos (de abajo hacia arriba), según los planos KTI PD 36277-501
a 504 y la hoja de proceso de la convectiva:

    HTCC  (etano + vapor de dilución, 4" desnudo, 10 filas × 4, 4 pasos; filas de choque abajo)
    HPSS  (vapor de alta presión, 3" desnudo, 10 filas × 6, 3 pasos)
    BFW   (agua de caldera, 2" aleteado, 4 filas × 10, 2 pasos, equicorriente)
    PRE   (precalentador de etano, 2" aleteado, 4 filas × 10, 5 pasos)

Método (una fila de tubos = un nodo):
- Lado humos: Zukauskas para tubos desnudos al tresbolillo; ESCOA (Weierman 1976) para
  aletas segmentadas, con eficiencia de aleta. Más radiación de gas no luminoso (WSGG,
  longitud media de haz del banco).
- Filas de choque: la radiación de la cámara (a la temperatura de humos del puente) que entra
  por la garganta llega a las dos primeras filas del HTCC (factor directo de Hottel para una
  fila de tubos). Ese calor sale de los humos, como en la hoja KTI.
- Lado proceso: Dittus-Boelter (gas o vapor), coeficiente fijo para agua y ebullición.
- Cada fila es intercambio cruzado con el proceso a temperatura uniforme en la fila
  (efectividad 1 − exp(−UA/Cg)); el proceso recorre las filas en contracorriente (entra por
  arriba) o equicorriente (BFW) y se itera hasta converger.

Propiedades:
- Etano y vapor de dilución: gas ideal (Smith-Van Ness-Abbott). Vapor de alta presión:
  tablas de vapor a 400-600 psia. Agua: entalpía de líquido saturado y ebullición a la T_sat
  de la presión del tambor.
- Viscosidad y conductividad de humos tipo aire (Sutherland); del gas de proceso con leyes de
  potencia aproximadas. Son la primera versión: el ajuste fino se hace con factor_h por banco.
"""

import math
import numpy as np

import gas_combustible as gc

SIGMA = 5.670374419e-8
PULG = 0.0254
FT = 0.3048
LB = 0.45359237
BTU = 1055.05585
R_J = 8.314462618

# Cp/R = A + B T + C T² + D / T²  (Smith-Van Ness-Abbott, tabla C.1)
CP_PROCESO = {
    "C2H6": (1.131, 19.225e-3, -5.561e-6, 0.0),
    "H2O": (3.470, 1.450e-3, 0.0, 0.121e5),
}
PM_PROCESO = {"C2H6": 30.069, "H2O": 18.015}

# Tablas de vapor: saturación P [psia] → T_sat [°F], h_g [Btu/lb]; sobrecalentado a 400 y 600
# psia: T [°F] → h [Btu/lb]. Entre 400 y 600 psia se interpola lineal en P.
_P_SAT = [300.0, 400.0, 450.0, 500.0, 550.0, 600.0, 700.0]
_T_SAT = [417.4, 444.6, 456.3, 467.0, 476.9, 486.2, 503.1]
_HG_SAT = [1203.9, 1204.6, 1204.8, 1204.7, 1204.2, 1203.2, 1201.2]
_T_SOBRE_F = [500.0, 600.0, 700.0, 800.0, 900.0, 1000.0, 1100.0]
_H_SOBRE = {400.0: [1245.1, 1306.9, 1362.7, 1416.4, 1469.4, 1522.4, 1575.3],
            600.0: [1215.9, 1289.9, 1351.1, 1407.6, 1462.9, 1517.0, 1571.0]}


def T_sat_F(P_psia):
    return float(np.interp(P_psia, _P_SAT, _T_SAT))


def h_vapor_sobrecalentado(T_F, P_psia):
    """Entalpía de vapor [Btu/lb] a T y P (vapor saturado si T ≤ T_sat)."""
    Ts, hg = T_sat_F(P_psia), float(np.interp(P_psia, _P_SAT, _HG_SAT))
    if T_F <= Ts:
        return hg
    hs = {}
    for P, tabla in _H_SOBRE.items():
        hs[P] = float(np.interp(T_F, [T_sat_F(P)] + _T_SOBRE_F, [float(np.interp(P, _P_SAT, _HG_SAT))] + tabla))
    w = min(max((P_psia - 400.0) / 200.0, 0.0), 1.0)
    h = (1 - w) * hs[400.0] + w * hs[600.0]
    return max(h, hg + 0.6 * (T_F - Ts) * 0.5)
# Agua líquida saturada: T [°F] → hf [Btu/lb]
_T_LIQ_F = [100.0, 200.0, 250.0, 300.0, 350.0, 400.0, 450.0, 500.0]
_H_LIQ = [68.0, 168.1, 218.6, 269.7, 321.8, 375.1, 430.1, 487.9]


def F_a_K(T_F):
    return (T_F - 32.0) * 5.0 / 9.0 + 273.15


def K_a_F(T_K):
    return (T_K - 273.15) * 1.8 + 32.0


# --------------------------------------------------------------------------------------
# Geometría de los bancos (por horno)
# --------------------------------------------------------------------------------------
def _aletas_cut():
    # Aletas segmentadas ("cut"): 4 por pulgada, 0,05" de espesor, 0,75" de alto (hoja de
    # ingeniería KTI; los planos 501/502 dicen 1,27 mm y ~19 mm). Ancho de segmento supuesto
    # 5/32" (valor típico).
    return dict(n_por_m=4 / PULG, espesor=0.05 * PULG, alto=0.75 * PULG, ancho_segmento=5 / 32 * PULG,
                k_aleta=40.0)


def bancos_kti():
    """Lista de bancos de abajo hacia arriba (sentido de los humos)."""
    L_cal = (26 + 2 / 12) * FT          # largo calentado 26'2"
    return [
        dict(nombre="HTCC", fluido="gas", do=4.5 * PULG, di=4.026 * PULG, filas=10, tubos_fila=4,
             ST=10.7 * PULG, SL=8.0 * PULG, L=L_cal, ancho_caja=(3 + 2 / 12) * FT, aletas=None,
             contracorriente=True, filas_choque=2),
        dict(nombre="HPSS", fluido="vapor_AP", do=3.5 * PULG, di=2.9 * PULG, filas=10, tubos_fila=6,
             ST=6.0 * PULG, SL=132.0e-3, L=L_cal, ancho_caja=(3 + 2 / 12) * FT, aletas=None,
             contracorriente=True, filas_choque=0),
        dict(nombre="BFW", fluido="agua", do=2.375 * PULG, di=2.067 * PULG, filas=4, tubos_fila=10,
             ST=4.0 * PULG, SL=88.0e-3, L=L_cal, ancho_caja=(3 + 7 / 12) * FT, aletas=_aletas_cut(),
             contracorriente=False, filas_choque=0),
        dict(nombre="PRE", fluido="gas", do=2.375 * PULG, di=2.067 * PULG, filas=4, tubos_fila=10,
             ST=4.0 * PULG, SL=88.0e-3, L=L_cal, ancho_caja=(3 + 7 / 12) * FT, aletas=_aletas_cut(),
             contracorriente=True, filas_choque=0),
    ]


# --------------------------------------------------------------------------------------
# Propiedades
# --------------------------------------------------------------------------------------
def _h_ideal_J_mol(especie, T):
    A, B, C, D = CP_PROCESO[especie]
    T0 = 298.15
    return R_J * (A * (T - T0) + B / 2 * (T**2 - T0**2) + C / 3 * (T**3 - T0**3) - D * (1 / T - 1 / T0))


class Proceso:
    """Entalpía específica [J/kg] del fluido de proceso de un banco en función de T [K]."""

    def __init__(self, fluido, frac_masa=None, P_psia=598.7):
        self.fluido = fluido
        self.w = frac_masa or {}
        self.P_psia = P_psia
        self.T_sat_K = F_a_K(T_sat_F(P_psia))
        self.hfg = (float(np.interp(P_psia, _P_SAT, _HG_SAT))
                    - float(np.interp(T_sat_F(P_psia), _T_LIQ_F, _H_LIQ)))

    def h(self, T, x_vapor=0.0):
        if self.fluido == "gas":
            return sum(w * _h_ideal_J_mol(k, T) / (PM_PROCESO[k] * 1e-3) for k, w in self.w.items())
        if self.fluido == "vapor_AP":
            return h_vapor_sobrecalentado(K_a_F(T), self.P_psia) * BTU / LB
        # agua: líquido hasta T_sat; después, calidad
        hl = np.interp(min(K_a_F(T), K_a_F(self.T_sat_K)), _T_LIQ_F, _H_LIQ) * BTU / LB
        return hl + x_vapor * self.hfg * BTU / LB

    def T_de_h(self, h):
        """Temperatura y calidad para una entalpía dada."""
        if self.fluido == "agua":
            h_sat = self.h(self.T_sat_K)
            if h <= h_sat:
                T = F_a_K(np.interp(h / (BTU / LB), _H_LIQ, _T_LIQ_F))
                return T, 0.0
            return self.T_sat_K, (h - h_sat) / (self.hfg * BTU / LB)
        lo, hi = 250.0, 1500.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if self.h(mid) < h:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi), 0.0

    def cp(self, T):
        return (self.h(T + 1.0) - self.h(T - 1.0)) / 2.0


def _props_humos(T):
    """μ [Pa·s], k [W/m·K] de humos (aproximación de aire, Sutherland)."""
    mu = 1.716e-5 * (T / 273.15) ** 1.5 * (273.15 + 110.4) / (T + 110.4)
    k = 0.0241 * (T / 273.15) ** 0.81
    return mu, k


def _props_gas_proceso(T, fluido):
    if fluido == "vapor_AP":
        mu = 1.25e-5 * (T / 500.0) ** 1.0
        k = 0.040 * (T / 500.0) ** 1.2
    else:                                    # etano + vapor
        mu = 1.30e-5 * (T / 500.0) ** 0.75
        k = 0.045 * (T / 500.0) ** 1.1
    return mu, k


# --------------------------------------------------------------------------------------
# Coeficientes
# --------------------------------------------------------------------------------------
def _area_libre(b):
    ancho = b["ancho_caja"]
    bloqueo = b["do"]
    if b["aletas"]:
        a = b["aletas"]
        bloqueo += 2 * a["alto"] * a["espesor"] * a["n_por_m"]
    return max(ancho - b["tubos_fila"] * bloqueo, 0.05) * b["L"]


def _area_externa_por_m(b):
    """Área externa total y desnuda por metro de tubo, y eficiencia de aleta se calcula aparte."""
    do = b["do"]
    if not b["aletas"]:
        return math.pi * do, math.pi * do
    a = b["aletas"]
    n, t, hf, ws = a["n_por_m"], a["espesor"], a["alto"], a["ancho_segmento"]
    desnuda = math.pi * do * (1 - n * t)
    # aletas segmentadas: área de los segmentos (dos caras + borde)
    df = do + 2 * hf
    aleta = n * (math.pi / 2 * (df**2 - do**2) + math.pi * df * t)
    return desnuda + aleta, math.pi * do


def _h_ext_desnudo(b, G, T_g, Cp_g):
    mu, k = _props_humos(T_g)
    Re = G * b["do"] / mu
    Pr = Cp_g * mu / k
    C = 0.35 * (b["ST"] / b["SL"]) ** 0.2
    m = 0.6
    return C * Re**m * Pr**0.36 * k / b["do"]


def _h_ext_aletado(b, G, T_g, T_s, Cp_g, n_filas):
    """ESCOA (Weierman 1976) para aletas segmentadas al tresbolillo; devuelve h efectivo
    sobre el área externa total (incluye eficiencia de aleta)."""
    a = b["aletas"]
    mu, k = _props_humos(T_g)
    do, hf, t, n, ws = b["do"], a["alto"], a["espesor"], a["n_por_m"], a["ancho_segmento"]
    df = do + 2 * hf
    s = 1 / n - t
    Re = G * do / mu
    Pr = Cp_g * mu / k
    C1 = 0.25 * Re ** -0.35
    C3 = 0.55 + 0.45 * math.exp(-0.35 * hf / s)
    C5 = 0.7 + (0.70 - 0.8 * math.exp(-0.15 * n_filas**2)) * math.exp(-1.0 * b["SL"] / b["ST"])
    j = C1 * C3 * C5 * (df / do) ** 0.5 * (T_g / T_s) ** 0.25
    h = j * G * Cp_g * Pr ** (-2 / 3)
    # eficiencia de aleta segmentada (aleta recta de ancho ws)
    mL = hf * math.sqrt(h * (2 * (ws + t)) / (a["k_aleta"] * ws * t))
    eta = math.tanh(mL) / mL if mL > 0 else 1.0
    A_tot, _ = _area_externa_por_m(b)
    A_aleta = A_tot - math.pi * do * (1 - n * t)
    eta_global = 1 - A_aleta / A_tot * (1 - eta)
    return h * eta_global


def _h_rad_gas(b, T_g, T_s, p_abs_atm, eps_tubo=0.9):
    """Radiación de gas no luminoso al banco [W/m² de área desnuda]: WSGG con longitud media
    de haz del banco L = 1,08·(ST·SL − π do²/4)/do (Hottel)."""
    from firebox import pesos_wsgg, WSGG_K
    Lm = 1.08 * (b["ST"] * b["SL"] - math.pi * b["do"] ** 2 / 4) / b["do"]
    a_g = pesos_wsgg(np.array([T_g]))[:3, 0]
    a_s = pesos_wsgg(np.array([T_s]))[:3, 0]
    eps_g = float(np.sum(a_g * (1 - np.exp(-WSGG_K * p_abs_atm * Lm))))
    alf_g = float(np.sum(a_s * (1 - np.exp(-WSGG_K * p_abs_atm * Lm))))
    q = (1 + eps_tubo) / 2 * SIGMA * (eps_g * T_g**4 - alf_g * T_s**4)
    return q / max(T_g - T_s, 1.0)


def _factor_directo_fila(do, ST):
    """Fracción de la radiación incidente que capta directamente una fila de tubos (Hottel)."""
    x = do / ST
    return 1 - math.sqrt(1 - x**2) + x * math.atan(math.sqrt(1 - x**2) / x)


# --------------------------------------------------------------------------------------
# Banco
# --------------------------------------------------------------------------------------
def simular_banco(b, m_g, Cp_g_fun, T_g_in, m_p, proc, T_p_in, p_abs_atm, Q_choque=0.0,
                  factor_h=1.0, iter_max=200, tol=0.01):
    """
    m_g [kg/s] humos que entran a T_g_in [K]; proceso m_p [kg/s] que entra a T_p_in [K].
    Q_choque [W]: radiación de la cámara a las filas de choque (se descuenta de los humos).
    Devuelve temperaturas de humos por fila (entrada de cada fila y salida) y del proceso.
    """
    nf = b["filas"]
    A_libre = _area_libre(b)
    G = m_g / A_libre
    L_tubo = b["L"] * b["tubos_fila"]                  # m de tubo por fila
    A_tot_m, A_desn_m = _area_externa_por_m(b)
    A_int_fila = math.pi * b["di"] * L_tubo
    A_ext_fila = A_tot_m * L_tubo
    A_desn_fila = A_desn_m * L_tubo
    filas_choque = b.get("filas_choque", 0)
    # reparto del choque: fila 1 capta F, fila 2 capta F(1−F), resto normalizado
    if Q_choque > 0 and filas_choque:
        F = _factor_directo_fila(b["do"], b["ST"])
        w = np.array([F * (1 - F) ** i for i in range(filas_choque)])
        q_ch = Q_choque * w / w.sum()
    else:
        q_ch = np.zeros(filas_choque)

    # orden del proceso: fila 0 = abajo (entra el humo). Contracorriente: proceso entra arriba.
    orden_p = list(range(nf - 1, -1, -1)) if b["contracorriente"] else list(range(nf))
    Tp = np.full(nf, T_p_in, dtype=float)              # T del proceso en cada fila (media)
    xp = np.zeros(nf)
    Q = np.zeros(nf)
    Tg = np.zeros(nf + 1)
    for it in range(iter_max):
        Tg[0] = T_g_in
        hg = 0.0
        Ts_fila = np.zeros(nf)
        for i in range(nf):
            T_in = Tg[i]
            Cp = Cp_g_fun(T_in)
            # temperatura de piel aproximada: media entre gas y proceso pesada por h
            Ts = Tp[i] + 0.15 * (T_in - Tp[i])
            if b["aletas"]:
                ho = _h_ext_aletado(b, G, T_in, Ts, Cp, nf) * A_ext_fila
            else:
                ho = _h_ext_desnudo(b, G, T_in, Cp) * A_ext_fila
            ho = factor_h * ho + _h_rad_gas(b, T_in, Ts, p_abs_atm) * A_desn_fila
            # interno
            if b["fluido"] == "agua":
                hi = (8000.0 if xp[i] > 0 else 3000.0) * A_int_fila
            else:
                mu, k = _props_gas_proceso(Tp[i], b["fluido"])
                n_pasos = b.get("pasos", 1)
                Gi = m_p / (n_pasos * math.pi * b["di"] ** 2 / 4)
                Re = Gi * b["di"] / mu
                Pr = proc.cp(Tp[i]) * mu / k
                hi = 0.023 * Re**0.8 * Pr**0.4 * k / b["di"] * A_int_fila
            UA = 1.0 / (1.0 / ho + 1.0 / hi)
            Cg = m_g * Cp
            q_c = q_ch[i] if i < filas_choque else 0.0
            T_eff = T_in - q_c / Cg                      # el choque sale de los humos
            Q[i] = Cg * (T_eff - Tp[i]) * (1 - math.exp(-UA / Cg)) + q_c
            Tg[i + 1] = T_in - Q[i] / Cg
            Ts_fila[i] = Tp[i] + Q[i] / hi
        # proceso
        h = proc.h(T_p_in)
        Tp_new = np.empty(nf)
        xp_new = np.zeros(nf)
        for i in orden_p:
            h_in = h
            h = h_in + Q[i] / m_p
            Tm, xm = proc.T_de_h(0.5 * (h_in + h))
            Tp_new[i], xp_new[i] = Tm, xm
        T_out, x_out = proc.T_de_h(h)
        delta = np.max(np.abs(Tp_new - Tp))
        Tp = 0.5 * Tp + 0.5 * Tp_new
        xp = xp_new
        if delta < tol:
            break
    return dict(nombre=b["nombre"], Q_W=Q.sum(), Q_fila_W=Q, T_humos_K=Tg, T_humos_sale_K=Tg[-1],
                T_proc_sale_K=T_out, x_sale=x_out, T_proc_fila_K=Tp, T_piel_fila_K=Ts_fila,
                iteraciones=it + 1, Q_choque_W=float(np.sum(q_ch)))


# --------------------------------------------------------------------------------------
# Convectiva completa
# --------------------------------------------------------------------------------------
# Factores de ajuste del coeficiente externo (convección) por banco y emisividad efectiva del
# choque, ajustados para reproducir los duties de la hoja KTI de la convectiva (HTCC 12,48;
# HPSS 7,63; BFW 8,39; PRE 3,91 MMBtu/h con humos a 2080 °F). Incluyen ensuciamiento externo y
# la incertidumbre de las correlaciones. Con ellos los humos salen a 1504/1134/712/507 °F
# (KTI 1490/1103/673/468 °F).
FACTOR_H_KTI = {"HTCC": 0.33, "HPSS": 0.77, "BFW": 0.51, "PRE": 0.55}
EPS_CHOQUE_KTI = 0.5


def simular_convectiva(T_puente_K, m_humos_kg_s, comb, procesos, T_garganta_K=None,
                       bancos=None, factor_h=None, eps_choque=EPS_CHOQUE_KTI):
    """
    T_puente_K: humos que salen de la cámara radiante. comb: resultado de
    gas_combustible.combustion (composición de humos). procesos: dict por banco con
    m_kg_s, T_in_K y, para "gas", frac_masa {"C2H6": .., "H2O": ..}. Si en "HTCC" se da
    T_in_K = None, se calcula como mezcla del etano que sale del PRE con el vapor de
    dilución (procesos["dilucion"] = dict(m_kg_s, T_K)), resolviendo PRE primero.
    """
    bancos = bancos or bancos_kti()
    factor_h = FACTOR_H_KTI if factor_h is None else factor_h
    n_h = comb["humos_mol_por_mol"]
    n_tot = sum(n_h.values())
    PM_h = sum(n * gc.PM[k] for k, n in n_h.items()) / n_tot          # g/mol
    p_abs = (n_h["H2O"] + n_h["CO2"]) / n_tot

    def Cp_g(T):                                                       # J/kg·K
        dh = sum(n * (gc._h_sensible(k, T + 1) - gc._h_sensible(k, T - 1)) / 2 for k, n in n_h.items())
        return dh * 1e3 / (n_tot * PM_h * 1e-3)

    # choque: radiación de la garganta (cámara a ~T_puente) a las filas de choque
    b0 = bancos[0]
    A_garganta = b0["ancho_caja"] * b0["L"]
    T_rad = T_garganta_K or T_puente_K

    def resolver(T_in_HTCC):
        res = {}
        Tg = T_puente_K
        for b in bancos:
            p = procesos[b["nombre"]]
            fluido = b["fluido"]
            proc = Proceso(fluido, frac_masa=p.get("frac_masa"), P_psia=p.get("P_psia", 598.7))
            T_in = p["T_in_K"] if b["nombre"] != "HTCC" or T_in_HTCC is None else T_in_HTCC
            b = dict(b, pasos=p.get("pasos", {"HTCC": 4, "HPSS": 3, "BFW": 2, "PRE": 5}[b["nombre"]]))
            Q_ch = 0.0
            if b.get("filas_choque"):
                F_dir = _factor_directo_fila(b["do"], b["ST"])
                capt = 1 - (1 - F_dir) ** b["filas_choque"]
                Q_ch = eps_choque * capt * SIGMA * A_garganta * (T_rad**4 - (T_in + 150.0) ** 4)
            r = simular_banco(b, m_humos_kg_s, Cp_g, Tg, p["m_kg_s"], proc, T_in, p_abs,
                              Q_choque=max(Q_ch, 0.0), factor_h=factor_h.get(b["nombre"], 1.0))
            res[b["nombre"]] = r
            Tg = r["T_humos_sale_K"]
        return res

    T_HTCC = procesos["HTCC"].get("T_in_K")
    if T_HTCC is None:
        # el PRE está arriba: depende de los humos que salen del BFW. Se itera la mezcla.
        dil = procesos["dilucion"]
        m_e = procesos["PRE"]["m_kg_s"]
        T_HTCC = F_a_K(485.0)
        pe = Proceso("gas", {"C2H6": 1.0})
        pv = Proceso("gas", {"H2O": 1.0})
        pm = Proceso("gas", procesos["HTCC"]["frac_masa"])
        for _ in range(30):
            res = resolver(T_HTCC)
            h_mez = (m_e * pe.h(res["PRE"]["T_proc_sale_K"]) + dil["m_kg_s"] * pv.h(dil["T_K"])) \
                / (m_e + dil["m_kg_s"])
            T_new, _ = pm.T_de_h(h_mez)
            if abs(T_new - T_HTCC) < 0.05:
                T_HTCC = T_new
                break
            T_HTCC = T_new
        res = resolver(T_HTCC)
        res["T_mezcla_HTCC_K"] = T_HTCC
    else:
        res = resolver(T_HTCC)
    res["T_chimenea_K"] = res[bancos[-1]["nombre"]]["T_humos_sale_K"]
    res["Q_total_W"] = sum(res[b["nombre"]]["Q_W"] for b in bancos)
    res["Cp_humos"] = Cp_g
    return res
