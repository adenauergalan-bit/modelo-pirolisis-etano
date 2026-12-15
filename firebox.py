# -*- coding: utf-8 -*-
"""
Simulación de la cámara radiante (firebox) por el método de zonas de Hottel.

Base: Plehiers y Froment (1989), Chem. Eng. Comm. 80, 81-99, y Rao, Plehiers y Froment
(1988), Chem. Eng. Sci. 43, 1223. Ver ZONA_RADIANTE.md.

Resumen del método
------------------
- La cámara se divide en zonas de volumen (gas) y de superficie (paredes, piso, techo y
  tramos de tubo), cada una isoterma.
- Las áreas de intercambio directo (ss, sg, gg) se calculan una sola vez por Monte Carlo:
  rayos con origen y dirección aleatorios desde cada zona; los tubos son cilindros
  verticales y el recorrido por las zonas de gas se calcula exacto (cruces con los planos
  de la malla).
- Gas: suma ponderada de gases grises (WSGG) de Smith, Shen y Friedman (1982) para
  pw/pc = 2 (combustión de gas natural): tres gases grises más uno transparente. El
  artículo usa bandas equivalentes de Edwards; el WSGG es la forma estándar más simple.
- Áreas de intercambio total con reflexión difusa (superficies grises), por gas gris.
- Balance de energía por zona: radiación + convección + combustión + entalpía de los
  humos (flujo pistón hacia arriba por columna) + pérdida por paredes.
- Los tubos entran con su temperatura de piel externa (la da el modelo del serpentín) y
  el resultado es el flux absorbido por cada tramo de tubo.

Unidades SI (m, K, W) salvo que se indique.
"""

import hashlib
import json
import math
import os

import numpy as np
from scipy.optimize import root

import gas_combustible as gc

SIGMA = 5.670374e-8
FT = 0.3048
PULG = 0.0254

# --------------------------------------------------------------------------------------
# WSGG de Smith, Shen y Friedman (1982), pw/pc = 2. k en 1/(atm·m); a(T) = Σ b_j T^j.
# --------------------------------------------------------------------------------------
WSGG_K = np.array([0.4201, 6.516, 131.9])
WSGG_B = np.array([
    [6.508e-1, -5.551e-4, 3.029e-7, -5.353e-11],
    [-2.504e-2, 6.112e-4, -3.882e-7, 6.528e-11],
    [2.718e-1, -3.118e-4, 1.221e-7, -1.612e-11],
])


def pesos_wsgg(T):
    """Pesos de los gases grises (3) y del transparente (último) a la temperatura T [K]."""
    T = np.clip(np.asarray(T, dtype=float), 600.0, 2400.0)
    a = np.stack([WSGG_B[i, 0] + WSGG_B[i, 1] * T + WSGG_B[i, 2] * T**2 + WSGG_B[i, 3] * T**3
                  for i in range(3)])
    a = np.clip(a, 0.0, 1.0)
    return np.vstack([a, 1.0 - a.sum(axis=0)])          # (4, ...)


def coeficientes_absorcion(p_H2O_CO2_atm):
    """Coeficientes de absorción [1/m] de los 3 gases grises y del transparente (0)."""
    return np.append(WSGG_K * p_H2O_CO2_atm, 0.0)


# --------------------------------------------------------------------------------------
# Geometría
# --------------------------------------------------------------------------------------
# Quemadores John Zink PMS-3F "radiant wall" (reemplazo 2010, hojas 9109199-801/802 y planos
# 9109199-601/602): liberación por quemador en MMBtu/h (PCS), filas externas y centrales.
QUEMADOR_PMS3F = {
    "externa": dict(normal=0.694, maximo=0.867, minimo=0.370),
    "central": dict(normal=0.556, maximo=0.694, minimo=0.370),
}
# Curvas capacidad-presión del fabricante (gas A, PCS 1066 Btu/scf), leídas del gráfico
# (±0,02 MMBtu/h): presión de gas [psig] → liberación [MMBtu/h PCS].
CURVA_PMS3F = {
    "externa": ([5.3, 10.0, 15.0, 20.0, 25.0, 29.7], [0.37, 0.50, 0.61, 0.70, 0.79, 0.867]),
    "central": ([9.3, 15.0, 20.0, 25.0, 29.9], [0.37, 0.46, 0.54, 0.62, 0.694]),
}


def liberacion_quemador(P_gas_psig, fila="externa"):
    """Liberación de calor por quemador [MMBtu/h, PCS] a una presión de gas dada, según la
    curva del fabricante (gas de diseño A). Fuera del rango de la curva se extrapola lineal."""
    from scipy.interpolate import interp1d
    P, Q = CURVA_PMS3F[fila]
    return float(interp1d(P, Q, fill_value="extrapolate")(P_gas_psig))


def geometria_kti(nx=7, nz=9, n_bandas_tubo=8, dy_filas=0.20, cota_piso_mm=2150.0,
                  curvas_inferiores=True):
    """
    Cámara de un horno H-4100 (celda KTI): datos de la hoja KTI y de los planos de
    quemadores 4E-FO-F-646/647.

    - Interior 25'1" × 5'11" × 30'2".
    - 40 tubos verticales (4 serpentines × 10), OD 4,802 in, tramo recto 26,904 ft,
      en dos filas escalonadas con paso 13,98 in. Supuesto: separación entre filas
      dy_filas [m] (no está en los planos recibidos).
    - Serpentines A y C en la fila 1, B y D en la fila 2 (desplazada medio paso). En cada
      fila el tubo 1 está en el extremo y el 10 al centro (salida central al TLE).
    - 110 quemadores: 7 columnas × 8 niveles por pared, sin el nivel superior de la
      columna central (55 por pared). Piso interior en +2150 (plano de refractario
      DE.30408.00.23.001: piso de acero +1840 + 305 mm de refractario; 9209 mm hasta +11360).
    - Quemadores John Zink PMS-3F de pared radiante: las 3 columnas centrales llevan el
      modelo de menor capacidad (normal 0,556 frente a 0,694 MMBtu/h de las externas);
      "carga_quemadores" da ese reparto de diseño.
    - Curvas inferiores (curvas_inferiores=True): las 5 curvas de abajo de cada serpentín
      están dentro de la cámara (las de arriba pasan por el techo). Se representan
      alargando cada tubo hacia abajo media curva (misma área), así el firebox entrega
      también el calor que reciben las curvas y el balance de energía cierra con todo lo
      que absorbe el serpentín dentro de la cámara.
    """
    L = (25 + 1 / 12) * FT
    W = (5 + 11 / 12) * FT
    H = (30 + 2 / 12) * FT
    r = (4.252 + 2 * 0.275) * PULG / 2.0
    L_recto = 26.904 * FT
    paso = 13.98 * PULG
    dL_curva = 0.0
    if curvas_inferiores:
        import motor_reactor as m
        a, b = m.CURVAS_Z[0]
        dL_curva = 0.5 * (b - a)                  # media curva por tubo
    L_tubo = L_recto + dL_curva
    z0_tubo = H - L_tubo                          # los tubos llegan al techo (curvas de arriba fuera)

    tubos = []                                    # (x, y, r, serpentín, número de tubo 1..10)
    x_ini = (L - 19 * paso - 0.5 * paso) / 2.0
    for fila, (y, desfase, nombres) in enumerate([(W / 2 - dy_filas / 2, 0.0, ("A", "C")),
                                                  (W / 2 + dy_filas / 2, 0.5 * paso, ("B", "D"))]):
        for i in range(20):
            x = x_ini + desfase + i * paso
            if i < 10:
                serp, num = nombres[0], i + 1
            else:
                serp, num = nombres[1], 20 - i
            tubos.append((x, y, r, serp, num))

    # Quemadores: columnas desde el eje A [mm]; interior desplazado (8160 − 7650)/2
    desfase_ejes = (8160.0 - L * 1000.0) / 2.0
    columnas_mm = [980, 2080, 3180, 4080, 4980, 6080, 7180]
    niveles_mm = [2665, 3650, 4635, 5620, 6605, 7590, 8575, 9560]
    quemadores = []                               # (x, y, z, pared, fila_central)
    for y_pared, pared in ((0.0, 0), (W, 1)):
        for c in columnas_mm:
            for n in niveles_mm:
                if c == 4080 and n == 9560:
                    continue
                quemadores.append(((c - desfase_ejes) / 1000.0, y_pared, (n - cota_piso_mm) / 1000.0,
                                   pared, c in (3180, 4080, 4980)))
    carga = [QUEMADOR_PMS3F["central" if q[4] else "externa"]["normal"] for q in quemadores]
    return dict(L=L, W=W, H=H, nx=nx, nz=nz, n_bandas=n_bandas_tubo, tubos=tubos,
                z0_tubo=z0_tubo, L_tubo=L_tubo, L_recto=L_recto, dL_curva=dL_curva,
                quemadores=quemadores, carga_quemadores=carga, tipo_quemador="pared_radiante",
                descripcion="H-4100 (KTI), una cámara de 4 serpentines")


def geometria_plehiers(nx=8, nz=8, n_bandas_tubo=8):
    """
    Horno de prueba de Plehiers y Froment (1989), Tabla I: 9,6 × 1,8 × 12,728 m, 4
    serpentines en una fila al centro, 8 pasos (98,46 m). Se representan los 32 tubos
    con OD 140 mm (pasos 1-6) y 152 mm (7-8). Solo quemadores de pared (caso USF, 96).
    """
    L, W, H = 9.6, 1.8, 12.728
    L_tubo = 98.46 / 8.0
    z0 = H - L_tubo
    paso = L / 32.0
    tubos = []
    for i in range(32):
        x = (i + 0.5) * paso
        if i < 16:                                # mitad izquierda: A y B intercalados, paso 1 al extremo
            serp, num = ("A", "B")[i % 2], i // 2 + 1
        else:                                     # mitad derecha: C y D, paso 8 al centro
            serp, num = ("C", "D")[i % 2], 8 - (i - 16) // 2
        r = (0.152 if num >= 7 else 0.140) / 2.0
        tubos.append((x, W / 2, r, serp, num))
    quemadores = []
    for y_pared, pared in ((0.0, 0), (W, 1)):
        for ix in range(12):
            for iz in range(4):
                quemadores.append(((ix + 0.5) * L / 12, y_pared, (iz + 0.5) * H / 4 * 0.85, pared, False))
    return dict(L=L, W=W, H=H, nx=nx, nz=nz, n_bandas=n_bandas_tubo, tubos=tubos,
                z0_tubo=z0, L_tubo=L_tubo, quemadores=quemadores,
                descripcion="Plehiers y Froment (1989), Tabla I")


# --------------------------------------------------------------------------------------
# Zonas
# --------------------------------------------------------------------------------------
class Zonas:
    """Índices y áreas/volúmenes de las zonas de una geometría."""

    def __init__(self, g):
        self.g = g
        L, W, H, nx, nz, nb = g["L"], g["W"], g["H"], g["nx"], g["nz"], g["n_bandas"]
        self.xe = np.linspace(0, L, nx + 1)
        self.ze = np.linspace(0, H, nz + 1)
        self.n_gas = nx * nz
        nt = len(g["tubos"])
        self.n_tubo = nt * nb
        # superficies: tubos | pared y=0 | pared y=W | extremo x=0 | extremo x=L | piso | techo
        self.off = {}
        k = 0
        for nombre, n in (("tubo", self.n_tubo), ("y0", nx * nz), ("yW", nx * nz), ("x0", nz),
                          ("xL", nz), ("piso", nx), ("techo", nx)):
            self.off[nombre] = (k, n)
            k += n
        self.n_sup = k
        dx, dz = L / nx, H / nz
        A = np.zeros(self.n_sup)
        for t, (x, y, r, _, _) in enumerate(g["tubos"]):
            A[t * nb:(t + 1) * nb] = 2 * math.pi * r * g["L_tubo"] / nb
        A[self.sl("y0")] = dx * dz
        A[self.sl("yW")] = dx * dz
        A[self.sl("x0")] = W * dz
        A[self.sl("xL")] = W * dz
        A[self.sl("piso")] = dx * W
        A[self.sl("techo")] = dx * W
        self.A = A
        self.es_tubo = np.zeros(self.n_sup, bool)
        self.es_tubo[:self.n_tubo] = True
        V = np.full(self.n_gas, dx * W * dz)
        self.V = V                               # se corrige por el volumen de tubos en el Monte Carlo
        self.zc_gas = np.repeat(None, 0)

    def sl(self, nombre):
        a, n = self.off[nombre]
        return slice(a, a + n)

    def gas(self, ix, iz):
        return ix * self.g["nz"] + iz

    def centro_gas(self, k):
        ix, iz = divmod(k, self.g["nz"])
        return 0.5 * (self.xe[ix] + self.xe[ix + 1]), 0.5 * (self.ze[iz] + self.ze[iz + 1])


# --------------------------------------------------------------------------------------
# Monte Carlo: áreas de intercambio directo para cada gas gris
# --------------------------------------------------------------------------------------
def _dir_coseno(n, normal, rng):
    """Direcciones con distribución de coseno alrededor de las normales (n, 3)."""
    u1, u2 = rng.random(n), rng.random(n)
    rr, th = np.sqrt(u1), 2 * math.pi * u2
    lx, ly, lz = rr * np.cos(th), rr * np.sin(th), np.sqrt(1 - u1)
    a = np.where(np.abs(normal[:, 0:1]) < 0.9, np.array([[1.0, 0, 0]]), np.array([[0, 1.0, 0]]))
    t1 = np.cross(normal, a)
    t1 /= np.linalg.norm(t1, axis=1, keepdims=True)
    t2 = np.cross(normal, t1)
    return lx[:, None] * t1 + ly[:, None] * t2 + lz[:, None] * normal


def _dir_isotropa(n, rng):
    u = 2 * rng.random(n) - 1
    th = 2 * math.pi * rng.random(n)
    s = np.sqrt(1 - u**2)
    return np.stack([s * np.cos(th), s * np.sin(th), u], axis=1)


def _trazar(z, o, d, kabs):
    """
    Traza rayos (origen o, dirección d) hasta la primera superficie. Devuelve
    (zona de superficie alcanzada, transmitancia hasta ella por gas gris (4, n),
    absorción por zona de gas y gas gris como (zona, peso (4, nseg)).
    """
    g = z.g
    L, W, H, nx, nz, nb = g["L"], g["W"], g["H"], g["nx"], g["nz"], g["n_bandas"]
    n = len(o)
    big = 1e9
    with np.errstate(divide="ignore", invalid="ignore"):
        tx = np.where(d[:, 0] > 0, (L - o[:, 0]) / d[:, 0], np.where(d[:, 0] < 0, -o[:, 0] / d[:, 0], big))
        ty = np.where(d[:, 1] > 0, (W - o[:, 1]) / d[:, 1], np.where(d[:, 1] < 0, -o[:, 1] / d[:, 1], big))
        tz = np.where(d[:, 2] > 0, (H - o[:, 2]) / d[:, 2], np.where(d[:, 2] < 0, -o[:, 2] / d[:, 2], big))
    tcaja = np.minimum(np.minimum(tx, ty), tz)
    cara = np.argmin(np.stack([tx, ty, tz]), axis=0)

    # Cilindros verticales
    tub = np.array([[x, y, r] for x, y, r, _, _ in g["tubos"]])
    ox = o[:, 0:1] - tub[None, :, 0]
    oy = o[:, 1:2] - tub[None, :, 1]
    a = d[:, 0:1]**2 + d[:, 1:2]**2
    b = 2 * (ox * d[:, 0:1] + oy * d[:, 1:2])
    c = ox**2 + oy**2 - tub[None, :, 2]**2
    disc = b**2 - 4 * a * c
    with np.errstate(invalid="ignore", divide="ignore"):
        tc = (-b - np.sqrt(np.maximum(disc, 0))) / (2 * a)
    zc = o[:, 2:3] + tc * d[:, 2:3]
    valido = (disc > 0) & (a > 1e-12) & (tc > 1e-7) & (zc >= g["z0_tubo"]) & (zc <= H)
    tc = np.where(valido, tc, big)
    it = np.argmin(tc, axis=1)
    tt = tc[np.arange(n), it]
    pega_tubo = tt < tcaja
    thit = np.where(pega_tubo, tt, tcaja)
    p = o + thit[:, None] * d

    sup = np.empty(n, dtype=np.int64)
    # tubos
    banda = np.clip(((p[:, 2] - g["z0_tubo"]) / g["L_tubo"] * nb).astype(int), 0, nb - 1)
    sup[pega_tubo] = (it * nb + banda)[pega_tubo]
    ix = np.clip((p[:, 0] / L * nx).astype(int), 0, nx - 1)
    iz = np.clip((p[:, 2] / H * nz).astype(int), 0, nz - 1)
    m = ~pega_tubo
    sel = m & (cara == 1)
    lado = d[:, 1] > 0
    sup[sel & ~lado] = z.off["y0"][0] + (ix * nz + iz)[sel & ~lado]
    sup[sel & lado] = z.off["yW"][0] + (ix * nz + iz)[sel & lado]
    sel = m & (cara == 0)
    lado = d[:, 0] > 0
    sup[sel & ~lado] = z.off["x0"][0] + iz[sel & ~lado]
    sup[sel & lado] = z.off["xL"][0] + iz[sel & lado]
    sel = m & (cara == 2)
    lado = d[:, 2] > 0
    sup[sel & ~lado] = z.off["piso"][0] + ix[sel & ~lado]
    sup[sel & lado] = z.off["techo"][0] + ix[sel & lado]

    # Recorrido por las zonas de gas: cortes con los planos internos de la malla
    with np.errstate(divide="ignore", invalid="ignore"):
        cx = (z.xe[None, 1:-1] - o[:, 0:1]) / d[:, 0:1]
        cz = (z.ze[None, 1:-1] - o[:, 2:3]) / d[:, 2:3]
    cortes = np.concatenate([np.zeros((n, 1)), cx, cz, thit[:, None]], axis=1)
    cortes = np.where(np.isfinite(cortes) & (cortes > 0) & (cortes < thit[:, None]), cortes, thit[:, None])
    cortes[:, 0] = 0.0
    cortes.sort(axis=1)
    t0, t1 = cortes[:, :-1], cortes[:, 1:]
    tm = 0.5 * (t0 + t1)
    xm = o[:, 0:1] + tm * d[:, 0:1]
    zm = o[:, 2:3] + tm * d[:, 2:3]
    gx = np.clip((xm / L * nx).astype(int), 0, nx - 1)
    gz = np.clip((zm / H * nz).astype(int), 0, nz - 1)
    zona_gas = gx * nz + gz
    k = kabs[:, None, None]
    absorbido = np.exp(-k * t0[None]) - np.exp(-k * t1[None])        # (4, n, nseg)
    trans = np.exp(-kabs[:, None] * thit[None, :])                   # (4, n)
    return sup, trans, zona_gas, absorbido


def areas_directas(g, kabs, rayos_sup=3000, rayos_gas=20000, semilla=1, simetrizar=True):
    """
    Áreas de intercambio directo ss (ns×ns), sg (ns×ng), gg (ng×ng) para cada gas gris
    (primer índice). Se simetrizan (reciprocidad).
    """
    z = Zonas(g)
    rng = np.random.default_rng(semilla)
    ns, ng, nG = z.n_sup, z.n_gas, len(kabs)
    ss = np.zeros((nG, ns, ns))
    sg = np.zeros((nG, ns, ng))
    gs = np.zeros((nG, ng, ns))
    gg = np.zeros((nG, ng, ng))
    L, W, H, nx, nz, nb = g["L"], g["W"], g["H"], g["nx"], g["nz"], g["n_bandas"]

    def acumular(i, sup, trans, zona_gas, absorbido, peso, destino_s, destino_g):
        for q in range(nG):
            destino_s[q, i] += np.bincount(sup, weights=trans[q], minlength=ns) * peso[q]
            destino_g[q, i] += np.bincount(zona_gas.ravel(), weights=absorbido[q].ravel(), minlength=ng) * peso[q]

    # Superficies
    for i in range(ns):
        N = rayos_sup
        if i < z.n_tubo:
            t, b = divmod(i, nb)
            x, y, r, _, _ = g["tubos"][t]
            phi = 2 * math.pi * rng.random(N)
            normal = np.stack([np.cos(phi), np.sin(phi), np.zeros(N)], axis=1)
            zz = g["z0_tubo"] + (b + rng.random(N)) * g["L_tubo"] / nb
            o = np.stack([x + r * np.cos(phi), y + r * np.sin(phi), zz], axis=1)
        else:
            for nombre in ("y0", "yW", "x0", "xL", "piso", "techo"):
                a0, n0 = z.off[nombre]
                if a0 <= i < a0 + n0:
                    j = i - a0
                    break
            u, v = rng.random(N), rng.random(N)
            if nombre in ("y0", "yW"):
                ix, iz = divmod(j, nz)
                o = np.stack([(ix + u) * L / nx, np.full(N, 0.0 if nombre == "y0" else W), (iz + v) * H / nz], 1)
                nv = [0, 1.0, 0] if nombre == "y0" else [0, -1.0, 0]
            elif nombre in ("x0", "xL"):
                o = np.stack([np.full(N, 0.0 if nombre == "x0" else L), u * W, (j + v) * H / nz], 1)
                nv = [1.0, 0, 0] if nombre == "x0" else [-1.0, 0, 0]
            else:
                o = np.stack([(j + u) * L / nx, v * W, np.full(N, 0.0 if nombre == "piso" else H)], 1)
                nv = [0, 0, 1.0] if nombre == "piso" else [0, 0, -1.0]
            normal = np.tile(np.array(nv), (N, 1))
            o = o + 1e-9 * normal
        dirs = _dir_coseno(N, normal, rng)
        res = _trazar(z, o, dirs, kabs)
        acumular(i, *res, np.full(nG, z.A[i] / N), ss, sg)

    # Gas: emisión total 4 k V; puntos dentro de los tubos se descartan
    tub = np.array([[x, y, r] for x, y, r, _, _ in g["tubos"]])
    Vreal = np.zeros(ng)
    for k in range(ng):
        ix, iz = divmod(k, nz)
        N = rayos_gas
        o = np.stack([(ix + rng.random(N)) * L / nx, rng.random(N) * W, (iz + rng.random(N)) * H / nz], 1)
        dentro = np.zeros(N, bool)
        en_tubos = (o[:, 2] >= g["z0_tubo"])
        for x, y, r in tub:
            dentro |= en_tubos & ((o[:, 0] - x)**2 + (o[:, 1] - y)**2 < r**2)
        o = o[~dentro]
        Vk = z.V[k] * len(o) / N
        Vreal[k] = Vk
        dirs = _dir_isotropa(len(o), rng)
        res = _trazar(z, o, dirs, kabs)
        acumular(k, *res, 4 * kabs * Vk / len(o), gs, gg)

    if not simetrizar:
        return dict(ss=ss, sg=sg, gs=gs, gg=gg, A=z.A, V=Vreal, kabs=np.asarray(kabs))
    # Reciprocidad (simetría) y cierre (suma por fila = A o 4kV): se simetriza y luego se
    # escala de forma simétrica X_ij·s_i·s_j hasta cumplir las sumas por fila.
    for q in range(nG):
        X = np.block([[ss[q], sg[q]], [gs[q], gg[q]]])
        X = 0.5 * (X + X.T)
        meta = np.concatenate([z.A, 4 * kabs[q] * Vreal])
        activo = meta > 0
        s = np.ones(len(meta))
        for _ in range(200):
            fila = (X * s[None, :]).sum(axis=1) * s
            corr = np.ones_like(s)
            corr[activo] = np.sqrt(meta[activo] / np.maximum(fila[activo], 1e-30))
            s *= corr
            if np.max(np.abs(corr[activo] - 1)) < 1e-10:
                break
        X = X * s[:, None] * s[None, :]
        ss[q], sg[q], gg[q] = X[:ns, :ns], X[:ns, ns:], X[ns:, ns:]
    return dict(ss=ss, sg=sg, gg=gg, A=z.A, V=Vreal, kabs=np.asarray(kabs))


def areas_totales(directas, eps_sup):
    """
    Áreas de intercambio total (superficies grises, reflexión difusa) por gas gris:
    SS, SG, GS, GG. Q absorbido por i desde j = XX_ij · E_j.
    """
    ss, sg, gg, A = directas["ss"], directas["sg"], directas["gg"], directas["A"]
    eps = np.asarray(eps_sup)
    rho = 1 - eps
    out = {k: [] for k in ("SS", "SG", "GS", "GG")}
    for q in range(ss.shape[0]):
        M = np.diag(A) - rho[:, None] * ss[q]
        Minv = np.linalg.inv(M)
        SS = eps[:, None] * (ss[q] @ Minv) * (eps * A)[None, :]
        SG = eps[:, None] * (ss[q] @ Minv @ (rho[:, None] * sg[q]) + sg[q])
        GS = (sg[q].T @ Minv) * (eps * A)[None, :]
        GG = sg[q].T @ Minv @ (rho[:, None] * sg[q]) + gg[q]
        for k, v in (("SS", SS), ("SG", SG), ("GS", GS), ("GG", GG)):
            out[k].append(v)
    return {k: np.array(v) for k, v in out.items()}


def cargar_o_calcular_directas(g, p_abs_atm, carpeta=None, **kw):
    """Las áreas directas solo dependen de la geometría y de k: se guardan en disco."""
    kabs = coeficientes_absorcion(p_abs_atm)
    clave = json.dumps({k: v for k, v in g.items() if k != "descripcion"}, default=str, sort_keys=True)
    clave += json.dumps(np.round(kabs, 6).tolist()) + json.dumps(kw, sort_keys=True)
    h = hashlib.sha1(clave.encode()).hexdigest()[:12]
    carpeta = carpeta or os.path.join(os.path.dirname(os.path.abspath(__file__)), ".cache_firebox")
    os.makedirs(carpeta, exist_ok=True)
    ruta = os.path.join(carpeta, f"directas_{h}.npz")
    if os.path.exists(ruta):
        d = np.load(ruta)
        return {k: d[k] for k in d.files}
    d = areas_directas(g, kabs, **kw)
    np.savez_compressed(ruta, **d)
    return d


# --------------------------------------------------------------------------------------
# Balance de energía
# --------------------------------------------------------------------------------------
def _entalpia_humos(comb, T):
    """Entalpía sensible de los humos [kJ por mol de combustible] a T [K] (escalar o vector)."""
    return sum(n * gc._h_sensible(k, T) for k, n in comb["humos_mol_por_mol"].items())


def _entalpia_aire(comb, T_aire):
    w = comb["humedad_aire_frac_mol"]
    A = gc.AIRE_SECO
    h = (1 - w) * sum(A[k] * gc._h_sensible(k, T_aire) for k in ("N2", "O2", "Ar", "CO2")) \
        + w * gc._h_sensible("H2O", T_aire)
    return comb["aire_mol_por_mol"] * h


def simular_firebox(g, T_tubos, Q_fuego_W, reparto_quemadores=None, gas_combustible=None,
                    exceso_aire=0.15, T_aire_K=303.15, eps_tubo=0.95, eps_pared=0.60,
                    h_tubo=15.0, h_pared=10.0, U_perdida=1.5, T_amb_K=303.15,
                    directas=None, rayos_sup=3000, rayos_gas=20000, T0=None,
                    fraccion_llama_pared=0.0):
    """
    Resuelve las temperaturas de gas y de pared y el flux a los tubos.

    T_tubos: temperatura de piel externa por zona de tubo (n_tubos × n_bandas, o escalar).
    Q_fuego_W: calor liberado (PCI) en la cámara [W].
    reparto_quemadores: fracción del fuego por quemador (se normaliza); None = el de diseño
        de la geometría (g["carga_quemadores"]) o uniforme si no lo trae.
    fraccion_llama_pared: fracción del calor de cada quemador que la llama entrega por
        contacto a la zona de pared donde está montado. En un quemador de pared radiante
        (PMS-3F) la llama se abre en disco sobre el refractario y lo calienta; el resto del
        calor queda en los humos de la zona de gas. Es un parámetro de ajuste (no viene en
        las hojas): 0 reproduce el diseño KTI (40 %, 2080 °F); 0,3 da ~45 % y 1930 °F. Se
        debe calibrar con una corrida real (gas combustible y temperatura de puente).
    """
    z = Zonas(g)
    comb = gc.combustion(gas_combustible=gas_combustible, exceso_aire=exceso_aire)
    n_h = comb["humos_mol_por_mol"]
    p_abs = (n_h["H2O"] + n_h["CO2"]) / sum(n_h.values())          # atm (cámara a ~1 atm)
    if directas is None:
        directas = cargar_o_calcular_directas(g, p_abs, rayos_sup=rayos_sup, rayos_gas=rayos_gas)
    kabs = directas["kabs"]
    V = directas["V"]
    eps = np.where(z.es_tubo, eps_tubo, eps_pared)
    tot = areas_totales(directas, eps)
    SS, SG, GS, GG = tot["SS"], tot["SG"], tot["GS"], tot["GG"]

    ns, ng, nt = z.n_sup, z.n_gas, z.n_tubo
    nx, nz = g["nx"], g["nz"]
    Ttubo = np.broadcast_to(np.asarray(T_tubos, float).ravel(), (nt,)) if np.ndim(T_tubos) == 0 \
        else np.asarray(T_tubos, float).ravel()

    # Combustión: moles de combustible por segundo y su reparto por zona de gas
    pci = comb["PCI_kJ_mol"] * 1e3                                   # J/mol
    n_comb = Q_fuego_W / pci                                         # mol/s
    qs = g["quemadores"]
    if reparto_quemadores is None:
        reparto_quemadores = g.get("carga_quemadores")
    w = np.ones(len(qs)) if reparto_quemadores is None else np.asarray(reparto_quemadores, float)
    w = w / w.sum()
    fuego_zona = np.zeros(ng)                                         # mol/s de combustible
    llama_pared = np.zeros(ns)                                        # W de la llama a la pared
    for (x, y, zq, pared_q, _), wi in zip(qs, w):
        ix = min(int(x / g["L"] * nx), nx - 1)
        iz = min(max(int(zq / g["H"] * nz), 0), nz - 1)
        fuego_zona[z.gas(ix, iz)] += wi * n_comb
        a0, _ = z.off["y0" if pared_q == 0 else "yW"]
        llama_pared[a0 + z.gas(ix, iz)] += fraccion_llama_pared * wi * Q_fuego_W
    h_entra = pci / 1e3 + _entalpia_aire(comb, T_aire_K)             # kJ/mol comb.
    # Flujo pistón hacia arriba por columna
    flujo_sale = np.zeros(ng)
    for ix in range(nx):
        acum = 0.0
        for iz in range(nz):
            acum += fuego_zona[z.gas(ix, iz)]
            flujo_sale[z.gas(ix, iz)] = acum

    # Áreas para convección: superficies vecinas de cada zona de gas
    vecino = np.zeros(ns, dtype=int)                                  # zona de gas junto a cada superficie
    for t, (x, y, r, _, _) in enumerate(g["tubos"]):
        ix = min(int(x / g["L"] * nx), nx - 1)
        for b in range(g["n_bandas"]):
            zc = g["z0_tubo"] + (b + 0.5) * g["L_tubo"] / g["n_bandas"]
            vecino[t * g["n_bandas"] + b] = z.gas(ix, min(int(zc / g["H"] * nz), nz - 1))
    for nombre in ("y0", "yW"):
        a0, _ = z.off[nombre]
        for j in range(nx * nz):
            vecino[a0 + j] = j
    for nombre, ixf in (("x0", 0), ("xL", nx - 1)):
        a0, _ = z.off[nombre]
        for iz in range(nz):
            vecino[a0 + iz] = z.gas(ixf, iz)
    for nombre, izf in (("piso", 0), ("techo", nz - 1)):
        a0, _ = z.off[nombre]
        for ix in range(nx):
            vecino[a0 + ix] = z.gas(ix, izf)
    # el calor que la llama da a la pared sale de la zona de gas del quemador
    llama_cede_gas = np.zeros(ng)
    for nombre in ("y0", "yW"):
        a0, _ = z.off[nombre]
        llama_cede_gas += llama_pared[a0:a0 + nx * nz]
    h_sup = np.where(z.es_tubo, h_tubo, h_pared)
    pared = ~z.es_tubo
    npar = pared.sum()

    def balances(x, detalle=False):
        Tg = x[:ng]
        Ts = np.empty(ns)
        Ts[:nt] = Ttubo
        Ts[nt:] = x[ng:]
        Eg = SIGMA * Tg**4
        Es = SIGMA * Ts**4
        ag = pesos_wsgg(Tg)                                           # (4, ng)
        asp = pesos_wsgg(Ts)                                          # (4, ns)
        rad_s = np.zeros(ns)
        rad_g = np.zeros(ng)
        for q in range(len(kabs)):
            rad_s += SS[q] @ (asp[q] * Es) + SG[q] @ (ag[q] * Eg)
            rad_g += GS[q] @ (asp[q] * Es) + GG[q] @ (ag[q] * Eg) - 4 * kabs[q] * V * ag[q] * Eg
        rad_s -= eps * z.A * Es
        conv = h_sup * z.A * (Tg[vecino] - Ts)                        # W hacia la superficie
        conv_g = np.bincount(vecino, weights=conv, minlength=ng)
        # entalpía de humos (kJ/mol comb. → W)
        hT = _entalpia_humos(comb, Tg)
        entra = np.zeros(ng)
        for ix in range(nx):
            for iz in range(nz):
                k = z.gas(ix, iz)
                if iz > 0:
                    kb = z.gas(ix, iz - 1)
                    entra[k] += flujo_sale[kb] * hT[kb] * 1e3
                entra[k] += fuego_zona[k] * h_entra * 1e3
        entra -= llama_cede_gas
        sale = flujo_sale * hT * 1e3
        bal_g = rad_g - conv_g + entra - sale
        perdida = np.where(pared, U_perdida * z.A * (Ts - T_amb_K), 0.0)
        bal_s = rad_s + conv - perdida + llama_pared
        if detalle:
            return dict(Tg=Tg, Ts=Ts, rad_s=rad_s, conv=conv, perdida=perdida, bal_g=bal_g, bal_s=bal_s, hT=hT)
        return np.concatenate([bal_g, bal_s[pared]]) / 1e4

    if T0 is None:
        T0 = np.concatenate([np.full(ng, 1400.0), np.full(npar, 1350.0)])
    sol = root(balances, T0, method="hybr", options={"maxfev": 20000})
    det = balances(sol.x, detalle=True)
    Q_tubos = det["rad_s"][:nt] + det["conv"][:nt]                    # W por zona de tubo
    A_t = z.A[:nt]
    # humos que salen por el techo (columna a columna)
    top = [z.gas(ix, nz - 1) for ix in range(nx)]
    H_sale = sum(flujo_sale[k] * det["hT"][k] * 1e3 for k in top)
    n_sale = sum(flujo_sale[k] for k in top)
    # temperatura de mezcla de humos a la salida
    from scipy.optimize import brentq
    T_puente = brentq(lambda T: _entalpia_humos(comb, T) * 1e3 * n_sale - H_sale, 400, 2600)
    perdida_total = det["perdida"].sum()
    Q_abs = Q_tubos.sum()
    calor_entra = n_comb * h_entra * 1e3
    return dict(
        convergio=bool(sol.success), mensaje=sol.message,
        T_gas=det["Tg"].reshape(nx, nz), T_pared=det["Ts"][nt:],
        Q_tubo=Q_tubos.reshape(len(g["tubos"]), g["n_bandas"]),
        flux_tubo_ext=(Q_tubos / A_t).reshape(len(g["tubos"]), g["n_bandas"]),
        Q_absorbido_W=Q_abs, Q_fuego_W=Q_fuego_W, eficiencia=Q_abs / Q_fuego_W,
        T_puente_K=T_puente, perdida_paredes_W=perdida_total,
        cierre_balance_W=calor_entra - Q_abs - H_sale - perdida_total,
        combustion=comb, p_abs_atm=p_abs, x=sol.x, zonas=z,
    )


def flux_por_serpentin(g, res):
    """Flux externo medio [W/m²] por número de tubo (1..n) y banda, promedio de los serpentines."""
    nums = sorted({t[4] for t in g["tubos"]})
    out = np.zeros((len(nums), g["n_bandas"]))
    for j, num in enumerate(nums):
        idx = [i for i, t in enumerate(g["tubos"]) if t[4] == num]
        out[j] = res["flux_tubo_ext"][idx].mean(axis=0)
    return out


# --------------------------------------------------------------------------------------
# Acople con el serpentín (motor_reactor + ciclo)
# --------------------------------------------------------------------------------------
def _tramos_serpentin(L_total):
    """(inicio, fin) de los tramos rectos del serpentín del modelo y sus curvas."""
    import motor_reactor as m
    curvas = m.CURVAS_Z
    rectos = []
    for k in range(len(curvas) + 1):
        a = 0.0 if k == 0 else curvas[k - 1][1]
        b = curvas[k][0] if k < len(curvas) else L_total
        rectos.append((a, b))
    return rectos, curvas


def _altura_relativa(k, f):
    """Altura relativa (0 piso, 1 techo) en el tubo k (0 = tubo 1) a la fracción f de su
    recorrido. El tubo 1 baja desde el techo (entrada por arriba) y el 10 sube a la salida."""
    return 1.0 - f if k % 2 == 0 else f


def _fraccion_curva(g):
    """Fracción de la altura del tubo del firebox que corresponde a la media curva inferior."""
    if g is None or not g.get("dL_curva"):
        return 0.0
    return g["dL_curva"] / g["L_tubo"]


def _tubo_y_altura(zi, rectos, curvas, hc):
    """Para una posición zi del serpentín: (tubo k, altura relativa 0-1 en el tubo del
    firebox) o (None, None) si está fuera de la cámara (curvas de arriba, o curvas de abajo
    cuando no se modelan, hc = 0)."""
    for k, (a, b) in enumerate(rectos):
        if a <= zi <= b:
            return k, hc + (1 - hc) * _altura_relativa(k, (zi - a) / (b - a))
    for k, (a, b) in enumerate(curvas):
        if a < zi < b and k % 2 == 0 and hc > 0:     # curva de abajo (tras un tubo que baja)
            s = (zi - a) / (b - a)
            return (k, hc * (1 - 2 * s)) if s < 0.5 else (k + 1, hc * (2 * s - 1))
    return None, None


def _z_de_altura(k, h, rectos, curvas, hc):
    """Inversa de _tubo_y_altura: posición del serpentín en el tubo k a la altura h."""
    if h >= hc or hc == 0:
        f = (h - hc) / (1 - hc)
        f_rec = 1 - f if k % 2 == 0 else f
        a, b = rectos[k]
        return a + f_rec * (b - a)
    if k % 2 == 0:                                     # baja y sigue en la curva k
        a, b = curvas[k]
        return a + 0.5 * (1 - h / hc) * (b - a)
    a, b = curvas[k - 1]                               # viene de la curva k-1 y sube
    return a + (0.5 + 0.5 * h / hc) * (b - a)


# Flux externo relativo (media 1) por número de tubo (filas, 1..10) y banda de altura
# (columnas, del piso al techo) en la celda KTI con curvas inferiores, de la simulación
# acoplada de una corrida típica (3026 lb/h de etano por serpentín, vapor/carga 0.32,
# crossover 854 °F, COT 1520 °F, 22.7 psia). Se usa como forma del flux por defecto cuando
# el serpentín se corre sin el firebox (corrida simple y ciclo).
FLUX_TIPICO = [
    [1.624, 1.562, 1.558, 1.573, 1.603, 1.622, 1.625, 1.556],
    [1.525, 1.375, 1.280, 1.213, 1.152, 1.092, 1.028, 0.895],
    [1.127, 1.038, 1.007, 0.994, 0.996, 0.996, 0.987, 0.903],
    [1.131, 1.020, 0.976, 0.946, 0.922, 0.901, 0.863, 0.811],
    [1.115, 1.017, 0.974, 0.955, 0.938, 0.924, 0.891, 0.795],
    [1.098, 0.988, 0.942, 0.916, 0.895, 0.873, 0.831, 0.732],
    [1.060, 0.965, 0.931, 0.906, 0.893, 0.874, 0.833, 0.780],
    [1.052, 0.949, 0.899, 0.868, 0.847, 0.817, 0.769, 0.663],
    [1.013, 0.922, 0.882, 0.864, 0.849, 0.828, 0.763, 0.669],
    [1.002, 0.890, 0.847, 0.816, 0.788, 0.760, 0.652, 0.562],
]
_CACHE_PERFIL_TIPICO = {}


def perfil_tipico(L_total):
    """Forma del flux típica (media 1) a lo largo del serpentín, sin correr el firebox."""
    clave = round(float(L_total), 6)
    if clave not in _CACHE_PERFIL_TIPICO:
        import motor_reactor as m
        a, b = m.CURVAS_Z[0]
        g = {"dL_curva": 0.5 * (b - a), "L_tubo": 26.904 * FT + 0.5 * (b - a)}
        _CACHE_PERFIL_TIPICO[clave] = perfil_desde_firebox(np.array(FLUX_TIPICO), L_total, g=g)
    return _CACHE_PERFIL_TIPICO[clave]


def perfil_desde_firebox(flux_num_banda, L_total, n_puntos=3000, g=None):
    """
    Forma del flux a lo largo del serpentín (media 1) a partir del flux externo por número
    de tubo y banda de altura. Curvas inferiores: si la geometría las incluye (g con
    dL_curva), el flux de la banda baja del tubo que las representa; si no, el promedio de
    las bandas de abajo de los dos tubos. Curvas superiores: 0 (pasan por el techo, fuera
    de la cámara: manual CTIP 3.1).
    """
    rectos, curvas = _tramos_serpentin(L_total)
    nb = flux_num_banda.shape[1]
    hc = _fraccion_curva(g)
    z = np.linspace(0.0, L_total, n_puntos)
    q = np.zeros_like(z)
    for i, zi in enumerate(z):
        k, h = _tubo_y_altura(zi, rectos, curvas, hc)
        if k is not None:
            q[i] = flux_num_banda[k, min(int(h * nb), nb - 1)]
            continue
        for j, (a, b) in enumerate(curvas):
            if a < zi < b and j % 2 == 0 and hc == 0:
                q[i] = 0.5 * (flux_num_banda[j, 0] + flux_num_banda[j + 1, 0])
                break
    media = np.trapezoid(q, z) / L_total
    return z, q / media


def temperaturas_tubo_desde_serpentin(df, g, L_total):
    """Temperatura de piel externa media por zona de tubo (n_tubos × n_bandas) desde el
    resultado del serpentín (columna Tp_K). Los 4 serpentines se toman iguales."""
    rectos, curvas = _tramos_serpentin(L_total)
    nb = g["n_bandas"]
    hc = _fraccion_curva(g)
    zt, Tp = df["z_m"].to_numpy(), df["Tp_K"].to_numpy()
    T_num = np.zeros((len(rectos), nb))
    for k in range(len(rectos)):
        for j in range(nb):
            # banda j (desde el piso) ↔ posición en el serpentín (tubo recto o media curva)
            hh = np.linspace(j / nb, (j + 1) / nb, 21)[:-1] + 0.5 / (20 * nb)
            zz = [_z_de_altura(k, h, rectos, curvas, hc) for h in hh]
            T_num[k, j] = np.interp(zz, zt, Tp).mean()
    return np.array([T_num[t[4] - 1] for t in g["tubos"]])


def acoplar_serpentin(entradas, g=None, COT_F=1553.0, Pout_Pa=None, gas_combustible=None,
                      exceso_aire=0.15, perfil_espesor=None, max_iter=12, tol=0.003,
                      verbose=True, **kw_firebox):
    """
    Lazo externo de Plehiers y Froment: el serpentín (con la COT objetivo) da la piel de los
    tubos y el calor que necesita; el firebox, con ese fuego y esas pieles, da la forma del
    flux. Se itera hasta que la forma del flux y el fuego convergen.

    Devuelve el fuego necesario (PCI), la eficiencia, la temperatura de puente, el perfil de
    flux, los resultados del firebox y del serpentín.
    """
    import ciclo
    import motor_reactor as m
    g = g or geometria_kti()
    n_serp = len({t[3] for t in g["tubos"]})
    d_int = None
    COT_K = m.F_to_K(COT_F)
    Pout = Pout_Pa if Pout_Pa is not None else (14.08 + 14.696) * 6894.757
    qz = m.qz_btu_h_ft2_to_w_m2(entradas.get("qz_BTU_h_ft2", 20000.0))
    Pin = m.psi_to_Pa(entradas.get("Pin_psi", 44.8))
    ent = dict(entradas)
    ent["perfil_flux"] = None
    Q_fuego = None
    historia = []
    res = None
    for it in range(max_iter):
        qz, Pin, sol, c, e = ciclo.resolver_condiciones_objetivo(ent, perfil_espesor, COT_K, Pout, qz, Pin)
        df = m.construir_resultados(sol.t, sol.y, e, c)
        L = e["L"]
        d_int = e["d"]
        # Calor que necesita el horno en los tramos dentro de la cámara (W)
        zz = np.linspace(0, L, 4000)
        qloc = np.array([m.qz_local(zi, c) for zi in zz]) * math.pi * d_int
        Q_serp = np.trapezoid(qloc, zz)
        rectos, curvas = _tramos_serpentin(L)
        dentro = np.zeros_like(zz, bool)
        for a, b in rectos:
            dentro |= (zz >= a) & (zz <= b)
        if _fraccion_curva(g) > 0:                     # curvas de abajo dentro de la cámara
            for k, (a, b) in enumerate(curvas):
                if k % 2 == 0:
                    dentro |= (zz > a) & (zz < b)
        Q_rectos = np.trapezoid(np.where(dentro, qloc, 0.0), zz) * n_serp
        T_tubos = temperaturas_tubo_desde_serpentin(df, g, L)
        if Q_fuego is None:
            Q_fuego = Q_rectos / 0.40
        # Fuego que da el calor necesario (2-3 pasos de secante sobre la eficiencia)
        for _ in range(4):
            res = simular_firebox(g, T_tubos, Q_fuego, gas_combustible=gas_combustible,
                                  exceso_aire=exceso_aire, T0=None if res is None else res["x"], **kw_firebox)
            error = res["Q_absorbido_W"] / Q_rectos - 1
            if abs(error) < tol / 3:
                break
            Q_fuego *= Q_rectos / res["Q_absorbido_W"] * (1 + 0.0 * error)
        flux = flux_por_serpentin(g, res)
        z_p, f_p = perfil_desde_firebox(flux, L, g=g)
        cambio = np.inf if ent["perfil_flux"] is None else \
            np.max(np.abs(f_p - np.interp(z_p, *ent["perfil_flux"])))
        historia.append(dict(iter=it, qz_medio_kW_m2=qz / 1e3, Pin_kPa=Pin / 1e3, Q_fuego_MW=Q_fuego / 1e6,
                             eficiencia=res["eficiencia"], T_puente_F=(res["T_puente_K"] - 273.15) * 1.8 + 32,
                             Tpiel_max_F=(df["Tp_K"].max() - 273.15) * 1.8 + 32,
                             conversion_pct=float(df["Conversion_etano_pct"].iloc[-1]), cambio_perfil=cambio))
        if verbose:
            h = historia[-1]
            print(f"it {it}: qz medio {h['qz_medio_kW_m2']:.1f} kW/m2  fuego {h['Q_fuego_MW']:.2f} MW  "
                  f"efic {100*h['eficiencia']:.1f} %  puente {h['T_puente_F']:.0f} °F  piel máx {h['Tpiel_max_F']:.0f} °F  "
                  f"conv {h['conversion_pct']:.2f} %  Δperfil {cambio:.3f}")
        # relajación del perfil
        if ent["perfil_flux"] is not None:
            f_p = 0.5 * f_p + 0.5 * np.interp(z_p, *ent["perfil_flux"])
        ent["perfil_flux"] = (z_p, f_p)
        if cambio < tol * 10 and it > 0:
            break
    convergio = bool(cambio < tol * 10 and abs(error) < tol)
    if not convergio:
        import warnings
        warnings.warn(f"acoplar_serpentin no convergió en {max_iter} iteraciones: cambio del perfil "
                      f"{cambio:.3f}, error de calor {100 * error:+.2f} %")
    return dict(Q_fuego_W=res["Q_fuego_W"], convergio=convergio, error_calor=float(error), eficiencia=res["eficiencia"], T_puente_K=res["T_puente_K"],
                perfil_flux=ent["perfil_flux"], firebox=res, serpentin=df, qz_medio=qz, Pin_Pa=Pin,
                historia=historia, entradas=ent)
