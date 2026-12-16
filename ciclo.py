# -*- coding: utf-8 -*-
"""
Simulación de un ciclo de corrida del serpentín hasta el decoking.

En planta, el horno se opera manteniendo la temperatura de salida (COT) con el fuego,
y la presión de salida la fija el sistema aguas abajo. A medida que se deposita coque:
- hay que dar más calor (qz) para sostener la COT,
- sube la temperatura de piel por la resistencia térmica del coque,
- sube la presión de entrada por el estrechamiento del tubo.

Política alternativa (politica="conversion"): mantener la conversión de etano constante
y dejar que la COT resulte, como en Plehiers, Reyniers y Froment (1990). Con el coque
sube la presión y baja la selectividad; para sostener la conversión la COT cambia poco.

El ciclo termina cuando la piel llega a 1324 K (1925 °F) o la presión de entrada sube
5 psi sobre la del inicio de corrida (criterios de la tesis, cap. 3).

Procedimiento por paso de tiempo:
1. Con el perfil de coque actual, buscar qz y presión de entrada que den la COT (o la
   conversión) y la presión de salida objetivo.
2. Calcular la velocidad local de deposición rc(z) y sumar el espesor del paso.
"""

import math
import numpy as np
import pandas as pd

import motor_reactor as m
import reciclo as rec


def _resolver(entradas, qz, Pin, perfil, n_puntos=200):
    c, e, y0 = m.preparar_modelo(entradas, qz_w_m2=qz, Pin_Pa=Pin, perfil_espesor=perfil)
    sol = m.integrar(c, e, y0, n_puntos=n_puntos, rtol=1e-5)
    return sol, c, e


def _secante(f, x0, x1, tol, max_iter=20, x_min=None, x_max=None, f0=None):
    """
    Raíz de f por secante con límites. f puede lanzar ColapsoPresion (se trata como valor muy negativo).
    Si ya se conoce f(x0) se pasa en f0 para no repetir la integración. Si x0 ya cumple la
    tolerancia se devuelve sin evaluar x1 (la última evaluación de f es siempre la del valor devuelto).
    """
    if f0 is None:
        f0 = f(x0)
    if abs(f0) < tol:
        return x0
    f1 = f(x1)
    for _ in range(max_iter):
        if abs(f1) < tol:
            return x1
        if f1 == f0:
            break
        x2 = x1 - f1 * (x1 - x0) / (f1 - f0)
        if x_min is not None:
            x2 = max(x2, x_min)
        if x_max is not None:
            x2 = min(x2, x_max)
        x0, f0 = x1, f1
        x1, f1 = x2, f(x2)
    if abs(f1) < 10 * tol:
        return x1
    raise RuntimeError("No se encontró solución para las condiciones objetivo.")


def _conversion_etano(sol, e):
    """Conversión de etano a la salida (fracción), con la misma base que _indicadores."""
    F0 = e["XC2H6"] * e["FeH"] / 30.07
    return (F0 - sol.y[0, -1]) / F0


def resolver_condiciones_objetivo(entradas, perfil, COT_K, Pout_Pa, qz0, Pin0, conversion_obj=None):
    """
    Encuentra qz [W/m2] y presión de entrada [Pa] que dan la condición de salida objetivo
    y la presión de salida con el perfil de coque dado. Devuelve (qz, Pin, sol, c, e).

    conversion_obj = None: el objetivo es la COT (COT_K).
    conversion_obj dado (fracción): el objetivo es la conversión de etano; la COT resulta.
    """
    cache = {}

    def qz_para(Pin, qz_ini):
        def f(qz):
            sol, c, e = _resolver(entradas, qz, Pin, perfil)   # puede lanzar ColapsoPresion
            cache["ultimo"] = (sol, c, e)
            if conversion_obj is None:
                return sol.y[10, -1] - COT_K
            # en puntos porcentuales para que la tolerancia sea comparable
            return 100.0 * (_conversion_etano(sol, e) - conversion_obj)
        tol = 0.2 if conversion_obj is None else 0.01   # 0.2 K o 0.01 puntos de conversión
        qz = _secante(f, qz_ini, qz_ini * 1.03, tol=tol, x_min=5e3, x_max=2.5e5)
        return qz, cache["ultimo"]

    estado = {"qz": qz0}

    def g(Pin):
        qz, (sol, c, e) = qz_para(Pin, estado["qz"])
        estado.update(qz=qz, sol=sol, c=c, e=e, Pin=Pin)
        return sol.y[11, -1] - Pout_Pa

    # Si la presión de entrada inicial no alcanza (el gas se bloquea), subirla primero.
    for _ in range(25):
        try:
            g0 = g(Pin0)
            break
        except m.ColapsoPresion:
            Pin0 *= 1.15
    else:
        raise RuntimeError("No se encontró una presión de entrada que evite el bloqueo hidráulico.")

    def g_seguro(Pin):
        try:
            return g(Pin)
        except m.ColapsoPresion:
            return -(Pout_Pa - 3.0e4)   # equivale a llegar con 0.3 bar a la salida

    Pin = _secante(g_seguro, Pin0, Pin0 + 5e3, tol=300.0, x_min=Pout_Pa + 1e3, x_max=1.5e6, f0=g0)
    if estado["Pin"] != Pin:
        g(Pin)  # deja en 'estado' la solución del Pin final (solo si la última evaluación fue otra)
    return estado["qz"], Pin, estado["sol"], estado["c"], estado["e"]


def _indicadores(dia, qz, Pin, sol, c, e, recuperacion=1.0):
    df = m.construir_resultados(sol.t, sol.y, e, c)
    ini = df.iloc[0]
    fin = df.iloc[-1]
    F0_C2H6 = e["XC2H6"] * e["FeH"] / 30.07
    F0_C2H4 = e["XC2H4"] * e["FeH"] / 28.05
    conv = (F0_C2H6 - fin["FC2H6"]) / F0_C2H6
    sel = (fin["FC2H4"] - F0_C2H4) / max(F0_C2H6 - fin["FC2H6"], 1e-12)
    fila = {
        "Dia": dia,
        "qz_W_m2": qz,
        "Calor_MW_serpentin": qz * math.pi * e["d"] * e["L"] / 1e6,
        "Pin_Pa": Pin,
        "Pout_Pa": fin["P_Pa"],
        "DeltaP_kPa": (Pin - fin["P_Pa"]) / 1e3,
        "COT_K": fin["T_K"],
        "Tpiel_max_K": df["Tp_K"].max(),
        "z_Tpiel_max_m": float(df.loc[df["Tp_K"].idxmax(), "z_m"]),
        "Espesor_max_mm": df["Coke_mm"].max(),
        "Conversion_pct": 100.0 * conv,
        "Selectividad_C2H4_pct": 100.0 * sel,
        "Etileno_lb_h": fin["Etileno_lb_h"],
        "Carga_HC_lb_h": e["FeH"] * 3600.0 / m.G_PER_LB,
    }
    b = rec.balance_reciclo(ini["Etano_lb_h"], fin["Etano_lb_h"], ini["Etileno_lb_h"],
                            fin["Etileno_lb_h"], recuperacion)
    fila.update({
        "Etano_entrada_lb_h": b["Etano_combinado_lb_h"],
        "Etano_salida_lb_h": fin["Etano_lb_h"],
        "Etano_fresco_lb_h": b["Etano_fresco_lb_h"],
        "Etano_reciclo_lb_h": b["Etano_reciclo_lb_h"],
        "Etano_perdido_lb_h": b["Etano_perdido_lb_h"],
        "Relacion_reciclo_fresco": b["Relacion_reciclo_fresco"],
        "Pasos_promedio": b["Pasos_promedio"],
        "Pasos_99_9_pct": b["Pasos_99_9_pct"],
        "Etileno_neto_lb_h": b["Etileno_neto_lb_h"],
        "Rendimiento_global_pct": 100.0 * b["Rendimiento_global_masa"],
    })
    # Producción neta (salida − entrada) del resto de componentes, para la economía
    for nombre in ["Hidrogeno", "Metano", "Propileno", "Acetileno", "Butadieno", "Propano", "Coque"]:
        fila[f"Neto_{nombre}_lb_h"] = fin[f"{nombre}_lb_h"] - ini[f"{nombre}_lb_h"]
    return fila, df


def _fraccion_etano(entradas):
    comp = entradas.get("composicion_carga") or m.COMPOSICION_CARGA_DEFECTO
    tot = sum(comp.values())
    return comp["C2H6"] / tot


def _ajustar_carga(entradas, etano_fresco_lb_h, conversion, recuperacion):
    """Fija la carga combinada al horno que corresponde a la carga fresca y la conversión dadas.
    Mantiene la relación vapor/hidrocarburo."""
    etano_comb = rec.carga_combinada_desde_fresca(etano_fresco_lb_h, conversion, recuperacion)
    FeH = etano_comb / _fraccion_etano(entradas)
    relacion_vapor = entradas["FeV_lb_h"] / entradas["FeH_lb_h"]
    nuevas = dict(entradas)
    nuevas["FeH_lb_h"] = FeH
    nuevas["FeV_lb_h"] = FeH * relacion_vapor
    return nuevas


def simular_ciclo(entradas, COT_F=1520.0, Pout_Pa=156468.0, paso_dias=3.0, dias_max=150.0,
                  T_piel_max_K=m.T_PIEL_MAX_K, delta_Pin_max_Pa=m.DELTA_PIN_MAX_PA,
                  etano_fresco_lb_h=None, recuperacion_reciclo=1.0, politica="COT",
                  conversion_obj_pct=None, verbose=False, progreso=None):
    """
    Simula el ciclo de corrida de un serpentín manteniendo la presión de salida y,
    según la política de operación:
    - politica = "COT": COT constante (COT_F); la conversión resulta y baja con el coque.
    - politica = "conversion": conversión de etano constante (conversion_obj_pct, en %);
      el calor se ajusta en cada paso para lograrla y la COT resulta (Plehiers, Reyniers
      y Froment, IECR 29 (1990) 636: conversión fija, la COT baja unos 3 °C en la corrida).
      Si conversion_obj_pct es None se usa la conversión del día 0 a la COT_F dada.

    Carga al horno:
    - etano_fresco_lb_h = None: FeH_lb_h de 'entradas' es la carga COMBINADA (fresca +
      reciclo, la que mide el DCS) y se mantiene constante. El reciclo y la carga fresca
      equivalentes se calculan en cada paso.
    - etano_fresco_lb_h dado (por serpentín): se mantiene la carga fresca y la carga
      combinada se ajusta a la conversión, FeH = fresca / (1 - r(1 - X)) / fracción de
      etano. En el día 0 se itera hasta cerrar el lazo; después se usa la conversión del
      paso anterior (cambia despacio). La relación vapor/hidrocarburo se mantiene.

    recuperacion_reciclo: fracción del etano no convertido que vuelve al horno.

    Con conversión constante y carga fresca fija, la carga combinada queda fija desde el
    día 0 (depende solo de la conversión).

    progreso: función opcional progreso(dia, dias_max, fila) que se llama al terminar cada paso
    (la app la usa para mostrar el avance).

    Devuelve (tabla_diaria, resumen) donde resumen incluye el día estimado de fin de
    corrida y el criterio que lo determinó.
    """
    if politica not in ("COT", "conversion"):
        raise ValueError("politica debe ser 'COT' o 'conversion'")
    COT_K = m.F_to_K(COT_F)
    X_obj = None
    if politica == "conversion" and conversion_obj_pct is not None:
        X_obj = conversion_obj_pct / 100.0
        if not 0.05 <= X_obj <= 0.95:
            raise ValueError("La conversión objetivo debe estar entre 5 % y 95 %.")
    if etano_fresco_lb_h is not None:
        entradas = _ajustar_carga(entradas, etano_fresco_lb_h, X_obj or 0.6, recuperacion_reciclo)
    qz = m.qz_btu_h_ft2_to_w_m2(entradas.get("qz_BTU_h_ft2", 20000.0))
    Pin = Pout_Pa + 1.0e5
    perfil = None
    filas = []
    Pin_inicio = None
    fin = None
    dia = 0.0
    anterior = None   # (qz, Pin) resueltos en el paso anterior, para extrapolar el punto de partida

    sin_solucion = None
    while dia <= dias_max + 1e-9:
        try:
            if politica == "conversion" and X_obj is None:
                # Conversión objetivo = la del día 0 a la COT dada
                # (con carga fresca fija se cierra el lazo de reciclo a esa COT)
                for _ in range(8 if etano_fresco_lb_h is not None else 1):
                    qz, Pin, sol, c, e = resolver_condiciones_objetivo(entradas, perfil, COT_K, Pout_Pa, qz, Pin)
                    X_obj = _conversion_etano(sol, e)
                    if etano_fresco_lb_h is None:
                        break
                    nuevas = _ajustar_carga(entradas, etano_fresco_lb_h, X_obj, recuperacion_reciclo)
                    cambio = abs(nuevas["FeH_lb_h"] / entradas["FeH_lb_h"] - 1.0)
                    entradas = nuevas
                    if cambio < 2e-3:
                        break
            qz, Pin, sol, c, e = resolver_condiciones_objetivo(entradas, perfil, COT_K, Pout_Pa, qz, Pin,
                                                               conversion_obj=X_obj)
            fila, _ = _indicadores(dia, qz, Pin, sol, c, e, recuperacion_reciclo)
            if etano_fresco_lb_h is not None and politica == "COT" and not filas:
                # Día 0: cerrar el lazo de reciclo (sustitución sucesiva sobre la carga combinada)
                for _ in range(8):
                    nuevas = _ajustar_carga(entradas, etano_fresco_lb_h, fila["Conversion_pct"] / 100.0,
                                            recuperacion_reciclo)
                    cambio = abs(nuevas["FeH_lb_h"] / entradas["FeH_lb_h"] - 1.0)
                    entradas = nuevas
                    qz, Pin, sol, c, e = resolver_condiciones_objetivo(entradas, perfil, COT_K, Pout_Pa, qz, Pin)
                    fila, _ = _indicadores(dia, qz, Pin, sol, c, e, recuperacion_reciclo)
                    if cambio < 2e-3:
                        break
        except (RuntimeError, m.ColapsoPresion) as ex:
            detalle = (f"día {dia:.0f}: no se encontró calor y presión de entrada que den la condición pedida "
                       f"con una carga combinada de {entradas['FeH_lb_h']:,.0f} lb/h por serpentín "
                       f"(× serpentines por horno para el total).")
            if etano_fresco_lb_h is not None:
                detalle += (" Con carga fresca fija, la carga combinada es fresca / (1 − r(1 − X)): si la "
                            "conversión es baja (COT baja), la carga combinada crece hasta que el serpentín no "
                            "la admite. Revisar el etano fresco por horno o subir la COT.")
            if not filas:
                raise RuntimeError("No se encontró solución en el " + detalle) from ex
            sin_solucion = detalle
            fin = (filas[-1]["Dia"], "sin solución")
            break
        filas.append(fila)
        if Pin_inicio is None:
            Pin_inicio = Pin
        if progreso is not None:
            progreso(dia, dias_max, fila)
        if verbose:
            print(f"día {dia:6.1f}  COT {fila['COT_K']:6.1f} K  X {fila['Conversion_pct']:5.2f} %  qz {qz/1e3:6.1f} kW/m2  Pin {Pin/1e3:6.1f} kPa  "
                  f"piel max {fila['Tpiel_max_K']:6.1f} K  coque max {fila['Espesor_max_mm']:5.2f} mm")

        motivo = None
        if fila["Tpiel_max_K"] >= T_piel_max_K:
            motivo = "temperatura de piel"
        elif Pin - Pin_inicio >= delta_Pin_max_Pa:
            motivo = "presión de entrada"
        if motivo:
            fin = (dia, motivo)
            break

        rc = m.tasa_coque_perfil(sol.t, sol.y, e, c)
        perfil = m.avanzar_espesor(perfil, sol.t, rc, paso_dias, c)
        dia += paso_dias
        # Punto de partida del paso siguiente: extrapolación lineal de qz y presión de entrada
        # (cambian suave con el coque). Solo acelera la búsqueda; la solución es la misma.
        resuelto = (qz, Pin)
        if anterior is not None:
            qz = 2.0 * qz - anterior[0]
            Pin = max(2.0 * Pin - anterior[1], Pout_Pa + 2.0e3)
        anterior = resuelto
        if etano_fresco_lb_h is not None and politica == "COT":
            # Conversión esperada en el próximo paso: extrapolación lineal de los dos últimos
            X = fila["Conversion_pct"] / 100.0
            if len(filas) >= 2:
                X += X - filas[-2]["Conversion_pct"] / 100.0
            entradas = _ajustar_carga(entradas, etano_fresco_lb_h, X, recuperacion_reciclo)

    tabla = pd.DataFrame(filas)
    tabla["Delta_Pin_psi"] = (tabla["Pin_Pa"] - Pin_inicio) / 6894.757293168361

    if fin is not None and fin[1] == "sin solución":
        dia_fin = None
    elif fin is not None and len(tabla) >= 2:
        # Interpolar el día en que se cruza el criterio
        a, b = tabla.iloc[-2], tabla.iloc[-1]
        if fin[1] == "temperatura de piel":
            va, vb, lim = a["Tpiel_max_K"], b["Tpiel_max_K"], T_piel_max_K
        else:
            va, vb, lim = a["Pin_Pa"] - Pin_inicio, b["Pin_Pa"] - Pin_inicio, delta_Pin_max_Pa
        frac = (lim - va) / (vb - va) if vb != va else 1.0
        dia_fin = a["Dia"] + frac * (b["Dia"] - a["Dia"])
    elif fin is not None:
        dia_fin = fin[0]
    else:
        dia_fin = None

    resumen = {
        "dia_fin_corrida": dia_fin,
        "criterio": fin[1] if fin else f"no se alcanzó en {dias_max:.0f} días",
        "politica": politica,
        "COT_K": COT_K,
        "conversion_obj_pct": 100.0 * X_obj if X_obj is not None else None,
        "COT_inicio_K": float(tabla["COT_K"].iloc[0]),
        "COT_fin_K": float(tabla["COT_K"].iloc[-1]),
        "Pout_Pa": Pout_Pa,
        "Pin_inicio_Pa": Pin_inicio,
        "modo_carga": "fresca fija" if etano_fresco_lb_h is not None else "combinada fija",
        "recuperacion_reciclo": recuperacion_reciclo,
        "sin_solucion": sin_solucion,
    }
    return tabla, resumen
