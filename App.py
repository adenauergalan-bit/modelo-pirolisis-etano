import importlib
import io
import pandas as pd
import streamlit as st
import matplotlib.pyplot as plt

# Streamlit Cloud vuelve a ejecutar App.py tras cada push, pero puede dejar en memoria la
# versión anterior de los módulos del modelo. Eso dio "simular_ciclo() got an unexpected
# keyword argument" tras el PR 6. Se recargan en orden de dependencia en cada ejecución
# (cuesta milisegundos).
import motor_reactor, azufre, reciclo, gas_combustible, economia, ciclo, informe, firebox, convectiva, horno, vapor, limites
for _modulo in (motor_reactor, azufre, reciclo, gas_combustible, economia, ciclo, informe,
                firebox, convectiva, horno, vapor, limites):
    importlib.reload(_modulo)

from motor_reactor import (
    resolver_reactor_core,
    construir_balance_masa_extremos,
    COMPOSICION_CARGA_DEFECTO,
    psi_to_Pa,
    Pa_to_psi,
)
from ciclo import simular_ciclo
import azufre
import gas_combustible as gc
import economia as eco

P_ATM_PSI = informe.P_ATM_PSI   # presión atmosférica para pasar psig ↔ psia (la del vapor y la hoja KTI)


st.set_page_config(
    page_title=" 🔥 Modelo Horno Reactor de Pirólisis de Etano",
    page_icon="🔥",
    layout="wide"
)


# -----------------------------------------------------------------------------
# UTILIDADES
# -----------------------------------------------------------------------------
def exportar_excel_bytes(df, balance_df, entradas_usuario):
    buffer = io.BytesIO()

    resumen_entradas = pd.DataFrame({
        "Variable": list(entradas_usuario.keys()),
        "Valor": [str(v) if isinstance(v, dict) else v for v in entradas_usuario.values()]
    })
    resumen_entradas["Nota"] = ["por serpentín (carga del horno ÷ serpentines)" if k in ("FeH_lb_h", "FeV_lb_h")
                                else f"psia (absoluta) = psig + {P_ATM_PSI}" if k == "Pin_psi"
                                else "" for k in entradas_usuario]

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

    with pd.ExcelWriter(buffer, engine="openpyxl") as writer:
        df_out.to_excel(writer, sheet_name="Perfil_Reactor", index=False)
        balance_df.to_excel(writer, sheet_name="Balance_Extremos", index=False)
        resumen_entradas.to_excel(writer, sheet_name="Entradas_Usuario", index=False)

    buffer.seek(0)
    return buffer.getvalue()


def fig_etano_etileno(df):
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(df["z_ft"], df["Etano_lb_h"], label="Etano [lb/h]")
    ax.plot(df["z_ft"], df["Etileno_lb_h"], label="Etileno [lb/h]")
    ax.set_title("Etano y Etileno (por serpentín)", fontweight="bold")
    ax.set_xlabel("Longitud del reactor [ft]")
    ax.set_ylabel("Flujo másico [lb/h]")
    ax.grid(True, alpha=0.25)
    ax.legend()
    return fig


def fig_h2_propano(df):
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(df["z_ft"], df["Hidrogeno_lb_h"], label="H₂ [lb/h]")
    ax.plot(df["z_ft"], df["Propano_lb_h"], label="Propano [lb/h]")
    ax.set_title("Hidrógeno y Propano (por serpentín)", fontweight="bold")
    ax.set_xlabel("Longitud del reactor [ft]")
    ax.set_ylabel("Flujo másico [lb/h]")
    ax.grid(True, alpha=0.25)
    ax.legend()
    return fig


def fig_temperaturas(df):
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(df["z_ft"], df["T_F"], label="Temperatura proceso [°F]")
    ax.plot(df["z_ft"], df["Tp_F"], label="Temperatura piel [°F]")
    ax.set_title("Temperaturas", fontweight="bold")
    ax.set_xlabel("Longitud del reactor [ft]")
    ax.set_ylabel("°F")
    ax.grid(True, alpha=0.25)
    ax.legend()
    return fig


def fig_presion(df):
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(df["z_ft"], df["P_psi"] - P_ATM_PSI, label="Presión [psig]")
    ax.set_title("Perfil de presión", fontweight="bold")
    ax.set_xlabel("Longitud del reactor [ft]")
    ax.set_ylabel("psig")
    ax.grid(True, alpha=0.25)
    ax.legend()
    return fig


def fig_coque(df):
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(df["z_ft"], df["Coke_mm"], label="Espesor coque [mm]")
    ax.set_title("Espesor de coque", fontweight="bold")
    ax.set_xlabel("Longitud del reactor [ft]")
    ax.set_ylabel("mm")
    ax.grid(True, alpha=0.25)
    ax.legend()
    return fig


def fig_conversion(df):
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(100.0 * df["z_m"] / df["z_m"].iloc[-1], df["Conversion_etano_pct"], label="Conversión de etano [%]")
    ax.set_title("Conversión del etano", fontweight="bold")
    ax.set_xlabel("Longitud del reactor [%]")
    ax.set_ylabel("%")
    ax.grid(True, alpha=0.25)
    ax.legend()
    return fig


# -----------------------------------------------------------------------------
# INTERFAZ
# -----------------------------------------------------------------------------
st.title("🔥 Modelo Operativo de Pirólisis de Etano")
st.caption("Herramienta de simulación para evaluación rápida de condiciones operativas.")

with st.sidebar:
    st.header("Entradas del modelo")

    Tin_F = st.number_input(
        "Temperatura de entrada [°F]",
        min_value=500.0,
        max_value=2000.0,
        value=1184.0,
        step=1.0,
        format="%.2f"
    )

    modo_calor = st.radio(
        "Cómo se fija el calor al serpentín (corrida simple)",
        ["COT objetivo (el modelo calcula el flux)", "Flux qz dado (el modelo calcula la COT)"],
        help="COT objetivo: se dan la COT y la presión de salida, y el modelo busca el flux medio y la "
             "presión de entrada que las cumplen (como opera la planta). Flux qz dado: se dan el flux y la "
             "presión de entrada, y la COT y la presión de salida son resultado (modo de la tesis). "
             "En los dos casos la forma del flux a lo largo del serpentín es la del firebox.")
    por_COT = modo_calor.startswith("COT")
    COT_F = st.number_input(
        "Temperatura de salida COT [°F]", min_value=1300.0, max_value=1650.0, value=1520.0, step=5.0,
        format="%.1f",
        help="Objetivo de la corrida simple (modo COT), del horno completo y del ciclo de corrida "
             "(en el ciclo con conversión constante, solo para el día 0).")
    Pout_psig = st.number_input(
        "Presión de salida [psig]", min_value=0.0, max_value=45.0, value=8.0, step=0.1, format="%.2f",
        help="Presión manométrica a la salida del serpentín, como la da el DCS. Se usa en el modo COT, "
             f"en el horno completo y en el ciclo. El modelo trabaja en absoluta: psia = psig + {P_ATM_PSI}.")
    Pout_psia = Pout_psig + P_ATM_PSI

    Pin_psig = st.number_input(
        "Presión de entrada [psig]" + (" (la calcula el modelo)" if por_COT else ""),
        min_value=0.0,
        max_value=185.0,
        value=30.15,
        step=0.1,
        format="%.2f",
        disabled=por_COT,
        help="Presión manométrica a la entrada del serpentín (diseño KTI 30,15 psig).",
    )
    Pin_psi = Pin_psig + P_ATM_PSI   # absoluta, la que usa el motor

    FeH_horno_lb_h = st.number_input(
        "Carga de etano al horno (total) [lb/h]",
        help="Flujo total de carga del horno, como lo da el DCS. El modelo lo reparte por igual "
             "entre los serpentines en paralelo (no hay medición de flujo por serpentín).",
        min_value=1.0,
        max_value=1000000.0,
        value=17884.0,
        step=50.0,
        format="%.1f"
    )

    FeV_horno_lb_h = st.number_input(
        "Vapor de dilución al horno (total) [lb/h]",
        help="Flujo total de vapor de dilución del horno. Se reparte igual que la carga.",
        min_value=0.0,
        max_value=1000000.0,
        value=7154.0,
        step=50.0,
        format="%.1f"
    )

    n_serp = int(st.number_input(
        "Serpentines por horno", min_value=1, max_value=16, value=gc.SERPENTINES_POR_HORNO, step=1,
        help="H-4100: 4 serpentines en paralelo por horno. El modelo simula uno con la carga total "
             "dividida entre este número; balances, consumos y costos se dan por horno."))
    FeH_lb_h = FeH_horno_lb_h / n_serp
    FeV_lb_h = FeV_horno_lb_h / n_serp
    st.caption(f"Por serpentín: carga {FeH_lb_h:,.1f} lb/h, vapor {FeV_lb_h:,.1f} lb/h "
               f"(vapor/carga {FeV_lb_h / FeH_lb_h:.3f}).")

    dias_operacion = st.number_input(
        "Días de operación [días]" + (" (solo en modo flux)" if por_COT else ""),
        min_value=0.0,
        max_value=365.0,
        value=0.0,
        step=1.0,
        format="%.4f",
        help="Acumula coque con qz y presión de entrada fijos. Para mantener la "
             "temperatura de salida como en planta, use 'Ciclo de corrida'.",
        disabled=por_COT,
    )

    qz_BTU_h_ft2 = st.number_input(
        "Flujo de calor medio qz sobre superficie interna [BTU/h-ft²]" + (" (lo calcula el modelo)" if por_COT else ""),
        min_value=0.0,
        max_value=500000.0,
        value=22500.0,
        step=100.0,
        format="%.2f",
        disabled=por_COT,
    )

    rugosidad_mm = st.number_input(
        "Rugosidad de los tubos [mm]",
        min_value=0.0,
        max_value=2.0,
        value=0.0,
        step=0.01,
        format="%.3f",
        help="Fricción con Colebrook. 0 = tubo liso (correlación original). Ajustada con las "
             "corridas reales de la tesis: HRT N°3 ≈ 0.05 mm (acero nuevo), HRT N°1 ≈ 0.4 mm "
             "(rango 0.3-0.5, tubos de distintas edades). Desde código se puede dar un valor "
             "por tubo (lista de 10). No cambia la duración del ciclo, solo la caída de presión.",
    )

    with st.expander("Composición de la carga [% masa]"):
        nombres = {
            "C2H6": "Etano", "C2H4": "Etileno", "H2": "Hidrógeno", "C3H8": "Propano",
            "CH4": "Metano", "C3H6": "Propileno", "C2H2": "Acetileno", "C4H6": "Butadieno",
        }
        composicion_pct = {}
        for clave, nombre in nombres.items():
            composicion_pct[clave] = st.number_input(
                f"{nombre} ({clave})",
                min_value=0.0,
                max_value=100.0,
                value=100.0 * COMPOSICION_CARGA_DEFECTO[clave],
                step=0.1,
                format="%.3f",
                key=f"comp_{clave}",
            )
        suma_pct = sum(composicion_pct.values())
        st.caption(f"Suma: {suma_pct:.3f} % (se normaliza a 100 %)")

    with st.expander("Azufrados y DMDS (provisional)"):
        st.caption(
            "Carga y destino del DMDS: muestras ICP de planta (ago-sep 2022). "
            "Efecto sobre coque y CO: literatura (provisional). "
            "El DMDS cambia el coque solo si se indica la dosis de referencia "
            "(la dosis de planta con la que se calibró el coque)."
        )
        unidad_dmds = st.radio("Dosificación real de DMDS en",
                               ["L/h por horno (planta)", "kg/h por horno", "ppm masa sobre la carga"],
                               horizontal=True,
                               help="El reporte de turno da el DMDS en L/h por horno. Se reparte por igual "
                                    "entre los 4 serpentines.")
        carga_horno_kg_h = FeH_horno_lb_h * 0.45359237
        densidad_dmds = st.number_input("Densidad del DMDS [kg/L]", min_value=0.8, max_value=1.3,
                                        value=float(azufre.DENSIDAD_DMDS_KG_L), step=0.005, format="%.4f",
                                        help="DMDS puro a 20 °C: 1,0625 kg/L.")
        if unidad_dmds.startswith("L/h"):
            dmds_L_h = st.number_input("DMDS inyectado por horno [L/h]", min_value=0.0, max_value=200.0,
                                       value=1.0, step=0.05, format="%.2f")
            dmds_kg_h = dmds_L_h * densidad_dmds
            dmds_ppm = azufre.dmds_kg_h_a_ppm(dmds_kg_h, carga_horno_kg_h)
        elif unidad_dmds.startswith("kg/h"):
            dmds_kg_h = st.number_input("DMDS inyectado por horno [kg/h]", min_value=0.0, max_value=200.0,
                                        value=round(azufre.dmds_ppm_a_kg_h(azufre.DMDS_PPM_PLANTA_ESTIMADO,
                                                                            carga_horno_kg_h), 2),
                                        step=0.1, format="%.2f")
            dmds_ppm = azufre.dmds_kg_h_a_ppm(dmds_kg_h, carga_horno_kg_h)
        else:
            dmds_ppm = st.number_input("DMDS inyectado [ppm masa sobre la carga]", min_value=0.0,
                                       max_value=500.0, value=float(azufre.DMDS_PPM_PLANTA_ESTIMADO), step=5.0,
                                       format="%.1f")
            dmds_kg_h = azufre.dmds_ppm_a_kg_h(dmds_ppm, carga_horno_kg_h)
        dmds_L_h = dmds_kg_h / densidad_dmds
        st.caption(f"{dmds_L_h:.2f} L/h = {dmds_kg_h:.2f} kg/h = {dmds_ppm:.1f} ppm masa sobre "
                   f"{carga_horno_kg_h:,.0f} kg/h de carga del horno.")
        usar_ref = st.checkbox("Aplicar efecto del DMDS sobre el coque y el CO", value=False)
        dmds_ref = st.number_input("Dosis de referencia de la calibración [ppm masa]", min_value=0.0,
                                   max_value=500.0, value=float(azufre.DMDS_PPM_PLANTA_ESTIMADO), step=5.0,
                                   format="%.1f", disabled=not usar_ref,
                                   help="Factor de coque limitado a 0.5-2.0 hasta calibrar con corridas de planta.")
        azufrados_carga = {}
        for clave, valor in azufre.CARGA_AZUFRADOS_DEFECTO_PPMMOL.items():
            azufrados_carga[clave] = st.number_input(
                f"{clave} en la carga [ppm mol]", min_value=0.0, max_value=5000.0,
                value=float(valor), step=0.5, format="%.2f", key=f"s_{clave}")

    with st.expander("Dosificación óptima de DMDS: criterios (provisional)"):
        st.caption("La dosis recomendada es la menor que mantiene pasivado el serpentín con la carga en su "
                   "extremo BAJO de azufrados, sin pasar los límites aguas abajo con la carga en su extremo ALTO.")
        cd = azufre.CRITERIOS_DOSIS_DEFECTO
        col_a, col_b = st.columns(2)
        rango_bajo = col_a.number_input("Azufrados de la carga, extremo bajo [× valores de arriba]",
                                        min_value=0.0, max_value=50.0, value=float(cd["rango_carga"][0]), step=0.5)
        rango_alto = col_b.number_input("Azufrados de la carga, extremo alto [× valores de arriba]",
                                        min_value=0.0, max_value=50.0, value=float(cd["rango_carga"][1]), step=0.5,
                                        help="3× ≈ máximo de H2S medido en la carga en 2022 (4.3 vs 1.4 ppm masa).")
        criterios_dosis = {
            "rango_carga": (rango_bajo, max(rango_alto, rango_bajo)),
            "S_activo_min_ppmw": st.number_input("Mínimo de azufre activo para pasivar [ppm masa de S]",
                                                 min_value=0.0, max_value=300.0, value=float(cd["S_activo_min_ppmw"]),
                                                 step=1.0),
            "margen_seguridad": st.number_input("Margen sobre el mínimo [%]", min_value=0.0, max_value=200.0,
                                                value=100.0 * cd["margen_seguridad"], step=5.0) / 100.0,
            "CS2_tiofeno_DMDS_max_ppmw": st.number_input(
                "Máximo de CS2 + tiofeno que agrega el DMDS en la entrada del R-4100A [ppm masa]",
                min_value=0.0, max_value=10.0, value=float(cd["CS2_tiofeno_DMDS_max_ppmw"]), step=0.05),
            "CO_max_ppmmol": st.number_input("Máximo de CO en la entrada del R-4100A [ppm mol]", min_value=0.0,
                                             max_value=2000.0, value=float(cd["CO_max_ppmmol"]), step=5.0),
            "H2S_max_ppmw": st.number_input("Máximo de H2S a la torre cáustica [ppm masa]", min_value=0.0,
                                            max_value=5000.0, value=float(cd["H2S_max_ppmw"]), step=10.0),
        }

    with st.expander("Horno completo: convectiva y vapor HP (para el informe)"):
        incluir_horno = st.checkbox(
            "Simular radiante + convectiva y balance de vapor (tarda 1-2 min)", value=False,
            help="Corre el horno completo con la COT y la presión de salida de arriba y agrega al informe la eficiencia de "
                 "recuperación de cada banco de la convectiva y el balance de vapor HP (TLE + BFW + HPSS) "
                 "frente al vapor teórico. Usa la carga y el vapor de dilución totales de arriba, "
                 "y el O2 y el gas combustible de 'Reciclo de etano y gas combustible'. Valores por horno.")
        hc_T_etano = st.number_input("Temperatura del etano a la convectiva [°F]", min_value=0.0,
                                     max_value=400.0, value=149.0, step=1.0, format="%.1f")
        hc_T_dil = st.number_input("Temperatura del vapor de dilución [°F]", min_value=300.0,
                                   max_value=1000.0, value=692.0, step=1.0, format="%.1f")
        hc_BFW = st.number_input("Agua de caldera (BFW) medida [lb/h]", min_value=0.0, max_value=100000.0,
                                 value=28534.0, step=100.0, format="%.0f")
        hc_T_BFW = st.number_input("Temperatura del BFW a la convectiva [°F]", min_value=100.0,
                                   max_value=450.0, value=289.0, step=1.0, format="%.0f",
                                   help="Diseño KTI 289 °F.")
        hc_vapor = st.number_input("Vapor HP medido (salida del tambor) [lb/h]", min_value=0.0,
                                   max_value=100000.0, value=27679.0, step=100.0, format="%.0f")
        hc_P_tambor = st.number_input("Presión del tambor / vapor HP [psig]", min_value=200.0,
                                      max_value=700.0, value=584.0, step=1.0, format="%.1f")
        hc_T_TLE = st.number_input("Temperatura de salida del TLE (efluente) [°F]", min_value=400.0,
                                   max_value=900.0, value=590.0, step=1.0, format="%.1f",
                                   help="Diseño KTI: 590 °F limpio, 734 °F sucio.")
        hc_T_HP = st.number_input("Temperatura del vapor HP medida [°F]", min_value=400.0,
                                  max_value=1100.0, value=932.0, step=1.0, format="%.1f")
        hc_purga = st.number_input("Purga del tambor [% del BFW]", min_value=0.0, max_value=20.0,
                                   value=100.0 * vapor.PURGA_DISENO, step=0.5, format="%.1f") / 100.0

    with st.expander("Quemadores en servicio (límites de energía y flux)"):
        n_q_ext = st.number_input(f"Quemadores externos en servicio (de {limites.N_EXTERNAS})", min_value=0,
                                  max_value=limites.N_EXTERNAS, value=limites.N_EXTERNAS, step=1,
                                  help="John Zink PMS-3F de las 4 columnas externas de cada pared: normal 0,694, "
                                       "máximo 0,867 MMBtu/h PCS por quemador.")
        n_q_cen = st.number_input(f"Quemadores centrales en servicio (de {limites.N_CENTRALES})", min_value=0,
                                  max_value=limites.N_CENTRALES, value=limites.N_CENTRALES, step=1,
                                  help="3 columnas centrales de cada pared: normal 0,556, máximo 0,694 MMBtu/h PCS.")
        st.caption("Con ellos la app compara la energía que pide la COT con la capacidad de los quemadores "
                   "y calcula la presión de cabezal necesaria.")

    correr = st.button("▶ Ejecutar modelo", use_container_width=True)

    st.header("Ciclo de corrida")
    st.caption(
        "Mantiene la COT o la conversión y la presión de salida, acumula coque "
        "y detiene la corrida al llegar a 1925 °F de piel o +5 psi en la entrada. "
        "Usa la carga, vapor, temperatura de entrada y composición de arriba."
    )
    politica = st.radio(
        "Política de operación",
        ["COT constante", "Conversión constante"],
        help="COT constante: la energía de combustión sostiene la COT y la conversión baja con el coque. "
             "Conversión constante: la energía de combustión se ajusta para sostener la conversión de etano "
             "y la COT resulta (Plehiers, Reyniers y Froment, 1990).")
    conv_constante = politica == "Conversión constante"
    st.caption(f"COT {COT_F:.1f} °F y presión de salida {Pout_psig:.2f} psig: las de arriba"
               + (" (la COT solo para el día 0)." if conv_constante else "."))
    conv_obj = None
    if conv_constante:
        usar_conv_dia0 = st.checkbox("Usar la conversión del día 0 con esa COT", value=True,
                                     help="Si se desmarca, se fija la conversión objetivo a mano.")
        if not usar_conv_dia0:
            conv_obj = st.number_input("Conversión de etano objetivo [%]", min_value=20.0, max_value=80.0,
                                       value=60.0, step=0.5, format="%.1f")
    paso_dias = st.number_input("Paso de tiempo [días]", min_value=1.0, max_value=15.0,
                                value=3.0, step=1.0, format="%.0f")
    dias_max = st.number_input("Días máximos a simular", min_value=10.0, max_value=365.0,
                               value=150.0, step=10.0, format="%.0f")

    with st.expander("Reciclo de etano y gas combustible"):
        modo_carga = st.radio(
            "Carga al horno durante la corrida",
            ["Carga combinada fija (la del DCS)", "Carga fresca fija (el reciclo crece si baja la conversión)"],
            help="Combinada fija: el flujo al horno (fresco + reciclo) es el de arriba. "
                 "Fresca fija: la carga combinada se ajusta = fresca / (1 − r(1 − X)).")
        etano_fresco_horno = st.number_input(
            "Etano fresco por horno [lb/h] (solo modo carga fresca)", min_value=100.0, max_value=200000.0,
            value=9600.0, step=100.0, format="%.0f",
            disabled=modo_carga.startswith("Carga combinada"))
        recuperacion = st.number_input(
            "Etano no convertido que vuelve al horno [%]", min_value=0.0, max_value=100.0, value=100.0,
            step=0.5, format="%.1f", help="El resto se pierde en gas combustible o en el producto.") / 100.0
        base_O2 = st.radio("Base del O2 medido en el flue gas", ["húmeda", "seca"], horizontal=True)
        O2_real = st.number_input("O2 medido en el flue gas [% mol]", min_value=0.2, max_value=10.0,
                                  value=float(gc.PARAMETROS_DEFECTO["O2_humos_pct"]), step=0.1, format="%.2f")
        O2_opt = st.number_input("O2 óptimo para la línea base [% mol]", min_value=0.2, max_value=10.0,
                                 value=float(gc.PARAMETROS_DEFECTO["O2_optimo_pct"]), step=0.1, format="%.2f")
        T_puente = st.number_input("Temperatura del flue gas al tope de la cámara (bridgewall) [°F]", min_value=1400.0,
                                   max_value=2600.0, value=gc.T_PUENTE_DISENO_F, step=10.0, format="%.0f",
                                   help="Diseño KTI 2080 °F. Al acoplar la zona radiante saldrá del modelo.")
        T_aire = st.number_input("Temperatura del aire de combustión [°F]", min_value=0.0, max_value=800.0,
                                 value=float(gc.PARAMETROS_DEFECTO["T_aire_F"]), step=5.0, format="%.0f")
        perdida = st.number_input("Pérdida de calor por paredes de la cámara [% de la energía liberada]", min_value=0.0, max_value=10.0,
                                  value=100.0 * gc.PERDIDA_PAREDES_DEFECTO, step=0.5, format="%.1f",
                                  help="Calor que se escapa a través del refractario de la cámara radiante, como "
                                       "porcentaje de la energía liberada por el gas combustible (base PCI = poder "
                                       "calorífico inferior, LHV). Valor típico 1-2 %.") / 100.0
        e_sep = st.number_input("Energía de separación del reciclo [MMBtu/t de etano reciclado]",
                                min_value=0.0, max_value=50.0, value=0.0, step=0.5, format="%.2f",
                                help="Torres y refrigeración por etano reciclado extra. 0 = no se contabiliza.")
        st.caption("Gas combustible [% mol] (diseño KTI por defecto)")
        gas_comp = {}
        for clave in ["CH4", "H2", "C2H6", "C2H4", "C3H8", "C3H6", "C4H10", "CO", "H2S", "CO2", "N2", "O2"]:
            gas_comp[clave] = st.number_input(f"{clave} en el gas [% mol]", min_value=0.0, max_value=100.0,
                                              value=float(gc.GAS_DISENO_KTI.get(clave, 0.0)), step=0.1,
                                              format="%.2f", key=f"gas_{clave}")

    with st.expander("Precios de carga, productos y gas"):
        precios_ini = eco.cargar_precios()
        st.caption("Valores de EJEMPLO genéricos" if precios_ini["origen"] == "ejemplo"
                   else "Valores tomados de precios_locales.json (archivo local, no se publica)")
        moneda = st.text_input("Moneda", value=precios_ini["moneda"])
        precio_gas = st.number_input(f"Gas combustible [{moneda}/MMBtu, base PCI (poder calorífico inferior)]", min_value=0.0, max_value=1e7,
                                     value=float(precios_ini["gas_por_MMBtu"]), step=0.25, format="%.2f")
        precios_t = {}
        for prod in ["Etano", "Etileno", "Propileno", "Butadieno", "Propano"]:
            precios_t[prod] = st.number_input(f"{prod} [{moneda}/t]", min_value=0.0, max_value=1e9,
                                              value=float(precios_ini["por_tonelada"][prod]), step=10.0,
                                              format="%.2f", key=f"precio_{prod}")
        for prod, regla in [("Acetileno", "como etileno"), ("Hidrogeno", "como combustible"),
                            ("Metano", "como combustible")]:
            propio = precios_ini["por_tonelada"].get(prod)
            usar = st.checkbox(f"{prod}: precio propio (si no, se valora {regla})", value=propio is not None,
                               key=f"usar_precio_{prod}")
            precios_t[prod] = (st.number_input(f"{prod} [{moneda}/t]", min_value=0.0, max_value=1e9,
                                               value=float(propio or 0.0), step=10.0, format="%.2f",
                                               key=f"precio_{prod}") if usar else None)
        precios = {"moneda": moneda, "gas_por_MMBtu": precio_gas, "por_tonelada": precios_t}

    correr_ciclo = st.button("▶ Simular ciclo hasta decoking", use_container_width=True)

if correr:
    entradas_usuario = {
        "Tin_F": Tin_F,
        "Pin_psi": Pin_psi,
        "FeH_lb_h": FeH_lb_h,
        "FeV_lb_h": FeV_lb_h,
        "dias_operacion": 0.0 if por_COT else dias_operacion,
        "qz_BTU_h_ft2": qz_BTU_h_ft2,
        "rugosidad_mm": rugosidad_mm,
        "dmds_ppm": dmds_ppm,
        "dmds_ppm_referencia": dmds_ref if usar_ref else None,
        "azufrados_carga_ppmmol": azufrados_carga,
        "composicion_carga": {k: v / 100.0 for k, v in composicion_pct.items()},
    }

    try:
        with st.spinner("Corriendo modelo..."):
            if por_COT:
                qz_w, Pin_pa, sol_c, c, e = ciclo.resolver_condiciones_objetivo(
                    entradas_usuario, None, motor_reactor.F_to_K(COT_F), psi_to_Pa(Pout_psia),
                    motor_reactor.qz_btu_h_ft2_to_w_m2(qz_BTU_h_ft2), psi_to_Pa(Pin_psi))
                df = motor_reactor.construir_resultados(sol_c.t, sol_c.y, e, c)
                entradas_usuario["qz_BTU_h_ft2"] = qz_w / motor_reactor.qz_btu_h_ft2_to_w_m2(1.0)
                entradas_usuario["Pin_psi"] = Pa_to_psi(Pin_pa)
            else:
                df, e, c = resolver_reactor_core(entradas_usuario)
            balance_df = construir_balance_masa_extremos(df)
            excel_bytes = exportar_excel_bytes(df, balance_df, entradas_usuario)

        st.success("Modelo ejecutado correctamente.")
        if por_COT:
            st.caption(f"Modo COT: flux medio calculado {entradas_usuario['qz_BTU_h_ft2']:,.0f} BTU/h·ft² y "
                       f"presión de entrada {entradas_usuario['Pin_psi'] - P_ATM_PSI:.2f} psig para COT {COT_F:.1f} °F "
                       f"y salida {Pout_psig:.2f} psig.")

        st.subheader("Resumen final")
        c1, c2, c3 = st.columns(3)
        c1.metric("Conversión final etano [%]", f"{df['Conversion_etano_pct'].iloc[-1]:.2f}")
        c2.metric("Temperatura final proceso [°F]", f"{df['T_F'].iloc[-1]:.2f}")
        c3.metric("Temperatura final piel [°F]", f"{df['Tp_F'].iloc[-1]:.2f}")

        c4, c5, c6 = st.columns(3)
        c4.metric("Presión de salida [psig]", f"{df['P_psi'].iloc[-1] - P_ATM_PSI:.2f}")
        c5.metric("H₂ a la salida del horno [lb/h]", f"{n_serp * df['Hidrogeno_lb_h'].iloc[-1]:,.1f}",
                  help=f"{df['Hidrogeno_lb_h'].iloc[-1]:,.2f} lb/h por serpentín × {n_serp}")
        c6.metric("Etileno a la salida del horno [lb/h]", f"{n_serp * df['Etileno_lb_h'].iloc[-1]:,.0f}",
                  help=f"{df['Etileno_lb_h'].iloc[-1]:,.1f} lb/h por serpentín × {n_serp}")

        st.subheader("Azufrados en el efluente (estimación provisional)")
        res_s = azufre.resumen_desde_modelo(df, e, entradas_usuario)
        st.dataframe(azufre.tabla_azufre(res_s, n_serpentines=n_serp), use_container_width=True)
        st.caption("Las concentraciones (ppm) no dependen del número de serpentines u hornos si todos reciben la misma dosis por unidad de carga; los flujos (g/h) sí.")
        cs1, cs2, cs3 = st.columns(3)
        cs1.metric("Azufre que entra por horno [g/h]", f"{n_serp * res_s['S_total_entrada_g_h']:.0f}",
                   help=f"{res_s['S_total_entrada_g_h']:.1f} g/h por serpentín × {n_serp} serpentines")
        cs2.metric("Factor de coque por DMDS", f"{res_s['factor_coque']:.2f}")
        cs3.metric("CO estimado [ppm mol]", f"{res_s['CO_estimado_ppmmol']:.0f}")
        st.caption("Fracciones de conversión y curvas de DMDS de literatura (ver AZUFRADOS.md). "
                   "Reemplazar con cromatografías de planta.")

        st.subheader("DMDS y azufrados a lo largo del serpentín (provisional)")
        try:
            perf_s, info_s = azufre.perfiles_azufre(df, e, entradas_usuario)
            st.pyplot(azufre.fig_perfiles_azufre(perf_s, info_s), clear_figure=True)
            if info_s["z_DMDS_99pct_m"] is not None:
                st.caption(f"El DMDS se descompone al 99 % en los primeros {info_s['z_DMDS_99pct_m']:.1f} m "
                           f"(~{info_s['T_DMDS_99pct_K'] - 273.15:.0f} °C). Esquema global de dos pasos: "
                           "DMDS → CH3SH (cinética medida UGent) y CH3SH → H2S y menores (ajustado a planta 2022). "
                           "Ver AZUFRADOS.md.")
        except Exception as ex_s:
            st.info(f"No se pudieron calcular los perfiles de azufrados: {ex_s}")

        st.subheader("Dosificación de DMDS: real vs óptima y segura (provisional)")
        opt = azufre.dosis_optima_desde_modelo(df, e, entradas_usuario, criterios_dosis)
        carga_horno_kg_h = FeH_horno_lb_h * 0.45359237
        rec = opt["dosis_recomendada_ppm"]
        cd1, cd2, cd3 = st.columns(3)
        cd1.metric("Dosis real [L/h por horno]", f"{dmds_L_h:.2f}",
                   help=f"{dmds_ppm:.1f} ppm masa; {dmds_kg_h:.2f} kg/h por horno")
        if rec is not None:
            rec_L_h = azufre.dmds_ppm_a_kg_h(rec, carga_horno_kg_h) / densidad_dmds
            cd2.metric("Dosis recomendada [L/h por horno]", f"{rec_L_h:.2f}", delta=f"{rec_L_h - dmds_L_h:+.2f}",
                       delta_color="off",
                       help=f"{rec:.1f} ppm masa; {azufre.dmds_ppm_a_kg_h(rec, carga_horno_kg_h):.2f} kg/h por horno")
            L_min = azufre.dmds_ppm_a_kg_h(opt['dosis_min_ppm'], carga_horno_kg_h) / densidad_dmds
            L_max = azufre.dmds_ppm_a_kg_h(opt['dosis_max_ppm'], carga_horno_kg_h) / densidad_dmds
            cd3.metric("Ventana segura [L/h por horno]", f"{L_min:.2f} – {L_max:.2f}",
                       help=f"{opt['dosis_min_ppm']:.0f} – {opt['dosis_max_ppm']:.0f} ppm masa")
            st.caption(f"Límite superior fijado por: {opt['restriccion_max']}. "
                       f"Dosis real {'dentro' if opt['real_dentro_ventana'] else 'FUERA'} de la ventana. "
                       f"Factor de coque de la recomendada frente a la real: "
                       f"{opt.get('factor_coque_recomendada_vs_real', 1.0):.2f} (curva de literatura, acotada 0.5-2).")
            import pandas as pd
            filas = []
            for nombre, clave in [("Real, carga promedio", "en_real_carga_promedio"),
                                  ("Recomendada, carga baja", "en_recomendada_carga_baja"),
                                  ("Recomendada, carga alta", "en_recomendada_carga_alta")]:
                ev = opt[clave]
                filas.append({"Caso": nombre, "S activo [ppm masa]": ev["S_activo_ppmw"],
                              "H2S efluente [ppm masa]": ev["H2S_ppmw"],
                              "CS2+tiofeno entrada R-4100A [ppm masa]": ev["CS2_tiofeno_R4100A_ppmw"],
                              "CO entrada R-4100A [ppm mol]": ev["CO_ppmmol"]})
            st.dataframe(pd.DataFrame(filas), use_container_width=True)
        else:
            cd2.metric("Dosis recomendada [L/h por horno]", "sin ventana")
        for aviso in opt["avisos"]:
            st.warning(aviso)

        st.subheader("Balance de masa en extremos")
        st.dataframe(balance_df, use_container_width=True)

        st.subheader("Informe completo de la operación del horno")
        try:
            comb_kw = dict(gas_combustible=gas_comp, O2_humos_pct=O2_real,
                           base_O2="seca" if base_O2 == "seca" else "humeda",
                           T_puente_F=T_puente, T_aire_F=T_aire, perdida_paredes=perdida)
            conv_vapor = None
            if incluir_horno:
                if n_serp != horno.SERPENTINES:
                    st.warning(f"El horno completo usa la geometría KTI de {horno.SERPENTINES} serpentines; "
                               f"con {n_serp} serpentines por horno sus resultados no son comparables.")
                with st.spinner("Simulando el horno completo (radiante + convectiva)..."):
                    ea = gc.combustion(gas_combustible=gas_comp, O2_humos_pct=O2_real,
                                       base_O2="seca" if base_O2 == "seca" else "humeda")["exceso_aire"]
                    r_h = horno.simular_horno(
                        dict(entradas_usuario), COT_F=COT_F, T_etano_F=hc_T_etano, T_vapor_dil_F=hc_T_dil,
                        m_BFW_lb_h=hc_BFW, T_BFW_F=hc_T_BFW, m_HPSS_lb_h=hc_vapor, P_tambor_psig=hc_P_tambor,
                        exceso_aire=ea, gas_combustible=gas_comp, T_crossover_F=Tin_F, verbose=False,
                        kw_firebox=dict(rayos_sup=6000, rayos_gas=40000, Pout_Pa=psi_to_Pa(Pout_psia)))
                    tab_b, res_b = vapor.eficiencia_bancos(r_h)
                    bal_v = vapor.balance_vapor(r_h, hc_T_TLE, m_vapor_medido_lb_h=hc_vapor,
                                                m_BFW_medido_lb_h=hc_BFW, T_vapor_HP_medido_F=hc_T_HP,
                                                purga_frac=hc_purga, n_serp=horno.SERPENTINES)
                conv_vapor = dict(bancos=tab_b, resumen=res_b, vapor=bal_v["tabla"],
                                  T_crossover_F=r_h["T_crossover_F"])
                st.markdown("**Convectiva: recuperación de calor por banco**")
                st.dataframe(tab_b.round(1), use_container_width=True, hide_index=True)
                st.dataframe(res_b.round(1), use_container_width=True, hide_index=True)
                st.markdown("**Balance de vapor HP**")
                cv1, cv2, cv3 = st.columns(3)
                cv1.metric("Vapor HP teórico [lb/h]", f"{bal_v['vapor_teorico_lb_h']:,.0f}")
                cv2.metric("Vapor medido / teórico [%]", f"{bal_v.get('vapor_medido_vs_teorico_pct', float('nan')):.0f}")
                cv3.metric("BFW − vapor medidos [% del BFW]", f"{bal_v.get('cierre_masa_pct', float('nan')):+.1f}")
                st.dataframe(bal_v["tabla"].round(1), use_container_width=True, hide_index=True)
                cierre = bal_v.get("cierre_masa_pct")
                if cierre is not None and (cierre < -10.0 or cierre > 25.0):
                    st.error(f"El balance del tambor no es físico: sale {hc_vapor:,.0f} lb/h de vapor y entra "
                             f"{hc_BFW:,.0f} lb/h de BFW (BFW − vapor = {cierre:+.0f} % del BFW). En estado estable "
                             "el vapor no puede superar al BFW. Revisar los dos valores ingresados (unidades, un "
                             "dígito de más o de menos) y los medidores.")
                elif cierre is not None and cierre < 0.0:
                    st.warning(f"BFW − vapor = {cierre:+.1f} % del BFW: sale más vapor del que entra de agua. "
                               "Solo es posible si el nivel del tambor está bajando; si no, revisar los medidores.")
                st.caption("BFW − vapor debe ser igual a la purga (≈ 3 % en diseño). Si es negativo, sale más "
                           "vapor del que entra de agua: imposible en estado estable, salvo que el nivel del "
                           "tambor esté bajando; revisar los medidores de BFW y de vapor.")
            inf_bytes, inf = informe.informe_operacion_excel(
                df, e, c, entradas_usuario, n_serpentines=n_serp, combustion_kw=comb_kw,
                azufre_tabla=azufre.tabla_azufre(res_s, n_serpentines=n_serp), dosis=opt,
                dmds_L_h=dmds_L_h, densidad_dmds=densidad_dmds, convectiva_vapor=conv_vapor)
            ci1, ci2, ci3 = st.columns(3)
            dp_tot = inf["caida_presion_resumen"].loc[0, "psi"]
            ci1.metric("Caída de presión del serpentín [psi]", f"{dp_tot:.2f}")
            if inf["camara"] is not None:
                ci2.metric("Energía liberada requerida [MMBtu/h, PCI]", f"{inf['camara'].loc[2, 'Valor']:.1f}")
                ci3.metric("Gas combustible estimado [lb/h]", f"{inf['camara'].loc[5, 'Valor']:,.0f}")
            cierre_e = inf["balance_energia"].iloc[-1]["% del calor absorbido"]
            st.caption(f"Cierre del balance de energía del serpentín: {cierre_e:+.2f} % del calor absorbido. "
                       "La energía liberada usa el O2, el gas combustible y la temperatura del flue gas de la sección "
                       "'Reciclo de etano y gas combustible'.")
            # Límites: flux de diseño y capacidad de los quemadores en servicio
            if conv_vapor is not None:
                energia_req = r_h["Q_fuego_W"] * 3.412141633e-6
                fuente_e = "horno completo (firebox)"
            elif inf["camara"] is not None:
                energia_req = float(inf["camara"].loc[2, "Valor"])
                fuente_e = "balance de la cámara con la temperatura del flue gas dada"
            else:
                energia_req = None
            if energia_req is not None:
                st.subheader("Límites de flux y de quemadores")
                tab_lim, alertas = limites.evaluar(
                    entradas_usuario["qz_BTU_h_ft2"], c.get("qz_perfil"), e["d"], e["de"], e["L"], energia_req,
                    n_ext=int(n_q_ext), n_cen=int(n_q_cen), gas_combustible=gas_comp)
                cl1, cl2, cl3 = st.columns(3)
                cl1.metric("Flux medio externo [BTU/h·ft²]", f"{tab_lim.loc[1, 'Modelo']:,.0f}",
                           help=f"Diseño KTI {limites.FLUX_DISENO_PROM_EXT:,.0f}")
                cl2.metric("Energía requerida / máximo quemadores [%]", f"{tab_lim.loc[3, '% del límite']:.0f}")
                cl3.metric("Presión de cabezal requerida [psig]", f"{tab_lim.loc[6, 'Modelo']:.1f}",
                           help=f"Máximo de la curva {limites.P_CABEZAL_MAX_PSIG} psig")
                for nivel, texto in alertas:
                    {"error": st.error, "warning": st.warning}.get(nivel, st.info)(texto)
                if not any(n in ("error", "warning") for n, _ in alertas):
                    st.success("La COT pedida es alcanzable: flux y quemadores dentro de los límites de diseño.")
                st.dataframe(tab_lim.round(1), use_container_width=True, hide_index=True)
                st.caption(f"Energía requerida tomada del {fuente_e}. El qz del modelo es sobre la superficie "
                           "interna; la hoja KTI da el flux sobre la externa (se convierte con d_int/d_ext).")
            st.download_button(
                label="⬇ Descargar informe completo de la operación (Excel)",
                data=inf_bytes,
                file_name="Informe_Operacion_Horno.xlsx",
                mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
                use_container_width=True
            )
        except Exception as ex_inf:
            st.warning(f"No se pudo armar el informe completo: {ex_inf}")

        st.download_button(
            label="⬇ Descargar perfiles en Excel",
            data=excel_bytes,
            file_name="Perfiles_Pirolisis_Etano.xlsx",
            mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
            use_container_width=True
        )

        st.subheader("Gráficas")
        col1, col2 = st.columns(2)
        with col1:
            st.pyplot(fig_etano_etileno(df), clear_figure=True)
            st.pyplot(fig_temperaturas(df), clear_figure=True)
            st.pyplot(fig_coque(df), clear_figure=True)
        with col2:
            st.pyplot(fig_h2_propano(df), clear_figure=True)
            st.pyplot(fig_presion(df), clear_figure=True)
            st.pyplot(fig_conversion(df), clear_figure=True)

        
    except Exception as ex:
        st.error(f"Ocurrió un error al ejecutar el modelo: {ex}")

elif correr_ciclo:
    entradas_ciclo = {
        "Tin_F": Tin_F,
        "Pin_psi": Pin_psi,
        "FeH_lb_h": FeH_lb_h,
        "FeV_lb_h": FeV_lb_h,
        "dias_operacion": 0.0,
        "qz_BTU_h_ft2": qz_BTU_h_ft2,
        "rugosidad_mm": rugosidad_mm,
        "dmds_ppm": dmds_ppm,
        "dmds_ppm_referencia": dmds_ref if usar_ref else None,
        "azufrados_carga_ppmmol": azufrados_carga,
        "composicion_carga": {k: v / 100.0 for k, v in composicion_pct.items()},
    }
    try:
        barra = st.progress(0.0, text="Simulando el ciclo de corrida: calculando el día 0...")

        def _avance(dia, dias_tope, fila):
            piel_F = fila["Tpiel_max_K"] * 9.0 / 5.0 - 459.67
            barra.progress(min(dia / dias_tope, 1.0),
                           text=f"Simulando el ciclo de corrida: día {dia:.0f} listo "
                                f"(piel máx. {piel_F:,.0f} °F, se detiene en "
                                f"{motor_reactor.T_PIEL_MAX_K * 9.0 / 5.0 - 459.67:,.0f} °F)")

        with st.spinner("Simulando el ciclo de corrida (suele tardar 1-3 minutos)..."):
            tabla, resumen = simular_ciclo(
                entradas_ciclo,
                COT_F=COT_F,
                Pout_Pa=psi_to_Pa(Pout_psia),
                paso_dias=paso_dias,
                dias_max=dias_max,
                etano_fresco_lb_h=(None if modo_carga.startswith("Carga combinada")
                                   else etano_fresco_horno / n_serp),
                recuperacion_reciclo=recuperacion,
                politica="conversion" if conv_constante else "COT",
                conversion_obj_pct=conv_obj,
                progreso=_avance,
            )
            barra.empty()
            param_gas = {
                "gas_combustible": gas_comp, "O2_humos_pct": O2_real, "O2_optimo_pct": O2_opt,
                "base_O2": "seca" if base_O2 == "seca" else "humeda", "T_puente_F": T_puente,
                "T_aire_F": T_aire, "perdida_paredes": perdida, "precio_gas_por_MMBtu": precio_gas,
                "serpentines_por_horno": n_serp, "recuperacion_reciclo": recuperacion,
                "energia_separacion_MMBtu_t_reciclo": e_sep,
            }
            tabla, res_gas = gc.costo_ciclo(tabla, param_gas, dia_fin=resumen["dia_fin_corrida"])
            tabla, res_eco = eco.margen_ciclo(tabla, precios, n_serp, dia_fin=resumen["dia_fin_corrida"])

        st.subheader("Resultado del ciclo")
        c1, c2, c3 = st.columns(3)
        dia_fin = resumen["dia_fin_corrida"]
        if resumen.get("sin_solucion"):
            c1.metric("Último día con solución", f"{tabla['Dia'].iloc[-1]:.0f}")
            st.warning("El ciclo se detuvo antes del decoking: " + resumen["sin_solucion"])
        else:
            c1.metric("Fin de corrida [días]", f"{dia_fin:.0f}" if dia_fin is not None else f"> {dias_max:.0f}")
        c2.metric("Criterio", resumen["criterio"])
        c3.metric("Presión de entrada inicial [psig]", f"{Pa_to_psi(resumen['Pin_inicio_Pa']) - P_ATM_PSI:.1f}")
        if resumen["politica"] == "conversion":
            st.caption(f"Conversión de etano fija en {resumen['conversion_obj_pct']:.2f} %; "
                       f"COT {resumen['COT_inicio_K'] * 9 / 5 - 459.67:.1f} → "
                       f"{resumen['COT_fin_K'] * 9 / 5 - 459.67:.1f} °F.")

        c4, c5, c6 = st.columns(3)
        c4.metric("COT inicio → fin [°F]" if resumen["politica"] == "conversion" else "Conversión inicio → fin [%]",
                  f"{tabla['COT_K'].iloc[0] * 9 / 5 - 459.67:.1f} → {tabla['COT_K'].iloc[-1] * 9 / 5 - 459.67:.1f}"
                  if resumen["politica"] == "conversion" else
                  f"{tabla['Conversion_pct'].iloc[0]:.1f} → {tabla['Conversion_pct'].iloc[-1]:.1f}")
        c5.metric("Etileno del horno inicio → fin [lb/h]",
                  f"{n_serp * tabla['Etileno_lb_h'].iloc[0]:,.0f} → {n_serp * tabla['Etileno_lb_h'].iloc[-1]:,.0f}",
                  help="Salida bruta del horno (serpentín × número de serpentines).")
        c6.metric("Coque máximo al final [mm]", f"{tabla['Espesor_max_mm'].iloc[-1]:.1f}")

        col1, col2 = st.columns(2)
        with col1:
            fig, ax = plt.subplots(figsize=(8, 5))
            ax.plot(tabla["Dia"], tabla["Tpiel_max_K"] * 9 / 5 - 459.67, marker="o", label="Piel máxima")
            ax.axhline(1925.0, linestyle="--", color="gray", label="Límite 1925 °F")
            ax.set_title("Temperatura de piel máxima", fontweight="bold")
            ax.set_xlabel("Días de corrida")
            ax.set_ylabel("°F")
            ax.grid(True, alpha=0.25)
            ax.legend()
            st.pyplot(fig, clear_figure=True)
        with col2:
            fig, ax = plt.subplots(figsize=(8, 5))
            ax.plot(tabla["Dia"], tabla["Delta_Pin_psi"], marker="o", label="Aumento de presión de entrada")
            ax.axhline(5.0, linestyle="--", color="gray", label="Límite +5 psi")
            ax.set_title("Aumento de la presión de entrada", fontweight="bold")
            ax.set_xlabel("Días de corrida")
            ax.set_ylabel("psi")
            ax.grid(True, alpha=0.25)
            ax.legend()
            st.pyplot(fig, clear_figure=True)

        col3, col4 = st.columns(2)
        with col3:
            fig, ax = plt.subplots(figsize=(8, 5))
            ax.plot(tabla["Dia"], tabla["COT_K"] * 9 / 5 - 459.67, marker="o", label="COT")
            ax.set_title("Temperatura de salida (COT)", fontweight="bold")
            ax.set_xlabel("Días de corrida")
            ax.set_ylabel("°F")
            ax.grid(True, alpha=0.25)
            st.pyplot(fig, clear_figure=True)
        with col4:
            fig, ax = plt.subplots(figsize=(8, 5))
            ax.plot(tabla["Dia"], tabla["Conversion_pct"], marker="o", label="Conversión de etano")
            ax.plot(tabla["Dia"], tabla["Selectividad_C2H4_pct"], marker="s", label="Selectividad a etileno")
            ax.set_title("Conversión y selectividad", fontweight="bold")
            ax.set_xlabel("Días de corrida")
            ax.set_ylabel("%")
            ax.grid(True, alpha=0.25)
            ax.legend()
            st.pyplot(fig, clear_figure=True)

        st.subheader("Reciclo de etano (por horno)")
        r1, r2, r3, r4 = st.columns(4)
        r1.metric("Carga combinada / fresca", f"{tabla['Etano_entrada_lb_h'].iloc[0] / tabla['Etano_fresco_lb_h'].iloc[0]:.2f}"
                  f" → {tabla['Etano_entrada_lb_h'].iloc[-1] / tabla['Etano_fresco_lb_h'].iloc[-1]:.2f}")
        r2.metric("Pasos promedio por molécula", f"{tabla['Pasos_promedio'].iloc[0]:.2f} → {tabla['Pasos_promedio'].iloc[-1]:.2f}")
        r3.metric("Pasos para convertir el 99,9 %", f"{tabla['Pasos_99_9_pct'].iloc[0]:.1f} → {tabla['Pasos_99_9_pct'].iloc[-1]:.1f}")
        r4.metric("Etileno neto [t/d]", f"{tabla['Etileno_neto_t_d'].iloc[0]:.1f} → {tabla['Etileno_neto_t_d'].iloc[-1]:.1f}")
        st.caption("Pasos promedio = 1/(1 − r(1 − X)). Los 7-16 pasos de la tesis corresponden a convertir "
                   "el 99,9-99,9999 % del etano fresco: (1 − X)ⁿ.")

        st.subheader("Gas combustible y costo (por horno)")
        g1, g2, g3, g4 = st.columns(4)
        g1.metric("Eficiencia radiante real / óptima [%]",
                  f"{res_gas['eficiencia_radiante_real_pct']:.1f} / {res_gas['eficiencia_radiante_optima_pct']:.1f}")
        g2.metric("Línea base [MMBtu/t etileno]", f"{res_gas['linea_base_MMBtu_t']:.2f}")
        g3.metric(f"Costo del gas en la corrida [{moneda}]", f"{res_gas['costo_gas_total']:,.0f}")
        g4.metric(f"Sobrecosto sobre la línea base [{moneda}]", f"{res_gas['costo_exceso_total']:,.0f}")
        desglose = pd.DataFrame({
            "Causa": list(res_gas["exceso_por_causa_MMBtu"].keys()),
            "MMBtu en la corrida": list(res_gas["exceso_por_causa_MMBtu"].values()),
            f"{moneda} en la corrida": list(res_gas["exceso_por_causa_costo"].values()),
        })
        st.dataframe(desglose.round(1), use_container_width=True)
        st.caption("Línea base provisional: día 0 de la corrida (tubos limpios) con el O2 óptimo. Al acoplar "
                   "la zona radiante se reemplaza por el consumo teórico optimizado. El efecto del coque sobre "
                   "la eficiencia radiante queda en 0 hasta ese acople; hoy el coque entra por la caída de "
                   "conversión (más presión → menos conversión → más reciclo).")
        causas_cols = ["Exceso_O2_MMBtu_h", "Coque_eficiencia_MMBtu_h", "Menor_conversion_MMBtu_h",
                       "Separacion_reciclo_MMBtu_h"]
        fig, ax = plt.subplots(figsize=(10, 4.5))
        ax.stackplot(tabla["Dia"], [tabla[c].clip(lower=0) for c in causas_cols],
                     labels=["Exceso de O2", "Coque (eficiencia)", "Menor conversión / más reciclo",
                             "Separación del reciclo"], alpha=0.8)
        ax.set_title("Gas quemado por encima de la línea base", fontweight="bold")
        ax.set_xlabel("Días de corrida")
        ax.set_ylabel("MMBtu/h (PCI) por horno")
        ax.grid(True, alpha=0.25)
        ax.legend(loc="upper left")
        st.pyplot(fig, clear_figure=True)

        st.subheader(f"Margen de la corrida (por horno, {moneda})")
        m1, m2, m3, m4 = st.columns(4)
        m1.metric("Valor de productos", f"{res_eco['valor_productos']:,.0f}")
        m2.metric("Carga fresca", f"{res_eco['costo_carga_fresca']:,.0f}")
        m3.metric("Gas combustible", f"{res_eco['costo_gas']:,.0f}")
        m4.metric("Margen", f"{res_eco['margen']:,.0f}")
        st.caption(f"Margen por día: {res_eco['margen_dia_0']:,.0f} al inicio → "
                   f"{res_eco['margen_ultimo_dia']:,.0f} al final. Productos netos (salida − entrada); "
                   "el etano no convertido vuelve por reciclo y solo se cobra el etano fresco.")

        st.dataframe(tabla, use_container_width=True)
        st.download_button(
            label="⬇ Descargar tabla del ciclo (CSV)",
            data=tabla.to_csv(index=False).encode("utf-8"),
            file_name="Ciclo_corrida.csv",
            mime="text/csv",
            use_container_width=True,
        )
    except Exception as ex:
        st.error(f"Ocurrió un error al simular el ciclo: {ex}")

else:
    st.info("Ingresa las condiciones en la barra lateral y pulsa 'Ejecutar modelo' o 'Simular ciclo hasta decoking'.")
