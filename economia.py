# -*- coding: utf-8 -*-
"""
Economía del ciclo de corrida: valor de productos, costo de la carga fresca y del gas.

Los precios son ENTRADAS. El repositorio es público, así que aquí solo hay valores de
EJEMPLO (genéricos, en USD). Los precios reales de planta se ingresan en la app o se
guardan en un archivo local `precios_locales.json` junto a este módulo (está en
.gitignore y no se sube). Formato del archivo (todas las claves son opcionales):

    {
      "moneda": "...",
      "gas_por_MMBtu": 0.0,
      "por_tonelada": {"Etano": ..., "Etileno": ..., "Propileno": ..., ...}
    }

Convenciones:
- Precios de carga y productos por tonelada métrica; gas combustible por MMBtu de PCI.
- Productos netos = salida − entrada del horno (por horno). El etano no convertido no es
  producto: vuelve por reciclo y el costo de carga es solo el etano FRESCO.
- Hidrógeno y metano: si no tienen precio propio se valoran como combustible
  (precio del gas × PCI), que es su destino habitual.
- Acetileno: se hidrogena a etileno en el R-4100A; por defecto vale como etileno.
"""

import json
import os

LB_POR_T = 2204.62262
# PCI [MMBtu/t] para valorar H2 y CH4 como combustible
PCI_MMBTU_T = {"Hidrogeno": 113.7, "Metano": 47.4}

# Columnas netas de la tabla del ciclo (por serpentín) → nombre del producto
COLUMNAS_PRODUCTO = {
    "Etileno": "Etileno_neto_lb_h",
    "Propileno": "Neto_Propileno_lb_h",
    "Butadieno": "Neto_Butadieno_lb_h",
    "Acetileno": "Neto_Acetileno_lb_h",
    "Propano": "Neto_Propano_lb_h",
    "Hidrogeno": "Neto_Hidrogeno_lb_h",
    "Metano": "Neto_Metano_lb_h",
}

# EJEMPLO genérico (USD/t y USD/MMBtu). No son precios de planta.
PRECIOS_EJEMPLO = {
    "moneda": "USD",
    "gas_por_MMBtu": 5.0,
    "por_tonelada": {
        "Etano": 250.0,
        "Etileno": 1000.0,
        "Propileno": 900.0,
        "Butadieno": 1100.0,
        "Acetileno": None,     # None = precio del etileno
        "Propano": 450.0,
        "Hidrogeno": None,     # None = valor como combustible
        "Metano": None,        # None = valor como combustible
    },
}

ARCHIVO_LOCAL = os.path.join(os.path.dirname(os.path.abspath(__file__)), "precios_locales.json")


def cargar_precios(ruta=ARCHIVO_LOCAL):
    """Precios de ejemplo, reemplazados por los del archivo local si existe."""
    precios = {"moneda": PRECIOS_EJEMPLO["moneda"], "gas_por_MMBtu": PRECIOS_EJEMPLO["gas_por_MMBtu"],
               "por_tonelada": dict(PRECIOS_EJEMPLO["por_tonelada"]), "origen": "ejemplo"}
    if ruta and os.path.exists(ruta):
        with open(ruta, encoding="utf-8") as f:
            loc = json.load(f)
        precios["moneda"] = loc.get("moneda", precios["moneda"])
        precios["gas_por_MMBtu"] = loc.get("gas_por_MMBtu", precios["gas_por_MMBtu"])
        if precios["moneda"] != PRECIOS_EJEMPLO["moneda"]:
            # No mezclar monedas: los ejemplos en USD no valen en otra moneda
            for k, v in precios["por_tonelada"].items():
                if v is not None:
                    precios["por_tonelada"][k] = 0.0
        precios["por_tonelada"].update(loc.get("por_tonelada", {}))
        precios["origen"] = "archivo local"
    return precios


def precio_efectivo(producto, precios):
    """Precio por tonelada, con las reglas para H2, CH4 y acetileno sin precio propio."""
    p = precios["por_tonelada"].get(producto)
    if p is not None:
        return float(p)
    if producto in PCI_MMBTU_T:
        return PCI_MMBTU_T[producto] * float(precios["gas_por_MMBtu"])
    if producto == "Acetileno":
        return float(precios["por_tonelada"]["Etileno"])
    return 0.0


def margen_ciclo(tabla, precios, serpentines_por_horno=4, dia_fin=None):
    """
    Agrega a la tabla (ya con las columnas de gas_combustible.costo_ciclo) el valor de
    productos, el costo de carga fresca y de gas, y el margen por día, por horno.
    Devuelve (tabla_nueva, resumen) con los acumulados de la corrida.
    """
    from gas_combustible import integrar_en_dias

    t = tabla.copy()
    n = serpentines_por_horno
    t_d = 24.0 * n / LB_POR_T      # lb/h por serpentín → t/d por horno

    ingresos = 0.0
    for prod, col in COLUMNAS_PRODUCTO.items():
        t[f"Valor_{prod}_d"] = t[col] * t_d * precio_efectivo(prod, precios)
        ingresos = ingresos + t[f"Valor_{prod}_d"]
    t["Valor_productos_d"] = ingresos
    t["Costo_carga_fresca_d"] = t["Etano_fresco_lb_h"] * t_d * precio_efectivo("Etano", precios)
    t["Costo_gas_d"] = t["Gas_quemado_MMBtu_h"] * 24.0 * float(precios["gas_por_MMBtu"])
    t["Margen_d"] = t["Valor_productos_d"] - t["Costo_carga_fresca_d"] - t["Costo_gas_d"]

    resumen = {
        "moneda": precios["moneda"],
        "valor_productos": integrar_en_dias(t, "Valor_productos_d", dia_fin),
        "costo_carga_fresca": integrar_en_dias(t, "Costo_carga_fresca_d", dia_fin),
        "costo_gas": integrar_en_dias(t, "Costo_gas_d", dia_fin),
        "margen": integrar_en_dias(t, "Margen_d", dia_fin),
        "margen_dia_0": float(t["Margen_d"].iloc[0]),
        "margen_ultimo_dia": float(t["Margen_d"].iloc[-1]),
    }
    return t, resumen
