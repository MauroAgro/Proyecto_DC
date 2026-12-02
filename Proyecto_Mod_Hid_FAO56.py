"""
Proyecto_Mod_Hid_FAO56.py
=========================

Cálculo de la evapotranspiración del cultivo (ETc) por el método FAO-56
(Allen et al., 1998, "Crop evapotranspiration - FAO Irrigation and Drainage
Paper 56"), para UN SOLO escenario con riego al umbral UR (50 % TAW).

Este módulo es PURAMENTE computacional: no lee ni escribe archivos.
Todas las funciones reciben y devuelven estructuras en memoria (DataFrames,
diccionarios, arrays), lo que permite ejecutar el cuaderno Jupyter sin
generar archivos sueltos y luego embebe todo en un único HTML.

Metodología
-----------
1. ETo por Penman-Monteith FAO-56 (Eq. 6).
2. Coeficiente doble de cultivo: Kc = Kcb + Ke
       Kcb = coeficiente basal de cultivo (transpiración)
       Ke  = coeficiente de evaporación del suelo
3. ETc en condiciones no estándar con coeficiente de estrés hídrico Ks:
       ETc_estándar    = (Kcb + Ke) · ETo          (sin limitación hídrica)
       ETc_no_estándar = (Ks · Kcb + Ke) · ETo     (con estrés hídrico)
4. Riego por reposición a capacidad de campo (FC) cuando la depleción de la
   zona radicular (Dr) alcanza el umbral UR (50 % de TAW).
5. Balance hídrico diario simplificado del suelo que actualiza:
       - De: depleción de la capa superficial (controla Ke)  [Eq. 77-79 FAO-56]
       - Dr: depleción de la zona radicular (controla Ks)    [Eq. 81-84 FAO-56]
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd


# ===========================================================================
# PARÁmetros del sitio y del cultivo/suelo
# ===========================================================================

LAT = -33.45     # latitud [grados decimales; negativo = hemisferio sur]
Z = 520.0        # altitud [msnm]
ALBEDO = 0.23    # albedo de superficie de referencia (césped FAO-56)


@dataclass
class CropSoil:
    """Parámetros del cultivo y el suelo (representativos, ajustables)."""

    # --- Fenología (días). Suma = 205, coincide con el periodo de datos ---
    L_ini: int = 25   # etapa inicial
    L_dev: int = 45   # desarrollo
    L_mid: int = 90   # estación media
    L_end: int = 45   # final de estación

    # --- Coeficiente basal de cultivo Kcb (doble Kc, aprox. Tabla 17 FAO-56) ---
    Kcb_ini: float = 0.15
    Kcb_mid: float = 1.05
    Kcb_end: float = 0.90

    # --- Evaporación máxima del suelo con superficie mojada ---
    Ke_max: float = 0.12

    # --- Suelo ---
    Zr: float = 0.80        # profundidad zona radicular [m]
    th_FC: float = 0.28     # humedad capacidad de campo [m3/m3]
    th_WP: float = 0.13     # punto de marchitez permanente [m3/m3]
    th_01: float = 0.10     # humedad a -0.1 bar (para TEW) [m3/m3]
    Ze: float = 0.15        # profundidad capa evaporable [m]
    p_tab: float = 0.30     # fracción de TAW antes de estrés (Tabla 22)

    # --- Condiciones iniciales (día 0) ---
    UR: float = 0.50   # umbral de riego [fraccion de TAW]
    Dr0: float = 0.0   # depleción inicial zona radicular [mm] (0 = FC)
    De0: float = 0.0   # depleción inicial capa superficial [mm]


# ===========================================================================
# FUNCIONES FÍSICAS FAO-56 (Penman-Monteith)
# ===========================================================================

def es_sat(T: float) -> float:
    """Presión de vapor de saturación es(T) [kPa] (Eq. 11 FAO-56)."""
    return 0.6108 * np.exp(17.27 * T / (T + 237.3))


def slope_vp(T: float) -> float:
    """Pendiente de la curva de presiones de vapor Δ [kPa/°C] (Eq. 13)."""
    es = es_sat(T)
    return 4098 * es / (T + 237.3) ** 2


def atmospheric_pressure(z: float) -> float:
    """Presión atmosférica P [kPa] a altitud z [m] (Eq. 7)."""
    return 101.3 * ((293.0 - 0.0065 * z) / 293.0) ** 5.26


def psychrometric_constant(P: float) -> float:
    """Constante psicrométrica γ [kPa/°C] (Eq. 8)."""
    return 0.665e-3 * P


def extraterrestrial_radiation(doy: float, lat_deg: float) -> float:
    """
    Radiación extraterrestre Ra [MJ m-2 d-1] (Eq. 21-31 FAO-56).
    doy: día del año (1-365); lat_deg: latitud [grados].
    """
    lat = np.radians(lat_deg)
    dr = 1 + 0.033 * np.cos(2 * np.pi * doy / 365.0)          # dist. rel. Tierra-Sol
    delta = 0.409 * np.sin(2 * np.pi * doy / 365.0 - 1.39)    # declinación solar [rad]
    ws = np.arccos(-np.tan(lat) * np.tan(delta))              # ángulo horario ocaso [rad]
    Gsc = 0.0820                                              # constante solar [MJ m-2 min-1]
    Ra = (24 * 60 / np.pi) * Gsc * dr * (
        ws * np.sin(lat) * np.sin(delta)
        + np.cos(lat) * np.cos(delta) * np.sin(ws)
    )
    return float(Ra)


def compute_eto(tmin, tmax, rhmin, rhmax, rs, u2_kmh, doy, lat=LAT, z=Z):
    """
    ETo por Penman-Monteith FAO-56 [mm/día] (Eq. 6).
    u2_kmh: velocidad del viento [km/h] asumida a 2 m de altura.
    """
    T = (tmin + tmax) / 2.0
    u2 = u2_kmh / 3.6                                          # [m/s]

    Delta = slope_vp(T)                                        # [kPa/°C]
    P = atmospheric_pressure(z)                                # [kPa]
    gamma = psychrometric_constant(P)                          # [kPa/°C]

    # Presión de vapor de saturación media y real [kPa] (Eq. 11, 15, 17)
    es = (es_sat(tmax) + es_sat(tmin)) / 2.0
    ea = (es_sat(tmin) * rhmax / 100.0 +
          es_sat(tmax) * rhmin / 100.0) / 2.0
    ea = float(np.clip(ea, 0.0, es))

    # Radiación neta (G ≈ 0 para paso diario)
    Rns = (1.0 - ALBEDO) * rs                                  # [MJ m-2 d-1]
    Ra = extraterrestrial_radiation(doy, lat)                  # [MJ m-2 d-1]
    Rso = (0.75 + 2e-5 * z) * Ra                               # [Eq. 38]
    Rnl = (4.903e-9 * ((tmax + 273.16) ** 4 + (tmin + 273.16) ** 4) / 2.0
           * (0.34 - 0.14 * np.sqrt(ea))
           * (1.35 * rs / Rso - 0.35))                        # [Eq. 55]
    Rnl = float(np.clip(Rnl, 0.0, None))
    Rn = Rns - Rnl                                             # [MJ m-2 d-1]

    numer = (0.408 * Delta * (Rn - 0.0)
             + gamma * (900.0 / (T + 273.0)) * u2 * (es - ea))
    denom = Delta + gamma * (1.0 + 0.34 * u2)
    eto = numer / denom
    return float(np.clip(eto, 0.0, None))


# ===========================================================================
# COEFICIENTE BASAL Kcb POR ETAPA (doble Kc)
# ===========================================================================

def kcb_of_day(i: int, cs: CropSoil) -> float:
    """
    Coeficiente basal Kcb para el día i (contado desde la siembra, 0-based),
    variando linealmente en desarrollo y final de estación.
    """
    L1 = cs.L_ini
    L2 = L1 + cs.L_dev
    L3 = L2 + cs.L_mid
    if i < L1:
        return cs.Kcb_ini
    elif i < L2:                       # desarrollo: línea Kcb_ini -> Kcb_mid
        frac = (i - L1) / cs.L_dev
        return cs.Kcb_ini + frac * (cs.Kcb_mid - cs.Kcb_ini)
    elif i < L3:                       # estación media
        return cs.Kcb_mid
    else:                              # final: línea Kcb_mid -> Kcb_end
        frac = (i - L3) / cs.L_end
        return cs.Kcb_mid + frac * (cs.Kcb_end - cs.Kcb_mid)


# ===========================================================================
# ESCENARIO ÚNICO: simulación diaria FAO-56 (doble Kc + riego al umbral UR)
# ===========================================================================

def run_scenario(df, cs, lat=LAT, z=Z,
                 riego_umbral_frac=0.5, aplicar_riego=True):
    """
    Ejecuta la simulación día a día (doble Kc + riego al umbral de TAW).

    Parámetros
    ----------
    df : pandas.DataFrame
        Datos climáticos con columnas: fecha, doy, Tmin, Tmax, RHmin, RHmax,
        P (precipitación [mm]), Rs (radiación solar [MJ/m2/día]), u2 (viento [km/h]).
    cs : CropSoil
        Parámetros del cultivo y el suelo.
    lat, z : float
        Latitud [grados] y altitud [m].
    riego_umbral_frac : float
        Fracción de TAW que dispara el riego (0.5 = 50 % TAW).
    aplicar_riego : bool
        Si True, se aplica riego de reposición a FC al alcanzar el umbral.

    Retorna
    -------
    res : pandas.DataFrame
        Una fila por día con todas las variables simuladas y sus acumuladas.
    df_riegos : pandas.DataFrame
        Una fila por evento de riego con fecha, Dr antes, mm, m³/ha y acumulados.
    """
    n = len(df)

    # Parámetros derivados del suelo [mm]
    TAW = 1000.0 * (cs.th_FC - cs.th_WP) * cs.Zr   # agua total disponible zona raíz
    TEW = 1000.0 * (cs.th_FC - cs.th_01) * cs.Ze   # agua evaporable total capa sup.
    REW = 0.5 * TEW                                # agua evaporable fácilmente disponible
    umbral_riego = riego_umbral_frac * TAW         # umbral que dispara el riego

    # Arreglos de salida
    ETo = np.zeros(n)
    Kcb = np.zeros(n)
    Ke = np.zeros(n)
    Kc = np.zeros(n)
    Ks = np.ones(n)
    ETc_std = np.zeros(n)
    ETc_ns = np.zeros(n)
    De_arr = np.zeros(n)
    Dr_arr = np.zeros(n)
    riego_arr = np.zeros(n)

    De_prev = float(cs.De0)
    Dr_prev = float(cs.Dr0)

    for i in range(n):
        row = df.iloc[i]
        tmin = float(row["Tmin"])
        tmax = float(row["Tmax"])
        rhmin = float(row["RHmin"])
        rhmax = float(row["RHmax"])
        prec = float(row["P"])          # precipitación [mm]
        rs = float(row["Rs"])           # radiación solar [MJ/m2/día]
        u2 = float(row["u2"])           # viento [km/h]
        doy = int(row["doy"])

        # ------------------------------------------------------------------
        # RIEGO al inicio del día: reposición a capacidad de campo (FC)
        # ------------------------------------------------------------------
        riego_i = 0.0
        if aplicar_riego and Dr_prev >= umbral_riego:
            riego_i = Dr_prev           # reponer lo faltante para llegar a FC
            Dr_start = 0.0              # zona radicular a FC (Dr = 0)
            De_start = 0.0              # capa superficial mojada por el riego
        else:
            Dr_start = Dr_prev
            De_start = De_prev

        # ------------------------------------------------------------------
        # 1. ETo (Penman-Monteith FAO-56)
        # ------------------------------------------------------------------
        eto = compute_eto(tmin, tmax, rhmin, rhmax, rs, u2, doy, lat, z)
        ETo[i] = eto

        # ------------------------------------------------------------------
        # 2. Coeficiente basal Kcb y evaporación del suelo Ke
        # ------------------------------------------------------------------
        kcb = kcb_of_day(i, cs)
        Kcb[i] = kcb

        # Ke según depleción de la capa superficial al inicio del día (Eq. 77-79)
        if De_start <= REW:
            ke = cs.Ke_max                       # superficie húmeda
        elif De_start < TEW:
            ke = cs.Ke_max * (TEW - De_start) / (TEW - REW)
        else:
            ke = 0.0                             # capa superficial seca
        Ke[i] = ke

        kc = kcb + ke
        Kc[i] = kc

        # ------------------------------------------------------------------
        # 3. Coeficiente de estrés hídrico Ks (Eq. 82, sobre Dr al inicio del día)
        # ------------------------------------------------------------------
        p = cs.p_tab + 0.04 * (eto - 5.0)        # ajuste climático Eq. 84
        p = float(np.clip(p, 0.10, 0.80))
        DRc = (1.0 - p) * TAW                    # depleción crítica
        if Dr_start <= DRc:
            ks = 1.0
        else:
            ks = (TAW - Dr_start) / (p * TAW)
            ks = float(np.clip(ks, 0.0, 1.0))
        Ks[i] = ks

        # ------------------------------------------------------------------
        # 4. ETc estándar y no estándar
        # ------------------------------------------------------------------
        etc_std = (kcb + ke) * eto               # Ks = 1 (condiciones estándar)
        etc_ns = (ks * kcb + ke) * eto           # con estrés hídrico (no estándar)
        ETc_std[i] = etc_std
        ETc_ns[i] = etc_ns

        # ------------------------------------------------------------------
        # 5. Balance hídrico diario del suelo (con precipitación efectiva)
        # ------------------------------------------------------------------
        # Capa superficial: gana agua con precipitación, pierde con Ke·ETo
        espacio_surf = TEW - De_start
        w_surf = min(prec, espacio_surf)         # agua que rellena la capa superficial
        De_new = De_start - w_surf + ke * eto
        De_new = float(np.clip(De_new, 0.0, TEW))
        De_arr[i] = De_new

        # Zona radicular: pierde por transpiración real (Ks·Kcb·ETo)
        # y gana el exceso de precipitación que supera la capa superficial.
        w_to_root = max(0.0, prec - w_surf)
        Dr_new = Dr_start - w_to_root + (ks * kcb * eto)
        Dr_new = float(np.clip(Dr_new, 0.0, TAW))   # exceso = drenaje profundo (perdido)
        Dr_arr[i] = Dr_new

        riego_arr[i] = riego_i

        # Preparar siguiente día
        De_prev = De_new
        Dr_prev = Dr_new

    # ------------------------------------------------------------------
    # 6. Ensamblar DataFrame de resultados
    # ------------------------------------------------------------------
    out = pd.DataFrame({
        "fecha": df["fecha"].values,
        "doy": df["doy"].values,
        "Tmin": df["Tmin"].values,
        "Tmax": df["Tmax"].values,
        "RHmin": df["RHmin"].values,
        "RHmax": df["RHmax"].values,
        "P_mm": df["P"].values,
        "Rs": df["Rs"].values,
        "u2_ms": df["u2"].values / 3.6,
        "ETo_mm_d": ETo,
        "riego_mm": riego_arr,
        "Kcb": Kcb,
        "Ke": Ke,
        "Kc": Kc,
        "Ks": Ks,
        "ETc_estandar_mm_d": ETc_std,
        "ETc_no_estandar_mm_d": ETc_ns,
        "De_mm": De_arr,
        "Dr_mm": Dr_arr,
    })
    out["ETc_estandar_cum_mm"] = out["ETc_estandar_mm_d"].cumsum()
    out["ETc_no_estandar_cum_mm"] = out["ETc_no_estandar_mm_d"].cumsum()
    out["riego_cum_mm"] = out["riego_mm"].cumsum()

    # ------------------------------------------------------------------
    # 7. Tabla de eventos de riego
    # ------------------------------------------------------------------
    eventos = out.loc[out["riego_mm"] > 0].copy()
    if len(eventos) > 0:
        df_riegos = pd.DataFrame({
            "Fecha": eventos["fecha"].dt.strftime("%Y-%m-%d").values,
            "Día del año": eventos["doy"].values,
            "Dr antes [mm]": eventos["Dr_mm"].values,
            "Riego [mm]": eventos["riego_mm"].values,
            "Riego [m³/ha]": eventos["riego_mm"].values * 10.0,
        })
        df_riegos["Acumulado [mm]"] = df_riegos["Riego [mm]"].cumsum()
        df_riegos["Acumulado [m³/ha]"] = df_riegos["Riego [m³/ha]"].cumsum()
    else:
        df_riegos = pd.DataFrame({
            "Fecha": [], "Día del año": [], "Dr antes [mm]": [],
            "Riego [mm]": [], "Riego [m³/ha]": [],
            "Acumulado [mm]": [], "Acumulado [m³/ha]": [],
        })

    return out, df_riegos


# ===========================================================================
# RESUMEN NUMÉRICO
# ===========================================================================

def resumen_scenario(res, df_riegos, cs) -> dict:
    """
    Devuelve un diccionario con los indicadores principales del escenario.
    """
    TAW = 1000.0 * (cs.th_FC - cs.th_WP) * cs.Zr
    umbral = 0.5 * TAW
    n_estres = int((res["Ks"] < 0.95).sum())

    return {
        "fecha_ini": res["fecha"].min(),
        "fecha_fin": res["fecha"].max(),
        "n_dias": int(len(res)),
        "cc": cs.th_FC,
        "pmp": cs.th_WP,
        "TAW_mm": TAW,
        "umbral_riego_mm": umbral,
        "eto_media_mm_d": float(res["ETo_mm_d"].mean()),
        "eto_max_mm_d": float(res["ETo_mm_d"].max()),
        "etc_estandar_total_mm": float(res["ETc_estandar_cum_mm"].iloc[-1]),
        "etc_no_estandar_total_mm": float(res["ETc_no_estandar_cum_mm"].iloc[-1]),
        "riego_total_mm": float(res["riego_cum_mm"].iloc[-1]),
        "n_riegos": int((res["riego_mm"] > 0).sum()),
        "dias_estres": n_estres,
        "ks_min": float(res["Ks"].min()),
        "kc_medio": float(res["Kc"].mean()),
        "ke_medio": float(res["Ke"].mean()),
    }
