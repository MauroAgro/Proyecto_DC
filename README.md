# Proyecto_DC
Proyecto final data science

# ETc del Cultivo por FAO-56 — Doble Kc y Riego al 50 % TAW

Proyecto de evapotranspiración del cultivo (ETc) desarrollado en Python, aplicando el método **FAO-56** (Allen et al., 1998) para un único escenario con riego.

## Descripción

Este proyecto calcula la evapotranspiración del cultivo usando:

- **ETo** por Penman-Monteith FAO-56 (Eq. 6).
- **Coeficiente doble**: $Kc = Kcb + Ke$ (basal + evaporación del suelo).
- **ETc en condiciones no estándar** con coeficiente de estrés hídrico $Ks$.
- **Riego**: reposición a capacidad de campo (FC) cuando la depleción de la zona radicular alcanza el **50 % de TAW**.

## Estructura del proyecto

| Archivo | Descripción |
|---|---|
| `Proyecto_ETc_FAO56_Cuaderno_Final.ipynb` | Cuaderno Jupyter principal. Ejecuta toda la simulación y genera todos los resultados. |
| `Proyecto_ETc_FAO56_Cuaderno_Final.html` | **Entregable final**. HTML único y autónomo con resumen, 4 figuras embebidas, tabla de riegos y conclusión. No descarga nada externo. |
| `Proyecto_Mod_Hid_FAO56.py` | Módulo Python con toda la lógica de simulación FAO-56 (Penman-Monteith, doble Kc, balance hídrico, riego). Todo en memoria, sin generar archivos sueltos. |
| `Datos_clima_P2.xlsx` | Datos climáticos de entrada (hoja "ETc no estándar", 15-09-2025 a 07-04-2026, 205 días). |
| `requirements.txt` | Dependencias: `numpy`, `pandas`, `matplotlib`, `openpyxl`. |
| `Versión antigua/` | Archivos de la versión previa del proyecto (HTML con descargas externas, módulo antiguo, figuras y CSVs pre-generados). |

## Datos de entrada

Se utilizaron datos climáticos de la hoja **"ETc no estándar"** de `Datos_clima_P2.xlsx`:

| Variable | Descripción |
|---|---|
| Periodo | 15-09-2025 al 07-04-2026 (205 días) |
| Tmin / Tmax | Temperatura mínima y máxima del aire [°C] |
| RHmin / RHmax | Humedad relativa mínima y máxima [%] |
| P | Precipitación [mm] |
| Rs | Radiación solar [MJ m⁻² día⁻¹] |
| u2 | Velocidad del viento a 2 m [km/h] |
| ETo | Evapotranspiración de referencia [mm/día] |

Sitio: latitud -33.45°, altitud 520 msnm.

## Metodología

### 1. ETo (Penman-Monteith FAO-56)
Se calcula la evaporación de referencia diaria a partir de temperatura, humedad, radiación solar y viento.

### 2. Coeficiente doble Kc
- **Kcb**: coeficiente basal de cultivo, varía por etapas fenológicas (inicio, desarrollo, medio, final).
- **Ke**: coeficiente de evaporación del suelo, depende de la depleción de la capa superficial ($De$) según las ecuaciones 77-79 de FAO-56.
- **Kc = Kcb + Ke**

### 3. ETc en condiciones no estándar
- **ETc estándar** = $(Kcb + Ke) \cdot ETo$ (sin estrés hídrico)
- **ETc no estándar** = $(Ks \cdot Kcb + Ke) \cdot ETo$ (con estrés hídrico)

Donde $Ks$ es el coeficiente de estrés hídrico (Eq. 82 FAO-56), calculado a partir de la depleción de la zona radicular ($Dr$).

### 4. Condición de riego
- Umbral: **50 % de TAW** (agua total disponible en la zona radicular).
- Al alcanzar el umbral, se aplica riego de reposición a capacidad de campo ($Dr \to 0$, $De \to 0$).

## Resultados principales (escenario con riego)

| Indicador | Valor |
|---|---|
| Periodo simulado | 15-09-2025 a 07-04-2026 (205 días) |
| ETo media | 3.87 mm/día (máx 6.99) |
| TAW | 120 mm (Umbral riego: 50 % = 60 mm) |
| ETc estándar total | 791.3 mm |
| ETc no estándar total | 791.3 mm |
| Riego total aplicado | 684.3 mm |
| Número de riegos | 11 eventos |
| Días con estrés hídrico (Ks < 0.95) | 0 de 205 |
| Ks mínimo | 1.000 |
| Kc medio | 0.94 (Ke medio 0.12) |

Como el riego repone el suelo al 50 % de TAW, el cultivo no sufre estrés hídrico ($Ks \approx 1$ todo el ciclo), por lo que ETc estándar ≈ ETc no estándar.


## Entregable final

El archivo `Proyecto_ETc_FAO56_Cuaderno_Final.html` es el entregable del proyecto. Es un **HTML único y autónomo** donde todos los resultados están desglosados por sección y nada se descarga por fuera.
