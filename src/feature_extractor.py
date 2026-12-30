"""
Módulo 2: feature_extractor.py
------------------------------
Limpia una curva de luz `PDCSAP_FLUX` en memoria y extrae métricas estadísticas
y morfológicas enfocadas en **eventos únicos (monotransits)** y **caídas
asimétricas (posibles exocometas o nubes de polvo)**, sin asumir periodicidad.

Enfoque anti-caja negra:
- Usa mediana y MAD (desviación absoluta mediana) en lugar de media/desvío
  clásico para limpiar outliers hacia arriba sin ser engañado por un tránsito
  profundo ni borrarlo accidentalmente.
- Suaviza con mediana móvil de ~30 min **solo** para ubicar el mínimo y los
  bordes de entrada/salida, evitando que un único punto ruidoso dispare una
  falsa alarma.
- Si el mínimo cae pegado a un borde del sector o a un hueco de telemetría,
  lo marca en `cerca_de_hueco` y deja `indice_asimetria_bajada_subida` en `NaN`
  en lugar de inventar un número.
"""

from __future__ import annotations

from typing import Any

import lightkurve as lk
import numpy as np
from scipy.signal import medfilt
from scipy.stats import iqr, kurtosis, skew

# Columnas numéricas que alimentarán a Isolation Forest en la Etapa 3
COLUMNAS_FEATURES_MODELO = [
    "std",
    "iqr",
    "skewness",
    "kurtosis",
    "profundidad_relativa",
    "duracion_horas",
    "indice_asimetria_bajada_subida",
]

# Hueco mínimo (en días) que consideramos una pausa de telemetría (~2.4 horas)
UMBRAL_HUECO_DIAS = 0.10
# Margen alrededor del mínimo para avisar proximidad a un hueco/borde (~6 horas)
MARGEN_HUECO_DIAS = 0.25
# Recorte por defecto al inicio/fin del sector y junto a huecos grandes (6 horas)
MARGEN_RECORTE_DIAS = 0.25
# Umbral calibrado sobre Sector 2-3 para vetar picos/rampas positivas en sap_bkg:
# 5 falsos positivos auditados dieron 25.0–622.6 sigma; 8 eclipses reales dieron -0.9–2.4 sigma.
MAX_SAP_BKG_Z_DEFAULT = 8.0


def recortar_bordes_y_huecos(
    tiempo: np.ndarray,
    flujo: np.ndarray,
    margen_dias: float = MARGEN_RECORTE_DIAS,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Elimina `margen_dias` (~6 h por defecto) al inicio y al final de cada
    segmento continuo (separado por huecos `dt > UMBRAL_HUECO_DIAS`).

    Esto descarta las rampas térmicas/instrumentales típicas de encendido y de
    reanudación tras las pausas de descarga de TESS (ej. `BTJD 1354.108` en S02).
    """
    if margen_dias <= 0.0 or tiempo.size < 10:
        return tiempo, flujo

    cortes = np.where(np.diff(tiempo) > UMBRAL_HUECO_DIAS)[0] + 1
    segmentos = np.split(np.arange(tiempo.size), cortes)
    conservar = np.zeros(tiempo.size, dtype=bool)

    for seg in segmentos:
        if seg.size == 0:
            continue
        t_ini = tiempo[seg[0]] + margen_dias
        t_fin = tiempo[seg[-1]] - margen_dias
        if t_fin <= t_ini:
            continue
        en_rango = (tiempo[seg] >= t_ini) & (tiempo[seg] <= t_fin)
        conservar[seg[en_rango]] = True

    return tiempo[conservar], flujo[conservar]


def limpiar_y_normalizar(
    lc: lk.LightCurve,
    sigma_superior: float = 5.0,
    recortar_bordes_dias: float = 0.0,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Convierte una `LightCurve` en arreglos `(tiempo, flujo_normalizado)` limpios:

    1. Descarta valores `NaN` o infinitos en tiempo y flujo.
    2. Ordena cronológicamente para que las diferencias temporales sean positivas.
    3. (Opcional) Recorta `recortar_bordes_dias` al inicio/fin del sector y
       junto a huecos de telemetría para evitar rampas térmicas instrumentales.
    4. Normaliza dividiendo por la **mediana** (el nivel base quieto ≈ 1.0).
    5. Recorta picos bruscos **solo hacia arriba** (rayos cósmicos / fulguraciones
       de un punto) usando sigma robusta basada en MAD (`1.4826 * MAD`),
       conservando intactas todas las caídas de brillo hacia abajo.
    """
    tiempo = np.asarray(lc.time.value, dtype=float)
    flujo = np.asarray(lc.flux.value, dtype=float)

    validos = np.isfinite(tiempo) & np.isfinite(flujo)
    tiempo = tiempo[validos]
    flujo = flujo[validos]

    if tiempo.size < 10:
        raise ValueError(f"Curva demasiado corta tras quitar NaNs ({tiempo.size} puntos).")

    orden = np.argsort(tiempo)
    tiempo = tiempo[orden]
    flujo = flujo[orden]

    if recortar_bordes_dias > 0.0:
        tiempo, flujo = recortar_bordes_y_huecos(tiempo, flujo, margen_dias=recortar_bordes_dias)
        if tiempo.size < 10:
            raise ValueError(
                f"Curva demasiado corta tras recortar bordes/huecos ({tiempo.size} puntos)."
            )

    mediana = float(np.median(flujo))
    if mediana == 0.0:
        raise ValueError("La mediana del flujo es 0; no se puede normalizar.")
    flujo_norm = flujo / mediana

    # Estimador robusto de dispersión (equivale a 1 sigma en una normal)
    mad = float(np.median(np.abs(flujo_norm - 1.0)))
    sigma_robusta = 1.4826 * mad

    if sigma_robusta > 0.0:
        techo = 1.0 + sigma_superior * sigma_robusta
        sin_picos = flujo_norm <= techo
        tiempo = tiempo[sin_picos]
        flujo_norm = flujo_norm[sin_picos]

    if tiempo.size < 10:
        raise ValueError(f"Curva demasiado corta tras limpiar picos ({tiempo.size} puntos).")

    return tiempo, flujo_norm


def calcular_estadisticas_globales(flujo: np.ndarray) -> dict[str, float]:
    """
    Calcula métricas globales de forma y dispersión sobre el flujo normalizado:
    - `std`: desviación estándar clásica (sensible a caídas profundas).
    - `iqr`: rango intercuartil (P75 - P25; mide el ruido base sin dejarse
      alterar por un tránsito aislado).
    - `skewness`: asimetría. Colas hacia abajo (tránsitos/exocometas) producen
      valores **negativos**.
    - `kurtosis`: curtosis de exceso (Fisher). Ruido gaussiano ≈ 0; caídas
      abruptas y profundas producen valores **positivos altos**.
    """
    std_val = float(np.std(flujo, ddof=1)) if flujo.size > 1 else 0.0
    iqr_val = float(iqr(flujo)) if flujo.size > 1 else 0.0

    if std_val == 0.0 or flujo.size < 4:
        skew_val = 0.0
        kurt_val = 0.0
    else:
        skew_val = float(skew(flujo, bias=False))
        kurt_val = float(kurtosis(flujo, fisher=True, bias=False))

    return {
        "std": round(std_val, 8),
        "iqr": round(iqr_val, 8),
        "skewness": round(skew_val, 6),
        "kurtosis": round(kurt_val, 6),
    }


def suavizar_para_deteccion(
    tiempo: np.ndarray,
    flujo: np.ndarray,
    ventana_minutos: float = 30.0,
) -> np.ndarray:
    """
    Aplica una mediana móvil (~30 min por defecto) únicamente para ubicar el
    mínimo principal y los bordes del evento sin confundir un único punto de
    ruido con una caída real.

    Se aplica por separado en cada segmento continuo (separado por huecos
    `dt > UMBRAL_HUECO_DIAS`) para que el suavizado nunca mezcle datos de ambos
    lados de una pausa de telemetría.
    """
    dt_dias = float(np.median(np.diff(tiempo)))
    if dt_dias <= 0:
        return flujo.copy()

    ventana_dias = ventana_minutos / (24.0 * 60.0)
    k_base = int(round(ventana_dias / dt_dias))
    if k_base % 2 == 0:
        k_base += 1
    k_base = max(3, min(k_base, 51))

    cortes = np.where(np.diff(tiempo) > UMBRAL_HUECO_DIAS)[0] + 1
    indices_segmentos = np.split(np.arange(tiempo.size), cortes)
    salida = flujo.copy()

    for seg in indices_segmentos:
        if seg.size < 3:
            continue
        max_k = seg.size if seg.size % 2 == 1 else seg.size - 1
        k = max(3, min(k_base, max_k))
        salida[seg] = medfilt(flujo[seg], kernel_size=k)

    return np.asarray(salida, dtype=float)


def _detectar_cercania_hueco(tiempo: np.ndarray, t_evento: float) -> bool:
    """
    Indica si `t_evento` cae cerca del inicio/fin del sector o de un hueco de
    telemetría (`dt > 0.10 d`), una causa muy común de falsos monotransits.
    """
    if (t_evento - tiempo[0]) <= MARGEN_HUECO_DIAS or (tiempo[-1] - t_evento) <= MARGEN_HUECO_DIAS:
        return True

    dts = np.diff(tiempo)
    indices_hueco = np.where(dts > UMBRAL_HUECO_DIAS)[0]
    for i in indices_hueco:
        if abs(tiempo[i] - t_evento) <= MARGEN_HUECO_DIAS or abs(tiempo[i + 1] - t_evento) <= MARGEN_HUECO_DIAS:
            return True
    return False


def contar_eventos_similares(
    tiempo: np.ndarray,
    flujo_suave: np.ndarray,
    linea_base: float,
    profundidad: float,
    duracion_horas: float,
    fraccion_profundidad: float = 0.35,
) -> dict[str, Any]:
    """
    Cuenta cuántas caídas profundas **distintas** comparables al mínimo
    principal aparecen en todo el sector (sin correr un periodograma BLS).

    - Una estrella con `num_eventos_similares == 1` es compatible con un
      **evento único** (monotransit o exocometa aislado).
    - Si `num_eventos_similares >= 2`, se marca `es_evento_repetitivo = True`
      (típico de Júpiteres calientes o binarias eclipsantes) y se informa la
      separación mínima entre mínimos consecutivos (`separacion_min_eventos_dias`).

    Dos tramos por debajo del umbral se fusionan si están separados por menos de
    `max(6 h, 2 * duracion_horas)`, evitando partir un único tránsito ruidoso.
    """
    if profundidad <= 0.0:
        return {
            "num_eventos_similares": 0,
            "es_evento_repetitivo": False,
            "separacion_min_eventos_dias": float("nan"),
        }

    # Usamos directamente el 35% de la profundidad del mínimo principal (sin inflarla
    # con sigma_suave), así atrapamos tanto Júpiteres calientes y binarias de contacto
    # como eclipses secundarios desiguales (ej. TIC-102069549: 41.5% primario + 20% secundario).
    caida_minima = fraccion_profundidad * profundidad
    umbral = linea_base - caida_minima

    indices = np.where(flujo_suave < umbral)[0]
    if indices.size == 0:
        return {
            "num_eventos_similares": 0,
            "es_evento_repetitivo": False,
            "separacion_min_eventos_dias": float("nan"),
        }

    separacion_fusion_dias = max(6.0, 2.0 * duracion_horas) / 24.0
    grupos: list[list[int]] = [[int(indices[0])]]
    for idx in indices[1:]:
        idx_int = int(idx)
        if (tiempo[idx_int] - tiempo[grupos[-1][-1]]) <= separacion_fusion_dias:
            grupos[-1].append(idx_int)
        else:
            grupos.append([idx_int])

    # Instante del punto más profundo dentro de cada grupo
    tiempos_minimos = [float(tiempo[g[int(np.argmin(flujo_suave[g]))]]) for g in grupos]
    num_eventos = len(tiempos_minimos)
    es_repetitivo = num_eventos >= 2
    sep_min = float(np.min(np.diff(tiempos_minimos))) if es_repetitivo else float("nan")

    return {
        "num_eventos_similares": num_eventos,
        "es_evento_repetitivo": es_repetitivo,
        "separacion_min_eventos_dias": round(sep_min, 4) if np.isfinite(sep_min) else float("nan"),
    }


def analizar_evento_principal(
    tiempo: np.ndarray,
    flujo: np.ndarray,
    umbral_fraccion: float = 0.15,
    ventana_minutos: float = 30.0,
) -> dict[str, Any]:
    """
    Ubica el mínimo principal (`t_evento_btjd`), mide su profundidad, duración
    aproximada e **`indice_asimetria_bajada_subida`**:

        indice = (dur_subida - dur_bajada) / (dur_subida + dur_bajada)

    Interpretación:
    - Cercano a `0.0`: caída simétrica (monotransit planetario o binaria).
    - `> +0.30`: bajada rápida + recuperación lenta (posible exocometa / polvo).
    - `< -0.30`: bajada lenta + recuperación rápida (revisar posible artefacto).
    - `NaN`: si el evento queda truncado por un hueco o borde del sector.

    Además cuenta cuántos eventos profundos similares hay en el sector para
    marcar y filtrar automáticamente eventos repetitivos (Júpiteres calientes /
    binarias eclipsantes).
    """
    flujo_suave = suavizar_para_deteccion(tiempo, flujo, ventana_minutos=ventana_minutos)
    idx_min = int(np.argmin(flujo_suave))
    t_evento = float(tiempo[idx_min])
    linea_base = float(np.median(flujo_suave))
    profundidad = float(max(0.0, linea_base - flujo_suave[idx_min]))
    cerca_de_hueco = _detectar_cercania_hueco(tiempo, t_evento)

    if profundidad <= 0.0:
        return {
            "t_evento_btjd": round(t_evento, 6),
            "profundidad_relativa": 0.0,
            "duracion_horas": 0.0,
            "dur_bajada_horas": 0.0,
            "dur_subida_horas": 0.0,
            "indice_asimetria_bajada_subida": float("nan"),
            "cerca_de_hueco": cerca_de_hueco,
            "num_eventos_similares": 0,
            "es_evento_repetitivo": False,
            "separacion_min_eventos_dias": float("nan"),
        }

    # Borde cuando la curva suavizada se mantiene claramente por debajo de la base
    umbral_borde = linea_base - umbral_fraccion * profundidad

    idx_izq = idx_min
    truncado_izq = False
    while idx_izq > 0 and flujo_suave[idx_izq - 1] < umbral_borde:
        if (tiempo[idx_izq] - tiempo[idx_izq - 1]) > UMBRAL_HUECO_DIAS:
            truncado_izq = True
            break
        idx_izq -= 1
    if (idx_izq == 0 and flujo_suave[0] < umbral_borde) or (
        idx_izq > 0 and (tiempo[idx_izq] - tiempo[idx_izq - 1]) > UMBRAL_HUECO_DIAS
    ):
        truncado_izq = True

    idx_der = idx_min
    truncado_der = False
    ultimo = tiempo.size - 1
    while idx_der < ultimo and flujo_suave[idx_der + 1] < umbral_borde:
        if (tiempo[idx_der + 1] - tiempo[idx_der]) > UMBRAL_HUECO_DIAS:
            truncado_der = True
            break
        idx_der += 1
    if (idx_der == ultimo and flujo_suave[ultimo] < umbral_borde) or (
        idx_der < ultimo and (tiempo[idx_der + 1] - tiempo[idx_der]) > UMBRAL_HUECO_DIAS
    ):
        truncado_der = True

    dur_bajada_h = float((t_evento - tiempo[idx_izq]) * 24.0)
    dur_subida_h = float((tiempo[idx_der] - t_evento) * 24.0)
    duracion_total_h = dur_bajada_h + dur_subida_h

    if truncado_izq or truncado_der or duracion_total_h <= 0.0:
        asimetria = float("nan")
    else:
        asimetria = (dur_subida_h - dur_bajada_h) / duracion_total_h

    repeticion = contar_eventos_similares(
        tiempo=tiempo,
        flujo_suave=flujo_suave,
        linea_base=linea_base,
        profundidad=profundidad,
        duracion_horas=duracion_total_h,
    )

    return {
        "t_evento_btjd": round(t_evento, 6),
        "profundidad_relativa": round(profundidad, 6),
        "duracion_horas": round(duracion_total_h, 3),
        "dur_bajada_horas": round(dur_bajada_h, 3),
        "dur_subida_horas": round(dur_subida_h, 3),
        "indice_asimetria_bajada_subida": round(asimetria, 4) if np.isfinite(asimetria) else float("nan"),
        "cerca_de_hueco": cerca_de_hueco,
        **repeticion,
    }


def calcular_metrica_fondo_sap_bkg(
    lc: lk.LightCurve,
    t_evento: float,
    duracion_horas: float,
    max_z: float = MAX_SAP_BKG_Z_DEFAULT,
) -> dict[str, Any]:
    """
    Mide si el flujo de fondo del cielo (`sap_bkg`) presenta un **pico o loma
    positiva local** sobre `t_evento`, restando primero la **pendiente lineal
    suave** de la base local (`detrend` lineal robusto de 2 pasadas).

    Por qué detrend lineal + solo exceso positivo + ruido rápido (`sigma_hf`):
    - Los eclipses reales profundos producen una leve muesca **negativa** espejo
      (~15–35 e⁻/s) en `sap_bkg` por las alas de la PSF; evaluar solo el exceso
      positivo evita vetar eclipses verdaderos.
    - Las pendientes **lisas** de luz dispersa (ej. `TIC-279949020` S03 o
      `TIC-3815360` S30) se cancelan al restar la recta local, rescatando
      eclipses reales que caigan sobre una rampa suave.
    - Los picos/lomas locales de asteroides, reflejos o luz dispersa abrupta
      (ej. `TIC-43364525`, `TIC-89545255`, `TIC-117546826`, `TIC-350027679`,
      `TIC-72669209`) siguen dando `25–172 σ` sobre el residuo lineal.
    - `np.isfinite(flux)` excluye cadencias donde no hay dato de brillo válido,
      evitando que `sap_bkg` fuera de la curva contamine la línea base.

    Si la curva no tiene `sap_bkg` o hay muy pocos puntos válidos, devuelve
    `NaN` y `posible_artefacto_fondo = False` (no veta a ciegas).
    """
    sin_datos = {
        "sap_bkg_z_pos": float("nan"),
        "sap_bkg_delta_pct": float("nan"),
        "posible_artefacto_fondo": False,
    }
    col_bkg = None
    if hasattr(lc, "columns"):
        for nombre in ("sap_bkg", "SAP_BKG"):
            if nombre in lc.columns:
                col_bkg = nombre
                break
    if col_bkg is None or not np.isfinite(t_evento):
        return sin_datos

    t_arr = np.asarray(lc.time.value, dtype=float)
    f_arr = np.asarray(lc.flux.value, dtype=float)
    b_arr = np.asarray(lc[col_bkg].value, dtype=float)
    validos = np.isfinite(t_arr) & np.isfinite(f_arr) & np.isfinite(b_arr)
    t_arr = t_arr[validos]
    b_arr = b_arr[validos]
    if t_arr.size < 30:
        return sin_datos

    orden = np.argsort(t_arr)
    t_arr = t_arr[orden]
    b_arr = b_arr[orden]

    dur_d = max(float(duracion_horas), 1.0) / 24.0
    mitad_ev = max(1.5 / 24.0, 0.75 * dur_d)
    en_evento = np.abs(t_arr - t_evento) <= mitad_ev
    en_base = (np.abs(t_arr - t_evento) >= max(mitad_ev + 2.0 / 24.0, 6.0 / 24.0)) & (
        np.abs(t_arr - t_evento) <= 36.0 / 24.0
    )
    if int(en_base.sum()) < 20:
        en_base = ~en_evento
    if int(en_evento.sum()) < 10 or int(en_base.sum()) < 20:
        return sin_datos

    t_base = t_arr[en_base] - t_evento
    b_base = b_arr[en_base]
    med_base = float(np.median(b_base))
    db = np.abs(np.diff(b_base))
    if db.size == 0:
        return sin_datos
    sigma_hf = float(1.4826 * np.median(db) / np.sqrt(2.0))
    if sigma_hf <= 0.0:
        return sin_datos

    # Ajuste lineal robusto (2 pasadas con clipping 3*MAD) para descontar pendientes lisas
    if np.ptp(t_base) > 0.0:
        coef = np.polyfit(t_base, b_base, 1)
        resid_b = b_base - np.polyval(coef, t_base)
        med_r = float(np.median(resid_b))
        mad_r = float(np.median(np.abs(resid_b - med_r)))
        if mad_r > 0.0:
            inliers = np.abs(resid_b - med_r) <= 3.0 * 1.4826 * mad_r
            if int(inliers.sum()) >= 15 and np.ptp(t_base[inliers]) > 0.0:
                coef = np.polyfit(t_base[inliers], b_base[inliers], 1)
        tendencia_ev = np.polyval(coef, t_arr[en_evento] - t_evento)
    else:
        tendencia_ev = med_base

    resid_ev = b_arr[en_evento] - tendencia_ev
    delta_pos = float(np.percentile(resid_ev, 95))
    z_pos = delta_pos / sigma_hf
    delta_pct = (delta_pos / med_base * 100.0) if med_base != 0.0 else float("nan")
    es_artefacto = bool(np.isfinite(z_pos) and z_pos >= max_z)

    return {
        "sap_bkg_z_pos": round(float(z_pos), 2),
        "sap_bkg_delta_pct": round(float(delta_pct), 2) if np.isfinite(delta_pct) else float("nan"),
        "posible_artefacto_fondo": es_artefacto,
    }


def extraer_features(
    registro_curva: dict[str, Any],
    recortar_bordes_dias: float = MARGEN_RECORTE_DIAS,
) -> dict[str, Any]:
    """
    Punto de entrada principal del Módulo 2.
    Recibe un diccionario entregado por `batch_fetcher.iterar_lote_en_memoria`
    y devuelve una fila plana de métricas lista para `anomaly_detector.py`.
    """
    tiempo, flujo_norm = limpiar_y_normalizar(
        registro_curva["lightcurve"],
        recortar_bordes_dias=recortar_bordes_dias,
    )
    globales = calcular_estadisticas_globales(flujo_norm)
    evento = analizar_evento_principal(tiempo, flujo_norm)
    fondo = calcular_metrica_fondo_sap_bkg(
        registro_curva["lightcurve"],
        t_evento=float(evento["t_evento_btjd"]),
        duracion_horas=float(evento["duracion_horas"]),
    )
    prof_sobre_iqr = (
        round(float(evento["profundidad_relativa"]) / float(globales["iqr"]), 3)
        if globales["iqr"] > 0
        else 0.0
    )

    return {
        "tic_id": str(registro_curva["tic_id"]),
        "sector": int(registro_curva["sector"]),
        "tmag": registro_curva.get("tmag"),
        "es_toi_conocido": bool(registro_curva.get("es_toi_conocido", False)),
        "fuente": registro_curva.get("fuente", "NASA/MAST TESS SPOC PDCSAP_FLUX"),
        "url_fuente": registro_curva.get("url_fuente", ""),
        "num_puntos": int(tiempo.size),
        "profundidad_sobre_iqr": prof_sobre_iqr,
        **globales,
        **evento,
        **fondo,
    }
