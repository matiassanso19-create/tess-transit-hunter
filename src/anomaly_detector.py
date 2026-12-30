"""
Módulo 3: anomaly_detector.py
-----------------------------
Orquesta la detección de eventos raros (monotransits y caídas asimétricas)
sobre el lote de estrellas sin TOI descargado en memoria por `batch_fetcher.py`
y resumido por `feature_extractor.py`.

Enfoque anti-caja negra y optimización de disco:
1. **Pasada 1 (streaming, 1 curva en RAM a la vez):** descarga `PDCSAP_FLUX`
   en memoria, extrae métricas y libera inmediatamente la curva.
2. **Isolation Forest (`scikit-learn`):** imputa `NaN` temporalmente con la
   mediana (sin alterar el CSV final), escala de forma robusta (`RobustScaler`)
   y asigna `anomaly_score = -decision_function(X)` para que **mayor valor =
   estrella más anómala**.
3. **Exportación auditable:** escribe `data/processed/monotransits_candidatos.csv`
   con todas las columnas exigidas y `estado_verificacion = pendiente_revision_humana`.
4. **Pasada 2 (solo Top N):** guarda `.fits` en `data/raw/` únicamente para el
   Top N, genera gráficos de zoom `data/reports/TIC-{tic_id}_sector{sector:02d}.png`
   (con panel de `sap_bkg` para revisar luz dispersa) y autogenera la bitácora
   `data/reports/bitacora_auditoria_S{sector:02d}.md` prellenada.
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import lightkurve as lk
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from dotenv import load_dotenv
from sklearn.ensemble import IsolationForest
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import RobustScaler

# Aseguramos que `src/` esté en el path al ejecutar como script directo
SRC_DIR = Path(__file__).resolve().parent
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

import batch_fetcher  # noqa: E402
import feature_extractor  # noqa: E402

NOMBRE_CSV_SALIDA = "monotransits_candidatos.csv"
ESTADO_INICIAL = "pendiente_revision_humana"

# Orden explícito de columnas del CSV final (incluye todas las exigidas)
COLUMNAS_CSV = [
    "tic_id",
    "sector",
    "t_evento_btjd",
    "profundidad_relativa",
    "duracion_horas",
    "skewness",
    "kurtosis",
    "indice_asimetria_bajada_subida",
    "anomaly_score",
    "es_toi_conocido",
    "fuente",
    "fecha_proceso",
    "estado_verificacion",
    # Columnas extra de trazabilidad y contexto útil para la auditoría
    "tmag",
    "std",
    "iqr",
    "profundidad_sobre_iqr",
    "dur_bajada_horas",
    "dur_subida_horas",
    "cerca_de_hueco",
    "posible_evento_simultaneo",
    "num_eventos_similares",
    "es_evento_repetitivo",
    "separacion_min_eventos_dias",
    "sap_bkg_z_pos",
    "sap_bkg_delta_pct",
    "posible_artefacto_fondo",
    "url_fuente",
    "grafico_reporte",
    "archivo_raw_local",
]


def cargar_configuracion() -> dict[str, Any]:
    """Lee parámetros del pipeline desde `.env` con defaults seguros."""
    load_dotenv()

    raw_dir = Path(os.getenv("DATA_RAW_DIR", "data/raw"))
    processed_dir = Path(os.getenv("DATA_PROCESSED_DIR", "data/processed"))
    reports_dir = Path(os.getenv("DATA_REPORTS_DIR", "data/reports"))
    cache_path = Path(
        os.getenv("NASA_CACHE_PATH", str(processed_dir / "cache_exclusiones_nasa.json"))
    )

    processed_dir.mkdir(parents=True, exist_ok=True)
    reports_dir.mkdir(parents=True, exist_ok=True)

    return {
        "raw_dir": raw_dir,
        "processed_dir": processed_dir,
        "reports_dir": reports_dir,
        "csv_path": processed_dir / NOMBRE_CSV_SALIDA,
        "progress_path": processed_dir / "progreso_campana.json",
        "cache_path": cache_path,
        "sector": int(s) if (s := os.getenv("TESS_SECTOR", "").strip()).isdigit() else 2,
        "batch_size": int(os.getenv("BATCH_SIZE", "250")),
        "batch_offset": int(o) if (o := os.getenv("BATCH_OFFSET", "").strip()).isdigit() else 0,
        "tmag_min": float(os.getenv("TMAG_MIN", "6.0")),
        "tmag_max": float(os.getenv("TMAG_MAX", "10.0")),
        "excluir_conocidos": os.getenv("EXCLUIR_CONOCIDOS", "true").strip().lower()
        in {"1", "true", "si", "sí", "yes"},
        "filtrar_repetitivos": os.getenv("FILTRAR_REPETITIVOS", "true").strip().lower()
        in {"1", "true", "si", "sí", "yes"},
        "min_prof_iqr": float(os.getenv("MIN_PROF_IQR", "4.0")),
        "max_prof": float(os.getenv("MAX_PROF", "0.03")),
        "max_sap_bkg_z": float(
            os.getenv("MAX_SAP_BKG_Z", str(feature_extractor.MAX_SAP_BKG_Z_DEFAULT))
        ),
        "mast_timeout": int(os.getenv("MAST_TIMEOUT_SEG", "45")),
        "max_workers": max(1, int(os.getenv("MAX_WORKERS", "6"))),
        "top_n_raw_save": int(os.getenv("TOP_N_RAW_SAVE", "20")),
        "top_n_reports": int(os.getenv("TOP_N_REPORTS", "20")),
    }


def obtener_commit_git() -> str:
    """Obtiene el hash corto del commit actual para trazabilidad de la corrida."""
    try:
        resultado = subprocess.run(
            ["git", "rev-parse", "--short", "HEAD"],
            capture_output=True,
            text=True,
            check=True,
            timeout=5,
        )
        return resultado.stdout.strip() or "desconocido"
    except Exception:  # noqa: BLE001 — degradación limpia fuera de Git
        return "desconocido"


def filtrar_eventos_repetitivos(
    filas_features: list[dict[str, Any]],
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """
    Separa el lote en `(unicos, repetitivos)` según `es_evento_repetitivo`.
    Permite excluir Júpiteres calientes y binarias eclipsantes antes de entrenar
    `IsolationForest` y de generar los reportes Top N.
    """
    unicos = [f for f in filas_features if not bool(f.get("es_evento_repetitivo", False))]
    repetitivos = [f for f in filas_features if bool(f.get("es_evento_repetitivo", False))]
    return unicos, repetitivos


def marcar_epocas_simultaneas(
    df: pd.DataFrame,
    ventana_dias: float = 0.10,
    min_estrellas: int = 3,
) -> pd.DataFrame:
    """
    Marca `posible_evento_simultaneo = True` cuando `>= min_estrellas` estrellas
    del lote comparten su `t_evento_btjd` dentro de `±ventana_dias` (~2.4 h).
    Esto delata fallos instrumentales o descargas de momento angular comunes a
    todo el campo de visión de TESS (ej. rampas simultáneas).
    """
    out = df.copy()
    if len(out) < min_estrellas or "t_evento_btjd" not in out.columns:
        out["posible_evento_simultaneo"] = False
        return out

    tiempos = pd.to_numeric(out["t_evento_btjd"], errors="coerce").to_numpy(dtype=float)
    flags = np.zeros(len(out), dtype=bool)
    for i, ti in enumerate(tiempos):
        if not np.isfinite(ti):
            continue
        vecinas = int(np.sum(np.isfinite(tiempos) & (np.abs(tiempos - ti) <= ventana_dias)))
        if vecinas >= min_estrellas:
            flags[i] = True

    out["posible_evento_simultaneo"] = flags
    return out


def puntuar_anomalias(
    filas_features: list[dict[str, Any]],
    contamination: str | float = "auto",
    random_state: int = 42,
) -> pd.DataFrame:
    """
    Ejecuta `IsolationForest` sobre las métricas numéricas extraídas y ordena
    el lote de **mayor a menor rareza** (`anomaly_score` más alto = más raro).

    Nota anti-caja negra:
    - `SimpleImputer(strategy="median")` solo crea una matriz auxiliar para que
      `IsolationForest` no falle si alguna estrella tiene `NaN` en asimetría
      (por ejemplo, evento truncado en un hueco). El CSV final **conserva el
      `NaN`/vacío original**.
    - `RobustScaler` evita que una sola estrella extrema comprima la escala de
      las demás.
    - `anomaly_score = -decision_function(X)`: invertimos el signo nativo de
      scikit-learn para que sea más intuitivo al leer la tabla.
    """
    if not filas_features:
        return pd.DataFrame(columns=COLUMNAS_CSV)

    df = pd.DataFrame(filas_features).copy()
    fecha_proceso = datetime.now(timezone.utc).isoformat(timespec="seconds")

    if len(df) < 3:
        # Con menos de 3 estrellas Isolation Forest no aporta ranking estadístico;
        # dejamos score 0.0 explícito sin fingir una puntuación de bosque.
        df["anomaly_score"] = 0.0
    else:
        matriz_raw = df[feature_extractor.COLUMNAS_FEATURES_MODELO].apply(
            pd.to_numeric, errors="coerce"
        )
        # Si alguna columna entera fuera NaN en todo el lote, la rellenamos con 0 en la copia auxiliar
        columnas_todas_nan = matriz_raw.columns[matriz_raw.isna().all()].tolist()
        if columnas_todas_nan:
            matriz_raw[columnas_todas_nan] = 0.0

        imputer = SimpleImputer(strategy="median")
        scaler = RobustScaler()
        x_proc = scaler.fit_transform(imputer.fit_transform(matriz_raw))

        modelo = IsolationForest(
            n_estimators=200,
            contamination=contamination,
            random_state=random_state,
        )
        modelo.fit(x_proc)
        # Mayor anomaly_score = más rara / aislada en el espacio de métricas
        df["anomaly_score"] = np.round(-modelo.decision_function(x_proc), 6)

    df = marcar_epocas_simultaneas(df)
    df["fecha_proceso"] = fecha_proceso
    df["estado_verificacion"] = ESTADO_INICIAL
    df["grafico_reporte"] = ""
    df["archivo_raw_local"] = ""

    # Ordenamos de mayor a menor rareza
    df = df.sort_values("anomaly_score", ascending=False).reset_index(drop=True)

    # Garantizamos la presencia y orden exacto de todas las columnas
    for col in COLUMNAS_CSV:
        if col not in df.columns:
            df[col] = ""
    return df[COLUMNAS_CSV]


def exportar_csv(df: pd.DataFrame, ruta_csv: Path, append: bool = False) -> None:
    """
    Guarda `data/processed/monotransits_candidatos.csv` en UTF-8 con LF limpio.
    Con `append=True` acumula resultados entre tandas sin duplicar `(tic_id, sector)`.
    """
    ruta_csv.parent.mkdir(parents=True, exist_ok=True)
    df_out = df.copy()
    if append and ruta_csv.exists():
        try:
            df_prev = pd.read_csv(ruta_csv, dtype={"tic_id": str})
            df_out["tic_id"] = df_out["tic_id"].astype(str)
            df_out = pd.concat([df_prev, df_out], ignore_index=True)
            df_out = df_out.drop_duplicates(subset=["tic_id", "sector"], keep="last")
            for col in COLUMNAS_CSV:
                if col not in df_out.columns:
                    df_out[col] = ""
            df_out = df_out[COLUMNAS_CSV].reset_index(drop=True)
        except Exception as exc:  # noqa: BLE001 — evita perder la corrida nueva
            print(f"[!] No se pudo leer CSV previo para --append ({exc}). Se sobrescribe.", flush=True)

    df_out.to_csv(ruta_csv, index=False, encoding="utf-8", lineterminator="\n")
    modo = "acumulado" if append else "exportado"
    print(f"\nCSV {modo}: {ruta_csv} ({len(df_out)} estrella(s) en total).", flush=True)


def registrar_progreso_campana(progress_path: Path, registro_lote: dict[str, Any]) -> dict[str, Any]:
    """
    Actualiza `data/processed/progreso_campana.json` para llevar el conteo exacto
    hacia la meta de 10.000 estrellas sin duplicar tandas `(sector, offset, batch_size)`.
    """
    import json

    lotes: list[dict[str, Any]] = []
    if progress_path.exists():
        try:
            data = json.loads(progress_path.read_text(encoding="utf-8"))
            if isinstance(data.get("lotes"), list):
                lotes = data["lotes"]
        except (json.JSONDecodeError, OSError):
            lotes = []

    clave_nueva = (
        int(registro_lote["sector"]),
        int(registro_lote["offset"]),
        int(registro_lote["batch_size"]),
    )
    lotes = [
        l for l in lotes
        if (int(l.get("sector", -1)), int(l.get("offset", -1)), int(l.get("batch_size", -1)))
        != clave_nueva
    ]
    lotes.append(registro_lote)
    lotes.sort(key=lambda x: (int(x["sector"]), int(x["offset"])))

    resumen = {
        "total_escaneadas_ok": sum(int(l.get("escaneadas_ok", 0)) for l in lotes),
        "total_descartadas_repetitivas": sum(int(l.get("descartadas_repetitivas", 0)) for l in lotes),
        "total_descartadas_prof_iqr": sum(int(l.get("descartadas_prof_iqr", 0)) for l in lotes),
        "total_descartadas_sap_bkg": sum(int(l.get("descartadas_sap_bkg", 0)) for l in lotes),
        "total_descartadas_prof_profunda": sum(int(l.get("descartadas_prof_profunda", 0)) for l in lotes),
        "total_sobrevivientes": sum(int(l.get("sobrevivientes", 0)) for l in lotes),
        "cantidad_lotes": len(lotes),
        "actualizado_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    }
    payload = {"resumen": resumen, "lotes": lotes}
    progress_path.parent.mkdir(parents=True, exist_ok=True)
    progress_path.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    return resumen


def resolver_siguiente_lote(
    progress_path: Path,
    total_sector_fn: Any,
    sector_inicial: int = 3,
) -> tuple[int, int]:
    """
    Calcula automáticamente el próximo `(sector, offset)` pendiente leyendo
    `data/processed/progreso_campana.json`.

    - Toma el último lote registrado (mayor `sector`, mayor `offset`).
    - Avanza a `offset + batch_size`.
    - Si ya no quedan estrellas disponibles en ese sector (`next_offset >= total`),
      pasa automáticamente al sector siguiente con `offset = 0`.
    """
    import json

    if not progress_path.exists():
        return sector_inicial, 0

    try:
        data = json.loads(progress_path.read_text(encoding="utf-8"))
        lotes = data.get("lotes", [])
    except (json.JSONDecodeError, OSError):
        return sector_inicial, 0

    if not lotes:
        return sector_inicial, 0

    max_sector = max(int(l["sector"]) for l in lotes)
    lotes_sec = [l for l in lotes if int(l["sector"]) == max_sector]
    next_offset = max(int(l["offset"]) + int(l["batch_size"]) for l in lotes_sec)

    total_disponibles = int(total_sector_fn(max_sector))
    if next_offset >= total_disponibles:
        return max_sector + 1, 0
    return max_sector, next_offset


def _extraer_fondo_cielo(lc: lk.LightCurve) -> tuple[np.ndarray, np.ndarray] | None:
    """
    Intenta leer el flujo de fondo del cielo (`sap_bkg`) desde la curva TESS
    para que el revisor humano pueda verificar si la caída coincide con luz
    dispersa de la Tierra/Luna.
    """
    for nombre_col in ("sap_bkg", "SAP_BKG"):
        if hasattr(lc, "columns") and nombre_col in lc.columns:
            t = np.asarray(lc.time.value, dtype=float)
            bkg = np.asarray(lc[nombre_col].value, dtype=float)
            mask = np.isfinite(t) & np.isfinite(bkg)
            if np.any(mask):
                return t[mask], bkg[mask]
    return None


def generar_grafico_evento(
    lc: lk.LightCurve,
    fila: pd.Series,
    reports_dir: Path,
) -> Path:
    """
    Genera el gráfico de auditoría visual con el nombre exacto de la bitácora:
        `data/reports/TIC-{tic_id}_sector{sector:02d}.png`

    Incluye 3 paneles:
      1. Curva limpia completa del sector (contexto y huecos de telemetría).
      2. Zoom centrado en `t_evento_btjd` (±18 h o 3× duración) para evaluar
         forma en U (monotransit), bajada brusca + cola lenta (exocometa) o V.
      3. Flujo de fondo del cielo (`sap_bkg`) en la misma ventana de zoom (si
         está disponible en el archivo FITS).
    """
    tic_id = str(fila["tic_id"])
    sector = int(fila["sector"])
    t_evento = float(fila["t_evento_btjd"])
    dur_h = float(fila["duracion_horas"]) if pd.notna(fila["duracion_horas"]) else 0.0
    prof = float(fila["profundidad_relativa"]) if pd.notna(fila["profundidad_relativa"]) else 0.0
    asim = fila["indice_asimetria_bajada_subida"]
    score = float(fila["anomaly_score"])

    tiempo, flujo = feature_extractor.limpiar_y_normalizar(lc)
    ventana_h = min(max(dur_h * 3.0, 18.0), 72.0)
    ventana_d = ventana_h / 24.0
    en_zoom = np.abs(tiempo - t_evento) <= ventana_d

    ruta_png = reports_dir / f"TIC-{tic_id}_sector{sector:02d}.png"
    reports_dir.mkdir(parents=True, exist_ok=True)

    fig, axes = plt.subplots(3, 1, figsize=(10.5, 8.2), gridspec_kw={"height_ratios": [1.0, 1.35, 0.85]})

    # Panel 1: curva completa del sector
    ax_full = axes[0]
    ax_full.plot(tiempo, flujo, ".", color="#1f4e79", markersize=1.4, alpha=0.5)
    ax_full.axvline(t_evento, color="#c0392b", linestyle="--", linewidth=1.1, label=f"Mínimo ({t_evento:.3f} BTJD)")
    ax_full.axhline(1.0, color="#666666", linestyle=":", linewidth=0.9)
    texto_asim = f"{float(asim):+.3f}" if pd.notna(asim) and str(asim) != "" else "NaN (truncado)"
    ax_full.set_title(
        f"TIC-{tic_id} | Sector {sector:02d} | score={score:.4f} | "
        f"prof={prof * 100:.3f}% | dur={dur_h:.2f} h | asim={texto_asim}"
    )
    ax_full.set_xlabel("Tiempo (BTJD)")
    ax_full.set_ylabel("Brillo norm.")
    ax_full.legend(loc="lower right", fontsize=8)
    ax_full.grid(alpha=0.2)

    # Panel 2: zoom en t_evento_btjd
    ax_zoom = axes[1]
    t_rel_h = (tiempo[en_zoom] - t_evento) * 24.0
    f_zoom = flujo[en_zoom]
    ax_zoom.plot(t_rel_h, f_zoom, ".", color="#2c6fa3", markersize=2.8, alpha=0.55, label="PDCSAP_FLUX limpio")
    if t_rel_h.size > 5:
        f_suave = feature_extractor.suavizar_para_deteccion(tiempo[en_zoom], f_zoom)
        ax_zoom.plot(t_rel_h, f_suave, "-", color="#c0392b", linewidth=1.6, label="Mediana móvil (~30 min)")
    ax_zoom.axvline(0.0, color="#c0392b", linestyle="--", linewidth=1.0, alpha=0.7)
    ax_zoom.axhline(1.0, color="#666666", linestyle=":", linewidth=0.9, label="Base (1.0)")
    if prof > 0:
        ax_zoom.axhline(1.0 - prof, color="#2e8b57", linestyle="--", linewidth=0.9, label=f"Mínimo (-{prof * 100:.3f}%)")
    ax_zoom.set_xlim(-ventana_h, ventana_h)
    ax_zoom.set_title(f"Zoom alrededor de t_evento_btjd = {t_evento:.4f} (±{ventana_h:.0f} h)")
    ax_zoom.set_ylabel("Brillo norm.")
    ax_zoom.legend(loc="lower right", fontsize=8)
    ax_zoom.grid(alpha=0.2)

    # Panel 3: fondo del cielo (sap_bkg) para auditar luz dispersa
    ax_bkg = axes[2]
    fondo = _extraer_fondo_cielo(lc)
    if fondo is not None:
        t_bkg, v_bkg = fondo
        en_zoom_bkg = np.abs(t_bkg - t_evento) <= ventana_d
        if np.any(en_zoom_bkg):
            ax_bkg.plot(
                (t_bkg[en_zoom_bkg] - t_evento) * 24.0,
                v_bkg[en_zoom_bkg],
                ".",
                color="#8e44ad",
                markersize=2.4,
                alpha=0.65,
            )
            ax_bkg.axvline(0.0, color="#c0392b", linestyle="--", linewidth=1.0, alpha=0.7)
            ax_bkg.set_xlim(-ventana_h, ventana_h)
            ax_bkg.set_title("Flujo de fondo del cielo (sap_bkg) — verificar picos de luz dispersa")
            ax_bkg.set_ylabel("Fondo (e⁻/s)")
        else:
            ax_bkg.text(0.5, 0.5, "Sin datos de sap_bkg en la ventana de zoom", ha="center", va="center", transform=ax_bkg.transAxes)
    else:
        ax_bkg.text(0.5, 0.5, "sap_bkg no disponible en este archivo FITS", ha="center", va="center", transform=ax_bkg.transAxes)
    ax_bkg.set_xlabel("Tiempo desde t_evento_btjd (horas)")
    ax_bkg.grid(alpha=0.2)

    fig.tight_layout()
    fig.savefig(ruta_png, dpi=130)
    plt.close(fig)
    return ruta_png


def generar_bitacora_markdown(
    df_top: pd.DataFrame,
    sector: int,
    total_procesadas: int,
    reports_dir: Path,
    commit_hash: str,
) -> Path:
    """
    Autogenera `data/reports/bitacora_auditoria_S{sector:02d}.md` siguiendo el
    formato de `docs/bitacora_auditoria_template.md`, lista para ir marcando [x].
    """
    fecha_hoy = datetime.now(timezone.utc).date().isoformat()
    ruta_md = reports_dir / f"bitacora_auditoria_S{sector:02d}.md"

    lineas_tabla: list[str] = []
    bloques_ficha: list[str] = []

    for rank, (_, f) in enumerate(df_top.iterrows(), start=1):
        tic = str(f["tic_id"])
        sec = int(f["sector"])
        t_ev = float(f["t_evento_btjd"])
        prof_pct = float(f["profundidad_relativa"]) * 100.0
        dur_h = float(f["duracion_horas"])
        asim = f["indice_asimetria_bajada_subida"]
        asim_txt = f"{float(asim):.3f}" if pd.notna(asim) and str(asim) != "" else "NaN"
        score = float(f["anomaly_score"])
        estado = str(f["estado_verificacion"])
        grafico = str(f["grafico_reporte"]) or f"data/reports/TIC-{tic}_sector{sec:02d}.png"
        aviso_hueco = "Sí (revisar borde/gap)" if bool(f.get("cerca_de_hueco", False)) else "No"
        aviso_sim = (
            "Sí (posible sistemática instrumental común)"
            if bool(f.get("posible_evento_simultaneo", False))
            else "No"
        )
        n_ev = f.get("num_eventos_similares", "")
        n_ev_txt = f"{int(n_ev)}" if pd.notna(n_ev) and str(n_ev) != "" else "—"

        lineas_tabla.append(
            f"| {rank} | `TIC-{tic}` | `{t_ev:.2f}` | `{prof_pct:.3f}` | `{dur_h:.2f}` | "
            f"`{asim_txt}` | `{score:.4f}` | `{estado}` |"
        )
        bloques_ficha.append(
            f"""### Candidato #{rank} — `TIC-{tic}`
- **Gráfico de referencia:** `{grafico}`
- **Fecha exacta del mínimo (`t_evento_btjd`):** `{t_ev:.6f}`
- **Cerca de hueco/borde (auto-check):** `{aviso_hueco}`
- **Evento simultáneo con ≥ 3 estrellas (auto-check):** `{aviso_sim}`
- **Eventos profundos similares en el sector:** `{n_ev_txt}`
- **Métricas clave:**
  - Profundidad relativa: `{prof_pct:.3f}%`
  - Duración aproximada: `{dur_h:.2f} hs`
  - `skewness`: `{float(f['skewness']):.3f}` | `kurtosis`: `{float(f['kurtosis']):.3f}`
  - Índice de asimetría (bajada vs. subida): `{asim_txt}`
  - `anomaly_score`: `{score:.4f}`

#### Checklist de inspección visual (marcar con `x`)
- [ ] **No coincide con un hueco de datos**
- [ ] **No hay picos similares en el fondo del cielo (`sap_bkg`)** ni luz dispersa de la Tierra/Luna
- [ ] **Forma física coherente:** U (monotransit) / bajada brusca + cola lenta (exocometa) / V aguda (binaria)
- [ ] **No figura ya catalogado** en ExoFOP-TESS / Simbad

#### Veredicto y notas
- **Estado:** `{estado}`
- **Motivo del descarte / Observaciones:** _pendiente_
- **Próximo paso (si es `candidato_interesante`):** _pendiente_
- **Fecha de revisión:** `YYYY-MM-DD`
"""
        )

    contenido = f"""# Bitácora de Auditoría Visual — `tess-transit-hunter`

## 1. Metadatos de la corrida
- **Sector TESS analizado:** `Sector {sector:02d}`
- **Fecha de ejecución:** `{fecha_hoy}`
- **Cantidad de estrellas procesadas:** `{total_procesadas} estrellas`
- **Archivo fuente de resultados:** `data/processed/{NOMBRE_CSV_SALIDA}`
- **Criterio de exclusión previo:** Excluidos todos los `TOI` y exoplanetas confirmados en el NASA Exoplanet Archive al momento de la consulta.
- **Versión del script / commit de GitHub:** `{commit_hash}`

---

## 2. Resumen del Top {len(df_top)} (Vista rápida)

| Rank | TIC ID | `t_evento_btjd` | Profundidad (%) | Duración (hs) | Asimetría | `anomaly_score` | Estado |
|---:|---|---:|---:|---:|---:|---:|---|
{chr(10).join(lineas_tabla)}

**Estados válidos:**
- `pendiente_revision_humana`
- `descartado_artefacto`
- `descartado_binaria`
- `descartado_conocido`
- `candidato_interesante`

---

## 3. Fichas de auditoría individual

{chr(10).join(bloques_ficha)}"""
    ruta_md.write_text(contenido, encoding="utf-8")
    return ruta_md


def _procesar_lote_local_fits(
    carpeta: Path,
    exclusiones: set[str] | None = None,
) -> list[dict[str, Any]]:
    """
    Modo auxiliar para probar el pipeline completo usando archivos `.fits` ya
    descargados localmente (sin consultar MAST).
    """
    archivos = sorted(carpeta.glob("*.fits"))
    filas: list[dict[str, Any]] = []
    exclusiones_set = exclusiones or set()
    for ruta in archivos:
        lc = lk.read(str(ruta))
        tic_id = batch_fetcher.normalizar_tic_id(lc.meta.get("TICID", ruta.stem))
        sector = int(lc.meta.get("SECTOR", 0))
        registro = {
            "tic_id": tic_id,
            "sector": sector,
            "tmag": lc.meta.get("TESSMAG"),
            "es_toi_conocido": tic_id in exclusiones_set,
            "fuente": f"local_fits ({ruta.name})",
            "url_fuente": "",
            "lightcurve": lc,
        }
        feats = feature_extractor.extraer_features(registro)
        feats["_ruta_local_origen"] = str(ruta.as_posix())
        filas.append(feats)
    return filas


def parsear_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Etapa 3: Isolation Forest sobre métricas de eventos únicos/asimétricos + Top 20 PNG y bitácora."
    )
    parser.add_argument("--sector", type=int, default=None)
    parser.add_argument("--batch-size", type=int, default=None)
    parser.add_argument("--offset", type=int, default=None, help="Estrellas iniciales a saltar para barrer tandas sucesivas.")
    parser.add_argument("--tmag-min", type=float, default=None)
    parser.add_argument("--tmag-max", type=float, default=None)
    parser.add_argument(
        "--min-prof-iqr",
        type=float,
        default=None,
        help="Umbral mínimo de profundidad/IQR para descartar ruido y variables suaves (0 desactiva).",
    )
    parser.add_argument(
        "--max-prof",
        type=float,
        default=None,
        help="Profundidad máxima relativa (ej. 0.03 = 3%%) para descartar binarias eclipsantes profundas (0 desactiva).",
    )
    parser.add_argument(
        "--max-sap-bkg-z",
        type=float,
        default=None,
        help="Umbral máximo de pico positivo en sap_bkg (en sigmas HF; default 8.0, 0 desactiva el veto).",
    )
    parser.add_argument(
        "--auto-siguiente",
        action="store_true",
        help="Avanza automáticamente al siguiente (sector, offset) según progreso_campana.json.",
    )
    parser.add_argument(
        "--append",
        action="store_true",
        help="Acumula sobrevivientes en monotransits_candidatos.csv sin borrar corridas previas.",
    )
    parser.add_argument("--top-n", type=int, default=None, help="Cantidad de anomalías a graficar y guardar en raw/.")
    parser.add_argument("--workers", type=int, default=None, help="Hilos concurrentes de descarga (default 6).")
    parser.add_argument("--incluir-conocidos", action="store_true")
    parser.add_argument(
        "--incluir-repetitivos",
        action="store_true",
        help="Incluye eventos repetitivos (Júpiteres calientes / binarias) en el ranking.",
    )
    parser.add_argument(
        "--local-fits",
        type=Path,
        default=None,
        help="Ejecuta en modo offline leyendo los .fits de una carpeta local.",
    )
    return parser.parse_args()


def main() -> None:
    config = cargar_configuracion()
    args = parsear_args()

    sector = args.sector if args.sector is not None else config["sector"]
    batch_size = args.batch_size if args.batch_size is not None else config["batch_size"]
    offset = args.offset if args.offset is not None else config["batch_offset"]
    tmag_min = args.tmag_min if args.tmag_min is not None else config["tmag_min"]
    tmag_max = args.tmag_max if args.tmag_max is not None else config["tmag_max"]
    min_prof_iqr = args.min_prof_iqr if args.min_prof_iqr is not None else config["min_prof_iqr"]
    max_prof = args.max_prof if args.max_prof is not None else config["max_prof"]
    max_sap_bkg_z = (
        args.max_sap_bkg_z if args.max_sap_bkg_z is not None else config["max_sap_bkg_z"]
    )
    workers = max(1, args.workers if args.workers is not None else config["max_workers"])
    top_n_reports = args.top_n if args.top_n is not None else config["top_n_reports"]
    top_n_raw = args.top_n if args.top_n is not None else config["top_n_raw_save"]
    excluir_conocidos = False if args.incluir_conocidos else config["excluir_conocidos"]
    filtrar_repetitivos = False if args.incluir_repetitivos else config["filtrar_repetitivos"]

    print("=== tess-transit-hunter | Etapa 3: anomaly_detector.py ===", flush=True)
    filas_features: list[dict[str, Any]] = []
    objetivos_por_tic: dict[str, dict[str, Any]] = {}
    urls_sector: dict[str, str] = {}
    excluidas_nasa = 0

    if args.local_fits is not None:
        print(f"Modo local offline sobre: {args.local_fits}", flush=True)
        exclusiones_local: set[str] = set()
        if config["cache_path"].exists():
            import json

            cache_data = json.loads(config["cache_path"].read_text(encoding="utf-8"))
            exclusiones_local = {
                batch_fetcher.normalizar_tic_id(t) for t in cache_data.get("tic_ids_excluidos", [])
            }
        filas_features = _procesar_lote_local_fits(args.local_fits, exclusiones=exclusiones_local)
    else:
        exclusiones, info_nasa = batch_fetcher.cargar_o_actualizar_exclusiones_nasa(
            cache_path=config["cache_path"]
        )
        print(
            f"Exclusiones NASA: {info_nasa['total_excluidos_unicos']} TIC IDs únicos "
            f"(origen={info_nasa['origen']})",
            flush=True,
        )
        if args.auto_siguiente:
            def _total_sector(sec_num: int) -> int:
                _, info_tmp = batch_fetcher.obtener_lista_estrellas_sector(
                    sector=sec_num,
                    batch_size=1,
                    offset=0,
                    tmag_min=tmag_min,
                    tmag_max=tmag_max,
                    exclusiones=exclusiones,
                    excluir_conocidos=excluir_conocidos,
                )
                return int(info_tmp["total_candidatas_tmag"])

            sector, offset = resolver_siguiente_lote(config["progress_path"], _total_sector)
            print(f"Modo --auto-siguiente: seleccionado Sector {sector:02d}, offset={offset}.", flush=True)

        estrellas, info_sector = batch_fetcher.obtener_lista_estrellas_sector(
            sector=sector,
            batch_size=batch_size,
            offset=offset,
            tmag_min=tmag_min,
            tmag_max=tmag_max,
            exclusiones=exclusiones,
            excluir_conocidos=excluir_conocidos,
        )
        excluidas_nasa = int(info_sector["excluidas_toi_o_confirmados"])
        urls_sector = batch_fetcher.obtener_indice_urls_sector(sector=sector)
        objetivos_por_tic = {e["tic_id"]: e for e in estrellas}
        print(
            f"Sector {sector:02d} (offset={offset}, {tmag_min} <= Tmag <= {tmag_max}, "
            f"min_prof_iqr={min_prof_iqr}, max_sap_bkg_z={max_sap_bkg_z}, max_prof={max_prof}, workers={workers}) | "
            f"{excluidas_nasa} excluidas por NASA | "
            f"{len(urls_sector)} URLs directas STScI | "
            f"procesando {len(estrellas)} estrellas en memoria...\n",
            flush=True,
        )
        for item in batch_fetcher.iterar_lote_en_memoria(
            estrellas,
            timeout_seg=config["mast_timeout"],
            urls_sector=urls_sector,
            max_workers=workers,
        ):
            try:
                feats = feature_extractor.extraer_features(item)
                filas_features.append(feats)
            except Exception as exc:  # noqa: BLE001 — aislamos curvas corruptas
                print(f"    [ERROR features] TIC {item['tic_id']}: {exc}", flush=True)

    if not filas_features:
        print("\n[!] No se obtuvieron curvas válidas para puntuar. Revisar conectividad con MAST.")
        return

    escaneadas_ok = len(filas_features)
    descartadas_rep = 0
    descartadas_iqr = 0
    descartadas_sap_bkg = 0
    sap_bkg_tics: list[str] = []
    descartadas_prof = 0
    eb_profundas_tics: list[str] = []

    def _guardar_avance(sobrevivientes_n: int, tics_sobrevivientes: list[str]) -> None:
        if args.local_fits is not None:
            return
        resumen_camp = registrar_progreso_campana(
            config["progress_path"],
            {
                "sector": sector,
                "offset": offset,
                "batch_size": batch_size,
                "tmag_min": tmag_min,
                "tmag_max": tmag_max,
                "min_prof_iqr": min_prof_iqr,
                "max_sap_bkg_z": max_sap_bkg_z,
                "max_prof": max_prof,
                "excluidas_nasa": excluidas_nasa,
                "escaneadas_ok": escaneadas_ok,
                "descartadas_repetitivas": descartadas_rep,
                "descartadas_prof_iqr": descartadas_iqr,
                "descartadas_sap_bkg": descartadas_sap_bkg,
                "sap_bkg_tics": sap_bkg_tics,
                "descartadas_prof_profunda": descartadas_prof,
                "eb_profundas_tics": eb_profundas_tics,
                "sobrevivientes": sobrevivientes_n,
                "candidatos_tics": tics_sobrevivientes,
                "orden_embudo": "iqr_rep_sap_bkg_prof",
                "commit_hash": obtener_commit_git(),
                "fecha_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            },
        )
        print(
            f"Progreso campaña: {resumen_camp['total_escaneadas_ok']} estrellas escaneadas "
            f"({resumen_camp['cantidad_lotes']} lote(s) registrados).",
            flush=True,
        )

    # 1. Filtramos primero por relación señal/ruido (prof/IQR) para no etiquetar
    # estrellas quietas o ruidosas como "repetitivas".
    if min_prof_iqr > 0.0:
        antes = len(filas_features)
        filas_features = [
            f for f in filas_features if float(f.get("profundidad_sobre_iqr", 0.0)) >= min_prof_iqr
        ]
        descartadas_iqr = antes - len(filas_features)
        print(
            f"\nFiltro prof/IQR >= {min_prof_iqr}: {descartadas_iqr} estrella(s) sin señal descartada(s), "
            f"{len(filas_features)} con señal real.",
            flush=True,
        )
        if not filas_features:
            print("\n[!] Ninguna curva superó el umbral min_prof_iqr en este lote.")
            _guardar_avance(0, [])
            return

    # 2. Excluimos señales repetitivas reales (Júpiteres calientes / binarias cortas).
    if filtrar_repetitivos:
        filas_unicas, filas_repetitivas = filtrar_eventos_repetitivos(filas_features)
        descartadas_rep = len(filas_repetitivas)
        if filas_repetitivas:
            print(
                f"Filtro de repetitivos (sobre curvas con señal): {descartadas_rep} estrella(s) descartada(s) "
                "por presentar >= 2 caídas profundas similares.",
                flush=True,
            )
            for rep in filas_repetitivas[:10]:
                print(
                    f"  - TIC-{rep['tic_id']} (S{int(rep['sector']):02d}): "
                    f"{rep['num_eventos_similares']} eventos, "
                    f"sep_min={rep['separacion_min_eventos_dias']} d",
                    flush=True,
                )
            if descartadas_rep > 10:
                print(f"  ... y {descartadas_rep - 10} más.", flush=True)
        filas_features = filas_unicas
        if not filas_features:
            print("\n[!] Todas las curvas con señal fueron eventos repetitivos. Ningún monotránsito en este lote.")
            _guardar_avance(0, [])
            return

    # 3. Veto automático por pico/rampa positiva en el fondo del cielo (sap_bkg).
    # Ignora muescas negativas PSF propias de eclipses reales y solo descarta excesos >= max_sap_bkg_z.
    if max_sap_bkg_z > 0.0:
        limpias_bkg = []
        vetadas_bkg = []
        for f in filas_features:
            z_bkg = float(f.get("sap_bkg_z_pos", float("nan")))
            if np.isfinite(z_bkg) and z_bkg >= max_sap_bkg_z:
                vetadas_bkg.append(f)
            else:
                limpias_bkg.append(f)
        descartadas_sap_bkg = len(vetadas_bkg)
        sap_bkg_tics = [
            f"TIC-{v['tic_id']} (z={float(v['sap_bkg_z_pos']):.1f}, prof={float(v['profundidad_relativa']) * 100:.2f}%)"
            for v in vetadas_bkg
        ]
        if vetadas_bkg:
            print(
                f"Veto sap_bkg (z_pos >= {max_sap_bkg_z}): {descartadas_sap_bkg} artefacto(s) de fondo descartado(s):",
                flush=True,
            )
            for desc in sap_bkg_tics[:10]:
                print(f"  - {desc}", flush=True)
        filas_features = limpias_bkg
        if not filas_features:
            print("\n[!] Todos los eventos únicos restantes fueron vetados por sap_bkg.")
            _guardar_avance(0, [])
            return

    # 4. Separamos eclipses profundos (> max_prof) como probables binarias eclipsantes.
    if max_prof > 0.0:
        bajas = [f for f in filas_features if float(f.get("profundidad_relativa", 0.0)) <= max_prof]
        profundas = [f for f in filas_features if float(f.get("profundidad_relativa", 0.0)) > max_prof]
        descartadas_prof = len(profundas)
        eb_profundas_tics = [
            f"TIC-{p['tic_id']} ({float(p['profundidad_relativa']) * 100:.2f}%, t={p['t_evento_btjd']})"
            for p in profundas
        ]
        if profundas:
            print(
                f"Filtro max_prof <= {max_prof * 100:.1f}%: {descartadas_prof} eclipse(s) profundo(s) "
                "separado(s) como probables binarias:",
                flush=True,
            )
            for desc in eb_profundas_tics[:10]:
                print(f"  - {desc}", flush=True)
        filas_features = bajas
        if not filas_features:
            print("\n[!] No quedaron caídas poco profundas (<= max_prof) en este lote.")
            _guardar_avance(0, [])
            return

    df_rank = puntuar_anomalias(filas_features)
    limite_top = max(top_n_reports, top_n_raw)
    print(f"\nGenerando reportes y persistiendo .fits solo para el Top {min(limite_top, len(df_rank))}...", flush=True)

    # Pasada 2: solo sobre el Top N para ahorrar disco
    rutas_origen_map = {
        str(f["tic_id"]): f.get("_ruta_local_origen", "") for f in filas_features
    }
    for idx in range(min(limite_top, len(df_rank))):
        fila = df_rank.iloc[idx]
        tic_id = str(fila["tic_id"])
        sec = int(fila["sector"])

        try:
            ruta_local_origen = rutas_origen_map.get(tic_id, "")
            if ruta_local_origen:
                lc = lk.read(ruta_local_origen)
                item_top = {"tic_id": tic_id, "sector": sec, "lightcurve": lc}
            else:
                objetivo = objetivos_por_tic.get(
                    tic_id,
                    {"tic_id": tic_id, "sector": sec, "es_toi_conocido": bool(fila["es_toi_conocido"])},
                )
                item_top = batch_fetcher.descargar_curva_pdcsap_en_memoria(
                    objetivo,
                    timeout_seg=config["mast_timeout"],
                    urls_sector=urls_sector,
                )
                if item_top is None:
                    continue

            if idx < top_n_raw and not ruta_local_origen:
                ruta_fits = batch_fetcher.guardar_curva_fits(
                    item_top,
                    config["raw_dir"],
                    timeout_seg=config["mast_timeout"],
                )
                df_rank.at[idx, "archivo_raw_local"] = str(ruta_fits.as_posix())
            elif ruta_local_origen:
                df_rank.at[idx, "archivo_raw_local"] = ruta_local_origen

            if idx < top_n_reports:
                ruta_png = generar_grafico_evento(item_top["lightcurve"], fila, config["reports_dir"])
                df_rank.at[idx, "grafico_reporte"] = str(ruta_png.as_posix())
                print(f"  [Top {idx + 1}] TIC-{tic_id} -> {ruta_png}", flush=True)
        except Exception as exc:  # noqa: BLE001 — un fallo gráfico no tira abajo el CSV
            print(f"  [ERROR Top {idx + 1}] TIC-{tic_id}: {exc}", flush=True)

    exportar_csv(df_rank, config["csv_path"], append=args.append)

    df_top_bitacora = df_rank.head(top_n_reports)
    sector_bitacora = int(df_rank.iloc[0]["sector"]) if args.local_fits else sector
    ruta_bitacora = generar_bitacora_markdown(
        df_top=df_top_bitacora,
        sector=sector_bitacora,
        total_procesadas=len(df_rank),
        reports_dir=config["reports_dir"],
        commit_hash=obtener_commit_git(),
    )
    print(f"Bitácora prellenada: {ruta_bitacora}", flush=True)
    _guardar_avance(len(df_rank), df_rank["tic_id"].astype(str).tolist())


if __name__ == "__main__":
    main()
