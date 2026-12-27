"""
Módulo 2: detector.py
---------------------
Lee las curvas de luz `.fits` guardadas localmente en `data/raw/` junto con su
manifiesto de trazabilidad (`data/raw/manifiesto_descargas.json`), realiza una
limpieza básica del ruido, busca caídas periódicas de brillo con el método
Box Least Squares (BLS) y exporta un CSV auditable en:
    `data/processed/candidatos.csv`

Enfoque anti-caja negra y rigor científico:
- Cada paso de limpieza y búsqueda está separado en una función simple y clara.
- Una caída periódica de brillo NO es un planeta confirmado: puede ser una
  binaria eclipsante, variabilidad estelar o ruido instrumental.
- Toda fila exportada nace con `estado_verificacion = "pendiente_revision_humana"`
  y conserva los metadatos de origen (misión, sector, fuente, URL, fecha).
"""

from __future__ import annotations

import csv
import json
import os
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import lightkurve as lk
import numpy as np
import requests
from dotenv import load_dotenv

NOMBRE_MANIFIESTO = "manifiesto_descargas.json"
NOMBRE_CSV_SALIDA = "candidatos.csv"
ESTADO_INICIAL = "pendiente_revision_humana"
NASA_TAP_URL = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"

# Orden explícito de columnas para el CSV auditable
COLUMNAS_CSV = [
    "id_estrella",
    "mision",
    "sector",
    "periodo_dias",
    "duracion_horas",
    "t0_btjd",
    "profundidad_transito",
    "profundidad_ppm",
    "sde_bls",
    "fuente",
    "url_fuente",
    "fecha_descarga",
    "fecha_analisis",
    "archivo_local",
    "nasa_archivo_consultado",
    "nasa_planetas_conocidos",
    "nasa_periodo_ref_dias",
    "nasa_profundidad_ref_pct",
    "nasa_nota_cruce",
    "estado_verificacion",
    "notas_auditoria",
]


def cargar_configuracion() -> dict[str, Path]:
    """Lee rutas de trabajo desde `.env` (o usa valores por defecto) y asegura `data/processed/`."""
    load_dotenv()

    raw_dir = Path(os.getenv("DATA_RAW_DIR", "data/raw"))
    processed_dir = Path(os.getenv("DATA_PROCESSED_DIR", "data/processed"))
    processed_dir.mkdir(parents=True, exist_ok=True)

    return {
        "raw_dir": raw_dir,
        "processed_dir": processed_dir,
        "manifest_path": raw_dir / NOMBRE_MANIFIESTO,
        "csv_path": processed_dir / NOMBRE_CSV_SALIDA,
    }


def cargar_manifiesto(manifest_path: Path) -> list[dict[str, Any]]:
    """
    Carga el índice de descargas generado por `fetcher.py` para arrastrar
    los metadatos exactos de origen hacia `candidatos.csv`.
    """
    if not manifest_path.exists():
        raise FileNotFoundError(
            f"No se encontró el manifiesto {manifest_path}. "
            "Ejecutá primero `python src/fetcher.py`."
        )

    datos = json.loads(manifest_path.read_text(encoding="utf-8"))
    if not isinstance(datos, list) or len(datos) == 0:
        raise ValueError(f"El manifiesto {manifest_path} está vacío o no tiene formato de lista.")
    return datos


def limpiar_curva(lc: lk.LightCurve) -> lk.LightCurve:
    """
    Limpieza básica y conservadora de una curva de luz de TESS:

    1. `remove_nans()`: descarta mediciones vacías (gaps de telemetría).
    2. `normalize()`: expresa el brillo relativo alrededor de 1.0 (así una
       caída de 0.01 equivale a 1% del brillo de la estrella).
    3. `remove_outliers(sigma_lower=10, sigma_upper=5)`: elimina picos bruscos
       hacia arriba (ej. rayos cósmicos), pero es más tolerante hacia abajo
       (`sigma_lower=10`) para NO recortar tránsitos profundos reales.
    4. `flatten(...)`: quita tendencias lentas (variabilidad estelar / deriva
       del telescopio) con una ventana de ~1.5 días, mucho más larga que un
       tránsito típico (1–6 horas) para preservar su forma.
    """
    lc_limpia = lc.remove_nans().normalize()
    lc_limpia = lc_limpia.remove_outliers(sigma_lower=10.0, sigma_upper=5.0)

    # Calculamos el paso temporal típico en días para elegir una ventana de ~1.5 días
    tiempos = np.asarray(lc_limpia.time.value, dtype=float)
    dt_mediana = float(np.median(np.diff(np.sort(tiempos))))
    puntos_ventana = int(round(1.5 / dt_mediana)) if dt_mediana > 0 else 1001

    # Savitzky-Golay (`flatten`) exige un número impar y menor al total de puntos
    if puntos_ventana % 2 == 0:
        puntos_ventana += 1
    max_ventana = len(lc_limpia) - 1 if len(lc_limpia) % 2 == 0 else len(lc_limpia) - 2
    puntos_ventana = max(51, min(puntos_ventana, max_ventana))

    lc_plana = lc_limpia.flatten(window_length=puntos_ventana)
    return lc_plana


def buscar_transito_bls(lc_limpia: lk.LightCurve) -> dict[str, float]:
    """
    Busca la señal periódica con forma de "caja" (tránsito) más fuerte usando
    el periodograma Box Least Squares (BLS).

    - El período máximo se limita a la mitad de la duración del sector (~13.5 d)
      para exigir al menos dos tránsitos observados.
    - Las duraciones evaluadas van de ~1 h (0.04 d) a 6 h (0.25 d), siempre
      menores al período mínimo (0.4 d).
    - `sde_bls` (Signal Detection Efficiency) mide cuántas desviaciones estándar
      sobresale el pico principal respecto del ruido de fondo del periodograma.
    """
    tiempos = np.asarray(lc_limpia.time.value, dtype=float)
    duracion_base_dias = float(np.max(tiempos) - np.min(tiempos))

    periodo_min = 0.4
    periodo_max = min(15.0, max(1.0, duracion_base_dias / 2.0))
    periodos = np.linspace(periodo_min, periodo_max, 5000)
    duraciones = np.linspace(0.04, 0.25, 10)

    bls = lc_limpia.to_periodogram(
        method="bls",
        period=periodos,
        duration=duraciones,
    )

    potencias = np.asarray(bls.power.value, dtype=float)
    potencias_validas = potencias[np.isfinite(potencias)]
    potencia_max = float(bls.max_power.value)
    mediana = float(np.median(potencias_validas))
    desvio = float(np.std(potencias_validas))
    sde_bls = (potencia_max - mediana) / desvio if desvio > 0 else 0.0

    profundidad = float(bls.depth_at_max_power.value)

    return {
        "periodo_dias": round(float(bls.period_at_max_power.value), 6),
        "duracion_horas": round(float(bls.duration_at_max_power.value * 24.0), 3),
        "t0_btjd": round(float(bls.transit_time_at_max_power.value), 6),
        "profundidad_transito": round(profundidad, 6),
        "profundidad_ppm": round(profundidad * 1_000_000.0, 1),
        "sde_bls": round(sde_bls, 2),
    }


def consultar_exoplanet_archive(
    id_estrella: str,
    timeout: int = 15,
) -> list[dict[str, Any]] | None:
    """
    Consulta en modo SOLO LECTURA el NASA Exoplanet Archive (`pscomppars`)
    para ver si la estrella ya tiene planetas confirmados registrados.

    Si hay error de red o timeout devuelve `None` para que el pipeline no falle
    y deje constancia explícita (`sin_conexion_a_nasa_archive`).
    """
    tic_seguro = id_estrella.replace("'", "")
    consulta = (
        "select hostname, pl_name, tic_id, pl_orbper, pl_trandep "
        f"from pscomppars where tic_id='{tic_seguro}'"
    )
    try:
        resp = requests.get(
            NASA_TAP_URL,
            params={"query": consulta, "format": "json"},
            timeout=timeout,
        )
        resp.raise_for_status()
        datos = resp.json()
        return datos if isinstance(datos, list) else []
    except Exception:  # noqa: BLE001 — degradación limpia si falla la red
        return None


def emparejar_planeta_nasa(
    periodo_dias: float,
    registros_nasa: list[dict[str, Any]] | None,
    tolerancia_rel: float = 0.05,
) -> dict[str, str | float]:
    """
    Compara el período detectado por BLS con los planetas confirmados devueltos
    por el NASA Exoplanet Archive.

    Es puramente informativo: NUNCA cambia `estado_verificacion`.
    También detecta múltiplos/mitades simples (0.5x o 2x) porque BLS a veces
    elige un armónico cuando hay ruido o pocos tránsitos.
    """
    if registros_nasa is None:
        return {
            "nasa_archivo_consultado": "error_red",
            "nasa_planetas_conocidos": "",
            "nasa_periodo_ref_dias": "",
            "nasa_profundidad_ref_pct": "",
            "nasa_nota_cruce": "sin_conexion_a_nasa_archive",
        }

    if len(registros_nasa) == 0:
        return {
            "nasa_archivo_consultado": "si",
            "nasa_planetas_conocidos": "",
            "nasa_periodo_ref_dias": "",
            "nasa_profundidad_ref_pct": "",
            "nasa_nota_cruce": "sin_planeta_confirmado_en_archivo",
        }

    nombres = sorted({str(r.get("pl_name", "")).strip() for r in registros_nasa if r.get("pl_name")})
    mejor_fila: dict[str, Any] | None = None
    mejor_error_rel = float("inf")
    tipo_coincidencia = ""

    for r in registros_nasa:
        p_ref = r.get("pl_orbper")
        if p_ref is None:
            continue
        p_ref_f = float(p_ref)
        if p_ref_f <= 0:
            continue

        err_directo = abs(periodo_dias - p_ref_f) / p_ref_f
        err_mitad = abs(periodo_dias - 0.5 * p_ref_f) / (0.5 * p_ref_f)
        err_doble = abs(periodo_dias - 2.0 * p_ref_f) / (2.0 * p_ref_f)

        if err_directo <= tolerancia_rel and err_directo < mejor_error_rel:
            mejor_error_rel = err_directo
            mejor_fila = r
            tipo_coincidencia = "coincide_en_periodo_con_planeta_confirmado"
        elif min(err_mitad, err_doble) <= tolerancia_rel and not tipo_coincidencia.startswith("coincide_en_periodo"):
            err_arm = min(err_mitad, err_doble)
            if err_arm < mejor_error_rel:
                mejor_error_rel = err_arm
                mejor_fila = r
                tipo_coincidencia = "coincide_con_multiplo_o_mitad_del_periodo"

    if mejor_fila is not None:
        p_ref_out = round(float(mejor_fila["pl_orbper"]), 6)
        prof_ref = mejor_fila.get("pl_trandep")
        prof_ref_out: str | float = round(float(prof_ref), 5) if prof_ref is not None else ""
        nota_cruce = f"{tipo_coincidencia}:{mejor_fila.get('pl_name', '')}"
    else:
        p_ref_out = ""
        prof_ref_out = ""
        nota_cruce = "estrella_con_planeta_pero_otro_periodo"

    return {
        "nasa_archivo_consultado": "si",
        "nasa_planetas_conocidos": "; ".join(nombres),
        "nasa_periodo_ref_dias": p_ref_out,
        "nasa_profundidad_ref_pct": prof_ref_out,
        "nasa_nota_cruce": nota_cruce,
    }


def analizar_registro(
    registro: dict[str, Any],
    consultar_nasa: bool = True,
) -> dict[str, Any]:
    """
    Ejecuta limpieza + detección sobre una entrada del manifiesto, cruza en
    solo lectura con el NASA Exoplanet Archive (si `consultar_nasa=True`) y
    arma la fila auditable para `candidatos.csv`.
    """
    ruta_fits = Path(registro["archivo_local"])
    if not ruta_fits.exists():
        raise FileNotFoundError(f"Archivo local no encontrado: {ruta_fits}")

    lc_cruda = lk.read(str(ruta_fits))
    lc_limpia = limpiar_curva(lc_cruda)
    metricas = buscar_transito_bls(lc_limpia)

    if consultar_nasa:
        registros_nasa = consultar_exoplanet_archive(registro["id_estrella"])
        cruce_nasa = emparejar_planeta_nasa(metricas["periodo_dias"], registros_nasa)
    else:
        cruce_nasa = {
            "nasa_archivo_consultado": "omitido",
            "nasa_planetas_conocidos": "",
            "nasa_periodo_ref_dias": "",
            "nasa_profundidad_ref_pct": "",
            "nasa_nota_cruce": "consulta_omitida",
        }

    # Nota meramente descriptiva para ayudar al triaje humano (nunca confirma planetas)
    if metricas["sde_bls"] < 7.0:
        nota = "senal_debil_sde_bajo_posible_ruido"
    else:
        nota = "senal_periodica_detectada_contrastar_con_nasa_exoplanet_archive"

    return {
        "id_estrella": registro["id_estrella"],
        "mision": registro.get("mision", "TESS"),
        "sector": registro.get("sector", "desconocido"),
        "periodo_dias": metricas["periodo_dias"],
        "duracion_horas": metricas["duracion_horas"],
        "t0_btjd": metricas["t0_btjd"],
        "profundidad_transito": metricas["profundidad_transito"],
        "profundidad_ppm": metricas["profundidad_ppm"],
        "sde_bls": metricas["sde_bls"],
        "fuente": registro.get("fuente", "desconocida"),
        "url_fuente": registro.get("url_fuente", ""),
        "fecha_descarga": registro.get("fecha_descarga", ""),
        "fecha_analisis": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "archivo_local": registro["archivo_local"],
        **cruce_nasa,
        "estado_verificacion": ESTADO_INICIAL,
        "notas_auditoria": nota,
    }


def exportar_csv(filas: list[dict[str, Any]], ruta_csv: Path) -> None:
    """Guarda la tabla de candidatos auditables en UTF-8 con encabezado explícito."""
    with ruta_csv.open("w", newline="", encoding="utf-8") as archivo:
        escritor = csv.DictWriter(archivo, fieldnames=COLUMNAS_CSV, lineterminator="\n")
        escritor.writeheader()
        escritor.writerows(filas)
    print(f"\nCSV auditable exportado en: {ruta_csv} ({len(filas)} fila(s)).")


def main() -> None:
    """Orquesta el análisis de todas las curvas registradas en el manifiesto local."""
    config = cargar_configuracion()
    print("=== tess-transit-hunter | Etapa 2: detector.py ===", flush=True)

    manifiesto = cargar_manifiesto(config["manifest_path"])
    print(f"Curvas en manifiesto: {len(manifiesto)}\n", flush=True)

    candidatos: list[dict[str, Any]] = []
    errores: list[tuple[str, str]] = []

    for registro in manifiesto:
        etiqueta = f"{registro['id_estrella']} (sector {registro.get('sector', '?')})"
        print(f"[{etiqueta}] Analizando {registro['archivo_local']}...", flush=True)
        try:
            fila = analizar_registro(registro)
            candidatos.append(fila)
            print(
                f"  [OK] P={fila['periodo_dias']} d | "
                f"prof={fila['profundidad_transito'] * 100:.3f}% ({fila['profundidad_ppm']} ppm) | "
                f"dur={fila['duracion_horas']} h | SDE={fila['sde_bls']} | "
                f"NASA={fila['nasa_nota_cruce']} | "
                f"estado={fila['estado_verificacion']}",
                flush=True,
            )
        except Exception as exc:  # noqa: BLE001 — aislamos fallos por archivo
            print(f"  [ERROR] Falló {etiqueta}: {exc}", flush=True)
            errores.append((etiqueta, str(exc)))

    if candidatos:
        exportar_csv(candidatos, config["csv_path"])

    print("\n=== Resumen de análisis ===")
    print(f"Analizadas OK  : {len(candidatos)}")
    print(f"Con error      : {len(errores)}")
    for item, detalle in errores:
        print(f"  - {item}: {detalle}")
    print(
        "\nRecordatorio: ninguna señal es un planeta confirmado hasta contrastarla\n"
        "con inspección visual (app.py) y el NASA Exoplanet Archive."
    )


if __name__ == "__main__":
    main()
