"""
Módulo 1: batch_fetcher.py
--------------------------
Consulta un lote acotado de estrellas brillantes de un sector específico de la
misión TESS, excluye DE ENTRADA cualquier estrella ya catalogada como TOI o
exoplaneta confirmado en el NASA Exoplanet Archive, y descarga las curvas de
luz corregidas (`PDCSAP_FLUX`) EN MEMORIA usando `lightkurve`.

Enfoque anti-caja negra y ahorro de disco:
- El filtrado de TOIs/confirmados se hace con dos consultas globales TAP JSON
  (no una por estrella) y se guarda un caché liviano fechado en
  `data/processed/cache_exclusiones_nasa.json`.
- La lista de estrellas brillantes del sector sale del índice oficial de listas
  de cadencia de 2 minutos publicado por MIT/NASA (`tess.mit.edu`), ordenada
  por brillo (`Tmag` ascendente) antes de tocar MAST.
- Las curvas se entregan mediante un generador (`yield`): solo UNA curva vive
  en RAM a la vez y no se escriben `.fits` en `data/raw/` salvo cuando
  `anomaly_detector.py` decida persistir el Top N anómalo.
"""

from __future__ import annotations

import argparse
import io
import json
import os
import re
import tempfile
from collections.abc import Iterator
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from datetime import datetime, timezone
from pathlib import Path
from typing import Any
from urllib.parse import quote, urljoin

import lightkurve as lk
import pandas as pd
import requests
from astroquery.mast import Observations, conf as mast_conf
from astroquery.mast.discovery_portal import PortalAPI
from dotenv import load_dotenv

NASA_TAP_URL = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
MIT_TARGET_LISTS_INDEX = "https://tess.mit.edu/public/target_lists/target_lists.html"
STSCI_CURL_BASE = "https://archive.stsci.edu/missions/tess/download_scripts/sector"
MAST_DOWNLOAD_BASE = "https://mast.stsci.edu/api/v0.1/Download/file?uri="


def normalizar_tic_id(valor: Any) -> str:
    """
    Convierte cualquier variante ('TIC 100100827', 100100827, '100100827.0')
    a una cadena limpia de solo dígitos para cruzar catálogos sin errores.
    """
    texto = str(valor).strip()
    coincidencia = re.search(r"(\d+)", texto)
    return coincidencia.group(1) if coincidencia else ""


def configurar_timeout_mast(timeout_seg: int) -> None:
    """
    Fija un timeout explícito en astroquery/MAST.
    Astroquery copia `600` s al importarse en `PortalAPI` y en la conexión
    interna de `Observations`, por eso lo aplicamos en los tres lugares.
    """
    mast_conf.timeout = timeout_seg
    PortalAPI.TIMEOUT = timeout_seg
    if hasattr(Observations, "_portal_api_connection"):
        Observations._portal_api_connection.TIMEOUT = timeout_seg


def cargar_configuracion() -> dict[str, Any]:
    """Lee parámetros del pipeline desde `.env` (o valores por defecto seguros)."""
    load_dotenv()

    raw_dir = Path(os.getenv("DATA_RAW_DIR", "data/raw"))
    processed_dir = Path(os.getenv("DATA_PROCESSED_DIR", "data/processed"))
    cache_path = Path(
        os.getenv("NASA_CACHE_PATH", str(processed_dir / "cache_exclusiones_nasa.json"))
    )
    processed_dir.mkdir(parents=True, exist_ok=True)
    cache_path.parent.mkdir(parents=True, exist_ok=True)

    return {
        "raw_dir": raw_dir,
        "processed_dir": processed_dir,
        "cache_path": cache_path,
        "sector": int(os.getenv("TESS_SECTOR", "2")),
        "batch_size": int(os.getenv("BATCH_SIZE", "250")),
        "batch_offset": int(os.getenv("BATCH_OFFSET", "0")),
        "tmag_min": float(os.getenv("TMAG_MIN", "6.0")),
        "tmag_max": float(os.getenv("TMAG_MAX", "10.0")),
        "excluir_conocidos": os.getenv("EXCLUIR_CONOCIDOS", "true").strip().lower()
        in {"1", "true", "si", "sí", "yes"},
        "mast_timeout": int(os.getenv("MAST_TIMEOUT_SEG", "45")),
        "max_workers": max(1, int(os.getenv("MAX_WORKERS", "6"))),
    }


def _consultar_tap_json(consulta: str, timeout: int = 30) -> list[dict[str, Any]]:
    """Ejecuta una consulta TAP SQL de solo lectura en el NASA Exoplanet Archive."""
    respuesta = requests.get(
        NASA_TAP_URL,
        params={"query": consulta, "format": "json"},
        timeout=timeout,
    )
    respuesta.raise_for_status()
    datos = respuesta.json()
    if not isinstance(datos, list):
        raise ValueError("La respuesta TAP de NASA no tuvo formato de lista JSON.")
    return datos


def cargar_o_actualizar_exclusiones_nasa(
    cache_path: Path,
    forzar_actualizacion: bool = False,
    timeout: int = 30,
) -> tuple[set[str], dict[str, Any]]:
    """
    Construye (o reutiliza si es del mismo día UTC) el conjunto de `TIC ID` a
    excluir antes de descargar curvas:
      1. Tabla `toi` (todos los TESS Objects of Interest catalogados).
      2. Tabla `pscomppars` (todos los exoplanetas confirmados con `tic_id`).

    Devuelve `(set_tic_excluidos, resumen_auditoria)`.
    """
    hoy_utc = datetime.now(timezone.utc).date().isoformat()

    if not forzar_actualizacion and cache_path.exists():
        try:
            cache = json.loads(cache_path.read_text(encoding="utf-8"))
            fecha_cache = str(cache.get("fecha_actualizacion_utc", ""))
            if fecha_cache.startswith(hoy_utc) and isinstance(cache.get("tic_ids_excluidos"), list):
                tic_set = {normalizar_tic_id(t) for t in cache["tic_ids_excluidos"] if t}
                tic_set.discard("")
                return tic_set, {
                    "origen": "cache_local",
                    "fecha_actualizacion_utc": fecha_cache,
                    "total_toi_unicos": cache.get("total_toi_unicos", 0),
                    "total_confirmados_unicos": cache.get("total_confirmados_unicos", 0),
                    "total_excluidos_unicos": len(tic_set),
                }
        except (json.JSONDecodeError, OSError):
            pass  # Si el caché está dañado, se reconstruye desde NASA

    filas_toi = _consultar_tap_json(
        "select distinct tid from toi where tid is not null",
        timeout=timeout,
    )
    filas_ps = _consultar_tap_json(
        "select distinct tic_id from pscomppars where tic_id is not null",
        timeout=timeout,
    )

    toi_set = {normalizar_tic_id(f.get("tid", "")) for f in filas_toi}
    toi_set.discard("")
    ps_set = {normalizar_tic_id(f.get("tic_id", "")) for f in filas_ps}
    ps_set.discard("")
    excluidos = toi_set | ps_set

    fecha_utc = datetime.now(timezone.utc).isoformat(timespec="seconds")
    payload = {
        "fecha_actualizacion_utc": fecha_utc,
        "fuentes": [
            f"{NASA_TAP_URL} (tabla: toi)",
            f"{NASA_TAP_URL} (tabla: pscomppars)",
        ],
        "total_toi_unicos": len(toi_set),
        "total_confirmados_unicos": len(ps_set),
        "total_excluidos_unicos": len(excluidos),
        "tic_ids_excluidos": sorted(excluidos, key=lambda x: int(x) if x.isdigit() else 0),
    }
    cache_path.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")

    return excluidos, {
        "origen": "nasa_tap_en_vivo",
        "fecha_actualizacion_utc": fecha_utc,
        "total_toi_unicos": len(toi_set),
        "total_confirmados_unicos": len(ps_set),
        "total_excluidos_unicos": len(excluidos),
    }


def resolver_url_lista_sector_mit(sector: int, timeout: int = 20) -> str:
    """
    Busca la URL oficial del CSV de estrellas de cadencia de 2 minutos para un
    sector dado en la página de MIT/NASA TESS. Si no logra parsear el índice,
    usa la convención estándar `all_targets_S{sector:03d}_v1.csv`.
    """
    patron_csv = re.compile(rf'href=["\']([^"\']*all_targets_S{sector:03d}[^"\']*\.csv)["\']', re.I)
    try:
        resp = requests.get(MIT_TARGET_LISTS_INDEX, timeout=timeout)
        resp.raise_for_status()
        match = patron_csv.search(resp.text)
        if match:
            return urljoin(MIT_TARGET_LISTS_INDEX, match.group(1))
    except requests.RequestException:
        pass
    return f"https://tess.mit.edu/wp-content/uploads/all_targets_S{sector:03d}_v1.csv"


def filtrar_estrellas_sector_df(
    df_sector: pd.DataFrame,
    sector: int,
    batch_size: int,
    tmag_max: float,
    exclusiones: set[str],
    tmag_min: float = 0.0,
    offset: int = 0,
    excluir_conocidos: bool = True,
    fuente_lista: str = "",
) -> tuple[list[dict[str, Any]], dict[str, int]]:
    """
    Filtra un DataFrame de estrellas de un sector de TESS por rango de
    magnitud (`tmag_min <= Tmag <= tmag_max`), excluye `TOIs`/planetas
    confirmados y toma el segmento `[offset : offset + batch_size]`.
    Función pura y testeable sin acceso a red.
    """
    df = df_sector.copy()
    df["tic_id_limpio"] = df["TICID"].map(normalizar_tic_id)
    df["Tmag"] = pd.to_numeric(df["Tmag"], errors="coerce")
    df = df[(df["tic_id_limpio"] != "") & df["Tmag"].notna()]
    df = df[(df["Tmag"] >= tmag_min) & (df["Tmag"] <= tmag_max)].drop_duplicates(
        subset=["tic_id_limpio"]
    )
    df = df.sort_values("Tmag", ascending=True)  # estrellas más brillantes primero

    total_tras_tmag = int(len(df))
    df["es_toi_conocido"] = df["tic_id_limpio"].isin(exclusiones)
    excluidas_por_catalogo = int(df["es_toi_conocido"].sum())

    if excluir_conocidos:
        df = df[~df["es_toi_conocido"]]

    inicio = max(0, int(offset))
    df_lote = df.iloc[inicio : inicio + batch_size]
    estrellas: list[dict[str, Any]] = []
    for _, fila in df_lote.iterrows():
        estrellas.append(
            {
                "tic_id": str(fila["tic_id_limpio"]),
                "sector": int(sector),
                "tmag": round(float(fila["Tmag"]), 3),
                "ra": float(fila["RA"]) if "RA" in fila and pd.notna(fila["RA"]) else None,
                "dec": float(fila["Dec"]) if "Dec" in fila and pd.notna(fila["Dec"]) else None,
                "es_toi_conocido": bool(fila["es_toi_conocido"]),
                "fuente_lista": fuente_lista,
            }
        )

    resumen = {
        "total_candidatas_tmag": total_tras_tmag,
        "excluidas_toi_o_confirmados": excluidas_por_catalogo,
        "offset_aplicado": inicio,
        "seleccionadas_en_lote": len(estrellas),
    }
    return estrellas, resumen


def obtener_lista_estrellas_sector(
    sector: int,
    batch_size: int,
    tmag_max: float,
    exclusiones: set[str],
    tmag_min: float = 0.0,
    offset: int = 0,
    excluir_conocidos: bool = True,
    timeout: int = 30,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """
    Descarga la lista oficial de objetivos del sector desde MIT/NASA y aplica
    el filtro de brillo, el filtro previo de TOIs/confirmados y el offset.
    """
    url_csv = resolver_url_lista_sector_mit(sector, timeout=timeout)
    resp = requests.get(url_csv, timeout=timeout)
    resp.raise_for_status()

    df_sector = pd.read_csv(io.StringIO(resp.text), comment="#")
    estrellas, resumen = filtrar_estrellas_sector_df(
        df_sector=df_sector,
        sector=sector,
        batch_size=batch_size,
        tmag_max=tmag_max,
        exclusiones=exclusiones,
        tmag_min=tmag_min,
        offset=offset,
        excluir_conocidos=excluir_conocidos,
        fuente_lista=url_csv,
    )
    resumen["url_lista_sector"] = url_csv
    return estrellas, resumen


def extraer_url_mast(fila_busqueda: lk.SearchResult) -> tuple[str, str]:
    """Construye una URL pública auditable a partir del `dataURI` de MAST."""
    tabla = fila_busqueda.table
    if "dataURI" in tabla.colnames:
        mast_uri = str(tabla["dataURI"][0])
        return mast_uri, f"{MAST_DOWNLOAD_BASE}{quote(mast_uri, safe=':/')}"
    if "dataURL" in tabla.colnames:
        url = str(tabla["dataURL"][0])
        return url, url
    obs_id = str(tabla["obs_id"][0]) if "obs_id" in tabla.colnames else "desconocido"
    return obs_id, f"https://mast.stsci.edu/portal/Mashup/Clients/Mast/Portal.html (obs_id={obs_id})"


def parsear_indice_curl_sector(texto_script: str) -> dict[str, str]:
    """
    Extrae un diccionario `{tic_id: url_descarga_fits}` desde el script oficial
    de descarga masiva de STScI (`tesscurl_sector_{sector}_lc.sh`).

    Ventaja: evita llamar a la API de búsqueda `Mast.Caom.Filtered` estrella por
    estrella (que suele demorar o dar timeout) y mantiene `sap_bkg` intacto.
    """
    patron = re.compile(
        r"-s\d{4}-0*(\d+)-\d+-[^-]+_lc\.fits\s+(https://\S+_lc\.fits)",
        re.IGNORECASE,
    )
    indice: dict[str, str] = {}
    for linea in texto_script.splitlines():
        coincidencia = patron.search(linea)
        if coincidencia:
            tic_id, url = coincidencia.group(1), coincidencia.group(2)
            indice.setdefault(tic_id, url)
    return indice


def obtener_indice_urls_sector(sector: int, timeout: int = 30) -> dict[str, str]:
    """
    Descarga el índice oficial de URLs `.fits` de curvas de 2 min de un sector
    de TESS (~3 MB, ~1–2 s). Si falla, devuelve `{}` para usar el respaldo por
    `lightkurve.search_lightcurve`.
    """
    url_script = f"{STSCI_CURL_BASE}/tesscurl_sector_{sector}_lc.sh"
    try:
        resp = requests.get(url_script, timeout=timeout)
        resp.raise_for_status()
        return parsear_indice_curl_sector(resp.text)
    except requests.RequestException:
        return {}


def _leer_fits_bytes_en_memoria(contenido: bytes, flux_column: str = "pdcsap_flux") -> lk.LightCurve:
    """
    Lee bytes de un FITS TESS usando un archivo temporal auto-eliminado.
    (Necesario porque `lightkurve` 2.6 espera un path string al abrir TESS.)
    """
    with tempfile.TemporaryDirectory() as tmpdir:
        ruta_tmp = Path(tmpdir) / "tess_stream_lc.fits"
        ruta_tmp.write_bytes(contenido)
        return lk.read(str(ruta_tmp), flux_column=flux_column)


def descargar_curva_pdcsap_en_memoria(
    objetivo: dict[str, Any],
    timeout_seg: int = 45,
    urls_sector: dict[str, str] | None = None,
) -> dict[str, Any] | None:
    """
    Descarga en memoria la curva de luz corregida `PDCSAP_FLUX` (pipeline SPOC,
    cadencia de 2 min) para una estrella y sector específicos.

    - **Ruta rápida (recomendada):** si `urls_sector` contiene la URL directa
      oficial de STScI, baja el FITS por HTTP (~0.7 s) sin consultar la API de
      búsqueda `Mast.Caom.Filtered`.
    - **Respaldo automático:** si no está en el índice, usa
      `lightkurve.search_lightcurve`.
    """
    tic_id = str(objetivo["tic_id"])
    sector = int(objetivo["sector"])
    url_directa = urls_sector.get(tic_id) if urls_sector else None

    if url_directa:
        resp = requests.get(url_directa, timeout=timeout_seg)
        resp.raise_for_status()
        lc_raw = _leer_fits_bytes_en_memoria(resp.content, flux_column="pdcsap_flux")
        mast_uri = url_directa.split("uri=", 1)[-1] if "uri=" in url_directa else url_directa
        return {
            "tic_id": tic_id,
            "sector": int(lc_raw.meta.get("SECTOR", sector)),
            "tmag": objetivo.get("tmag"),
            "es_toi_conocido": bool(objetivo.get("es_toi_conocido", False)),
            "fuente": "NASA/STScI TESS SPOC PDCSAP_FLUX (descarga directa)",
            "mast_uri": mast_uri,
            "url_fuente": url_directa,
            "lightcurve": lc_raw,
        }

    configurar_timeout_mast(timeout_seg)
    resultados = lk.search_lightcurve(
        f"TIC {tic_id}",
        mission="TESS",
        sector=sector,
        author="SPOC",
        exptime=120,
    )
    if len(resultados) == 0:
        return None

    fila = resultados[0]
    lc_raw = fila.download(flux_column="pdcsap_flux")
    if lc_raw is None:
        return None

    mast_uri, url_fuente = extraer_url_mast(fila)
    return {
        "tic_id": tic_id,
        "sector": int(lc_raw.meta.get("SECTOR", sector)),
        "tmag": objetivo.get("tmag"),
        "es_toi_conocido": bool(objetivo.get("es_toi_conocido", False)),
        "fuente": "NASA/MAST TESS SPOC PDCSAP_FLUX (vía lightkurve)",
        "mast_uri": mast_uri,
        "url_fuente": url_fuente,
        "lightcurve": lc_raw,
    }


def guardar_curva_fits(
    registro_curva: dict[str, Any],
    carpeta_raw: Path,
    timeout_seg: int = 45,
) -> Path:
    """
    Guarda en `data/raw/` el `.fits` de una estrella (solo Top N).
    Si existe URL directa oficial de MAST/STScI, descarga el FITS original
    completo para preservar columnas extra de auditoría como `sap_bkg`.
    """
    carpeta_raw.mkdir(parents=True, exist_ok=True)
    tic_id = registro_curva["tic_id"]
    sector = int(registro_curva["sector"])
    ruta = carpeta_raw / f"TIC_{tic_id}_sector_{sector:02d}.fits"

    url = str(registro_curva.get("url_fuente", ""))
    if url.startswith("https://mast.stsci.edu/api/v0.1/Download/file"):
        resp = requests.get(url, timeout=timeout_seg)
        resp.raise_for_status()
        ruta.write_bytes(resp.content)
        return ruta

    registro_curva["lightcurve"].to_fits(path=str(ruta), overwrite=True)
    return ruta


def iterar_lote_en_memoria(
    estrellas: list[dict[str, Any]],
    timeout_seg: int = 45,
    urls_sector: dict[str, str] | None = None,
    max_workers: int = 1,
) -> Iterator[dict[str, Any]]:
    """
    Generador que descarga y entrega curvas de luz una a una (`yield`) para
    mantener bajo el uso de RAM.

    Con `max_workers > 1` usa una ventana deslizante acotada en
    `ThreadPoolExecutor`: como máximo `max_workers` descargas viven en vuelo a
    la vez (acelerando ~4–5× sin cargar todo el lote en memoria).
    """
    total = len(estrellas)
    if total == 0:
        return

    workers = max(1, int(max_workers))
    if workers == 1:
        for idx, objetivo in enumerate(estrellas, start=1):
            tic = objetivo["tic_id"]
            sector = objetivo["sector"]
            print(f"  [{idx}/{total}] TIC {tic} (S{sector:02d}, Tmag={objetivo['tmag']})...", flush=True)
            try:
                item = descargar_curva_pdcsap_en_memoria(
                    objetivo,
                    timeout_seg=timeout_seg,
                    urls_sector=urls_sector,
                )
                if item is None:
                    print("    [!] Sin producto SPOC/120s disponible.", flush=True)
                    continue
                print(f"    [OK] {len(item['lightcurve'])} mediciones en memoria (PDCSAP_FLUX).", flush=True)
                yield item
            except Exception as exc:  # noqa: BLE001 — aislamos fallos por estrella
                print(f"    [ERROR] Falló TIC {tic}: {exc}", flush=True)
        return

    # Ventana deslizante acotada: solo `workers` curvas en memoria al mismo tiempo
    pendientes_iter = iter(enumerate(estrellas, start=1))
    completadas = 0
    with ThreadPoolExecutor(max_workers=workers) as executor:
        en_vuelo = {}
        for _ in range(min(workers, total)):
            idx, objetivo = next(pendientes_iter)
            fut = executor.submit(
                descargar_curva_pdcsap_en_memoria,
                objetivo,
                timeout_seg=timeout_seg,
                urls_sector=urls_sector,
            )
            en_vuelo[fut] = (idx, objetivo)

        while en_vuelo:
            listos, _ = wait(en_vuelo.keys(), return_when=FIRST_COMPLETED)
            for fut in listos:
                idx, objetivo = en_vuelo.pop(fut)
                completadas += 1
                tic = objetivo["tic_id"]
                sector = objetivo["sector"]

                # Reponemos inmediatamente el siguiente objetivo para no frenar el pool
                siguiente = next(pendientes_iter, None)
                if siguiente is not None:
                    s_idx, s_obj = siguiente
                    s_fut = executor.submit(
                        descargar_curva_pdcsap_en_memoria,
                        s_obj,
                        timeout_seg=timeout_seg,
                        urls_sector=urls_sector,
                    )
                    en_vuelo[s_fut] = (s_idx, s_obj)

                try:
                    item = fut.result()
                    if item is None:
                        print(f"  [{completadas}/{total}] TIC {tic} (S{sector:02d}) -> sin producto.", flush=True)
                        continue
                    if completadas == 1 or completadas % 25 == 0 or completadas == total:
                        print(
                            f"  [{completadas}/{total}] TIC {tic} (S{sector:02d}, "
                            f"Tmag={objetivo['tmag']}) OK ({len(item['lightcurve'])} pts).",
                            flush=True,
                        )
                    yield item
                except Exception as exc:  # noqa: BLE001 — aislamos fallos por estrella
                    print(f"  [{completadas}/{total}] [ERROR] TIC {tic}: {exc}", flush=True)


def parsear_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Etapa 1: selecciona estrellas sin TOI de un sector TESS y descarga PDCSAP_FLUX en memoria."
    )
    parser.add_argument("--sector", type=int, default=None, help="Sector de TESS (ej. 2).")
    parser.add_argument("--batch-size", type=int, default=None, help="Cantidad máxima de estrellas del lote.")
    parser.add_argument("--offset", type=int, default=None, help="Cantidad inicial de estrellas a saltar (para barrer tandas sucesivas).")
    parser.add_argument("--tmag-min", type=float, default=None, help="Magnitud TESS mínima (evita estrellas saturadas).")
    parser.add_argument("--tmag-max", type=float, default=None, help="Magnitud TESS máxima (brillo mínimo).")
    parser.add_argument("--workers", type=int, default=None, help="Cantidad de hilos concurrentes (default 6).")
    parser.add_argument(
        "--incluir-conocidos",
        action="store_true",
        help="Desactiva la exclusión de TOIs/confirmados (útil para pruebas de control).",
    )
    parser.add_argument(
        "--actualizar-cache",
        action="store_true",
        help="Fuerza la descarga fresca de TOIs y confirmados desde NASA Exoplanet Archive.",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Solo arma y muestra la lista filtrada sin consultar MAST.",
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
    workers = max(1, args.workers if args.workers is not None else config["max_workers"])
    excluir_conocidos = False if args.incluir_conocidos else config["excluir_conocidos"]

    print("=== tess-transit-hunter | Etapa 1: batch_fetcher.py ===", flush=True)
    print(f"Sector TESS       : {sector}", flush=True)
    print(f"Lote / offset     : {batch_size} estrellas (offset={offset}) / {tmag_min} <= Tmag <= {tmag_max}", flush=True)
    print(f"Workers / excluir : {workers} hilo(s) / excluir_conocidos={excluir_conocidos}", flush=True)

    exclusiones, info_nasa = cargar_o_actualizar_exclusiones_nasa(
        cache_path=config["cache_path"],
        forzar_actualizacion=args.actualizar_cache,
    )
    print(
        f"Exclusiones NASA  : {info_nasa['total_excluidos_unicos']} TIC IDs únicos "
        f"(TOIs={info_nasa['total_toi_unicos']}, confirmados={info_nasa['total_confirmados_unicos']}, "
        f"origen={info_nasa['origen']})",
        flush=True,
    )

    estrellas, info_sector = obtener_lista_estrellas_sector(
        sector=sector,
        batch_size=batch_size,
        offset=offset,
        tmag_min=tmag_min,
        tmag_max=tmag_max,
        exclusiones=exclusiones,
        excluir_conocidos=excluir_conocidos,
    )
    print(f"Lista MIT/NASA    : {info_sector['url_lista_sector']}", flush=True)
    print(
        f"Filtrado sector   : {info_sector['total_candidatas_tmag']} con {tmag_min} <= Tmag <= {tmag_max} | "
        f"{info_sector['excluidas_toi_o_confirmados']} excluidas por catálogo NASA | "
        f"{info_sector['seleccionadas_en_lote']} seleccionadas en lote\n",
        flush=True,
    )

    if args.dry_run:
        print("Primeras 10 estrellas del lote (--dry-run):")
        for e in estrellas[:10]:
            print(f"  - TIC {e['tic_id']:>10} | Tmag={e['tmag']:.2f} | es_toi_conocido={e['es_toi_conocido']}")
        return

    urls_sector = obtener_indice_urls_sector(sector=sector)
    print(f"Índice STScI      : {len(urls_sector)} URLs directas de curvas 2-min cargadas", flush=True)

    ok = 0
    for _item in iterar_lote_en_memoria(
        estrellas,
        timeout_seg=config["mast_timeout"],
        urls_sector=urls_sector,
        max_workers=workers,
    ):
        ok += 1

    print(f"\n=== Resumen batch_fetcher ===")
    print(f"Curvas leídas en memoria OK : {ok} / {len(estrellas)}")
    print("Nota: no se guardó ningún .fits en data/raw/ (solo el Top N se guarda en Etapa 3).")


if __name__ == "__main__":
    main()
