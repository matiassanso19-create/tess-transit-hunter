"""
Módulo 1: fetcher.py
--------------------
Descarga curvas de luz públicas de la misión TESS (NASA / MAST) usando
`lightkurve`, guarda los archivos `.fits` localmente en `data/raw/` y registra
un manifiesto JSON con los metadatos de trazabilidad de cada descarga.

Enfoque anti-caja negra:
- No detecta planetas ni limpia datos todavía: su única responsabilidad es
  bajar datos confiables y dejar constancia exacta de su origen.
- Todo registro queda marcado con `estado_verificacion = "pendiente_revision_humana"`.
"""

from __future__ import annotations

import json
import os
from datetime import datetime, timezone
from pathlib import Path
from typing import Any
from urllib.parse import quote

import lightkurve as lk
from astroquery.mast import Observations, conf as mast_conf
from astroquery.mast.discovery_portal import PortalAPI
from dotenv import load_dotenv

# Constantes por defecto si no existe un archivo .env
TARGETS_POR_DEFECTO = [
    "TIC 100100827",  # WASP-18 (Júpiter caliente, tránsito muy profundo para pruebas)
    "TIC 261136679",  # Pi Mensae (primer exoplaneta confirmado por TESS)
    "TIC 410153553",  # LHS 3844 (planeta rocoso de período ultracorto)
    "TIC 150428135",  # TOI-700 (sistema multiplanetario conocido)
]

ESTADO_INICIAL = "pendiente_revision_humana"
NOMBRE_MANIFIESTO = "manifiesto_descargas.json"
MAST_DOWNLOAD_BASE = "https://mast.stsci.edu/api/v0.1/Download/file?uri="


def cargar_configuracion() -> dict[str, Any]:
    """
    Lee variables desde `.env` (si existe) y devuelve un diccionario de
    configuración con valores por defecto seguros.
    """
    load_dotenv()

    raw_dir = Path(os.getenv("DATA_RAW_DIR", "data/raw"))
    author = os.getenv("TESS_AUTHOR", "SPOC").strip()
    exptime = int(os.getenv("TESS_EXPTIME", "120"))
    mast_timeout = int(os.getenv("MAST_TIMEOUT_SEG", "45"))

    # Evita que una consulta lenta a MAST quede colgada 10 minutos (default=600 s).
    # Astroquery copia el valor al importar el módulo, por eso lo aplicamos también
    # sobre PortalAPI y la conexión activa de Observations.
    mast_conf.timeout = mast_timeout
    PortalAPI.TIMEOUT = mast_timeout
    if hasattr(Observations, "_portal_api_connection"):
        Observations._portal_api_connection.TIMEOUT = mast_timeout

    targets_env = os.getenv("DEFAULT_TARGETS", "").strip()
    if targets_env:
        targets = [t.strip() for t in targets_env.split(",") if t.strip()]
    else:
        targets = TARGETS_POR_DEFECTO.copy()

    # Creamos la carpeta de destino si aún no existe
    raw_dir.mkdir(parents=True, exist_ok=True)

    return {
        "raw_dir": raw_dir,
        "author": author,
        "exptime": exptime,
        "mast_timeout": mast_timeout,
        "targets": targets,
        "manifest_path": raw_dir / NOMBRE_MANIFIESTO,
    }


def buscar_curva_tess(
    id_estrella: str,
    author: str,
    exptime: int,
) -> lk.SearchResult | None:
    """
    Consulta el archivo MAST de la NASA para una estrella específica.

    - `mission="TESS"`: restringe la búsqueda al satélite TESS.
    - `author="SPOC"`: prioriza el pipeline oficial de NASA/MIT (Science
      Processing Operations Center), que ya viene calibrado en flujo.
    - `exptime=120`: pide cadencia de 2 minutos (ideal para resolver tránsitos).

    Para esta primera etapa elegimos solo el primer sector disponible (`[0]`)
    para mantener las descargas rápidas y predecibles.
    """
    print(f"  -> Buscando {id_estrella} (TESS, autor={author}, exptime={exptime}s)...")
    resultados = lk.search_lightcurve(
        id_estrella,
        mission="TESS",
        author=author,
        exptime=exptime,
    )

    if len(resultados) == 0:
        print(f"  [!] No se encontraron curvas SPOC/{exptime}s para {id_estrella}.")
        return None

    print(f"  -> {len(resultados)} sector(es) disponible(s). Se toma el primero.")
    return resultados[0]


def extraer_info_fuente(fila_busqueda: lk.SearchResult) -> tuple[str, str]:
    """
    Obtiene el identificador interno (`dataURI` de MAST) y construye una URL
    pública verificable de descarga directa para auditar el origen del dato.
    """
    tabla = fila_busqueda.table
    mast_uri = ""

    if "dataURI" in tabla.colnames:
        mast_uri = str(tabla["dataURI"][0])
    elif "dataURL" in tabla.colnames:
        url_directa = str(tabla["dataURL"][0])
        return url_directa, url_directa

    if mast_uri:
        url_publica = f"{MAST_DOWNLOAD_BASE}{quote(mast_uri, safe=':/')}"
        return mast_uri, url_publica

    # Respaldo explícito si MAST no devolviera dataURI en la tabla
    obs_id = str(tabla["obs_id"][0]) if "obs_id" in tabla.colnames else "desconocido"
    return obs_id, f"https://mast.stsci.edu/portal/Mashup/Clients/Mast/Portal.html (obs_id={obs_id})"


def normalizar_nombre_archivo(id_estrella: str, sector: int | str) -> str:
    """
    Genera un nombre de archivo seguro y legible.
    Ejemplo: 'TIC 100100827', sector 2 -> 'TIC_100100827_sector_02.fits'
    """
    id_limpio = id_estrella.replace(" ", "_")
    if isinstance(sector, int):
        return f"{id_limpio}_sector_{sector:02d}.fits"
    return f"{id_limpio}_sector_{sector}.fits"


def descargar_y_guardar(
    fila_busqueda: lk.SearchResult,
    id_estrella: str,
    carpeta_salida: Path,
    author: str,
    exptime: int,
) -> dict[str, Any]:
    """
    Descarga la curva de luz seleccionada, la guarda en formato estándar `.fits`
    dentro de `data/raw/` y devuelve un diccionario con todos los metadatos
    necesarios para trazabilidad y auditoría posterior.
    """
    lc = fila_busqueda.download()
    if lc is None:
        raise RuntimeError(f"MAST devolvió una descarga vacía para {id_estrella}.")

    # Leemos el sector desde la cabecera del archivo FITS de TESS
    sector = lc.meta.get("SECTOR", "desconocido")
    mision = str(lc.meta.get("MISSION", "TESS"))
    nombre_archivo = normalizar_nombre_archivo(id_estrella, sector)
    ruta_fits = carpeta_salida / nombre_archivo

    # Guardamos la curva cruda localmente (sin modificar ni limpiar valores todavía)
    lc.to_fits(path=str(ruta_fits), overwrite=True)

    fecha_descarga_utc = datetime.now(timezone.utc).isoformat(timespec="seconds")
    mast_uri, url_fuente = extraer_info_fuente(fila_busqueda)

    tamano_mb = ruta_fits.stat().st_size / (1024 * 1024)
    print(f"  [OK] Guardado: {ruta_fits} ({tamano_mb:.2f} MB, {len(lc)} mediciones)")

    return {
        "id_estrella": id_estrella,
        "mision": mision,
        "sector": sector,
        "autor_pipeline": author,
        "cadencia_seg": exptime,
        "fecha_descarga": fecha_descarga_utc,
        "fuente": "NASA/MAST TESS (vía lightkurve)",
        "mast_uri": mast_uri,
        "url_fuente": url_fuente,
        "archivo_local": str(ruta_fits.as_posix()),
        "num_puntos": int(len(lc)),
        "estado_verificacion": ESTADO_INICIAL,
    }


def guardar_manifiesto(registros_nuevos: list[dict[str, Any]], ruta_manifiesto: Path) -> None:
    """
    Actualiza `data/raw/manifiesto_descargas.json` conservando descargas previas.
    La clave única por registro es (id_estrella, sector), así re-ejecutar el
    script actualiza la fecha/metadata sin duplicar filas.
    """
    indice: dict[str, dict[str, Any]] = {}

    if ruta_manifiesto.exists():
        try:
            existentes = json.loads(ruta_manifiesto.read_text(encoding="utf-8"))
            for item in existentes:
                clave = f"{item['id_estrella']}|{item['sector']}"
                indice[clave] = item
        except (json.JSONDecodeError, KeyError) as exc:
            print(f"[!] Manifiesto previo ilegible ({exc}). Se creará uno nuevo.")

    for item in registros_nuevos:
        clave = f"{item['id_estrella']}|{item['sector']}"
        indice[clave] = item

    lista_ordenada = sorted(indice.values(), key=lambda x: (x["id_estrella"], str(x["sector"])))
    ruta_manifiesto.write_text(
        json.dumps(lista_ordenada, indent=2, ensure_ascii=False),
        encoding="utf-8",
    )
    print(f"\nManifiesto actualizado en: {ruta_manifiesto} ({len(lista_ordenada)} registro(s) total).")


def main() -> None:
    """Orquesta la descarga de la lista chica de estrellas de prueba."""
    config = cargar_configuracion()
    print("=== tess-transit-hunter | Etapa 1: fetcher.py ===", flush=True)
    print(f"Carpeta destino : {config['raw_dir']}", flush=True)
    print(f"Pipeline / cad. : {config['author']} / {config['exptime']}s", flush=True)
    print(f"Timeout MAST    : {config['mast_timeout']}s", flush=True)
    print(f"Estrellas ({len(config['targets'])})   : {', '.join(config['targets'])}\n", flush=True)

    registros: list[dict[str, Any]] = []
    errores: list[tuple[str, str]] = []

    for id_estrella in config["targets"]:
        print(f"[{id_estrella}]", flush=True)
        try:
            fila = buscar_curva_tess(
                id_estrella=id_estrella,
                author=config["author"],
                exptime=config["exptime"],
            )
            if fila is None:
                errores.append((id_estrella, "Sin resultados disponibles para estos filtros."))
                continue

            metadata = descargar_y_guardar(
                fila_busqueda=fila,
                id_estrella=id_estrella,
                carpeta_salida=config["raw_dir"],
                author=config["author"],
                exptime=config["exptime"],
            )
            registros.append(metadata)
        except Exception as exc:  # noqa: BLE001 — aislamos fallos de red/MAST por estrella
            print(f"  [ERROR] Falló {id_estrella}: {exc}")
            errores.append((id_estrella, str(exc)))

    if registros:
        guardar_manifiesto(registros, config["manifest_path"])

    print("\n=== Resumen de ejecución ===")
    print(f"Descargadas OK : {len(registros)}")
    print(f"Con error/vacía: {len(errores)}")
    for estrella, detalle in errores:
        print(f"  - {estrella}: {detalle}")


if __name__ == "__main__":
    main()
