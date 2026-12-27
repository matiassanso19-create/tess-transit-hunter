"""
Pruebas automatizadas (offline y determinísticas) para `tess-transit-hunter`.

Cubren:
- Utilidades de nombres y trazabilidad de `fetcher.py`.
- Limpieza de ruido y detección BLS sobre una curva sintética conocida.
- Cruce de solo lectura contra resultados simulados del NASA Exoplanet Archive.
- Contrato de columnas auditables y estado inicial `pendiente_revision_humana`.
- Utilidades de lectura/escritura y URL TAP de `app.py`.
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

import lightkurve as lk
import numpy as np
import pandas as pd

SRC_DIR = Path(__file__).resolve().parent.parent / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

import app  # noqa: E402
import detector  # noqa: E402
import fetcher  # noqa: E402


def _crear_curva_sintetica(
    periodo_dias: float = 2.0,
    duracion_dias: float = 0.12,
    profundidad: float = 0.01,
    t0: float = 0.5,
) -> lk.LightCurve:
    """Genera una curva sintética de ~14 días con tránsitos en caja, deriva suave y un outlier."""
    rng = np.random.default_rng(42)
    tiempo = np.arange(0.0, 14.0, 1.0 / 288.0)  # cadencia cada 5 minutos
    tendencia = 1.0 + 0.002 * np.sin(2.0 * np.pi * tiempo / 7.0)
    ruido = rng.normal(0.0, 0.0004, size=tiempo.size)
    flujo = tendencia + ruido

    # Inyectamos tránsitos periódicos con forma de caja
    fase = ((tiempo - t0 + 0.5 * periodo_dias) % periodo_dias) - 0.5 * periodo_dias
    en_transito = np.abs(fase) <= (0.5 * duracion_dias)
    flujo[en_transito] -= profundidad

    # Inyectamos un pico hacia arriba (rayo cósmico) y un NaN para validar limpieza
    flujo[50] = 1.15
    flujo[120] = np.nan

    return lk.LightCurve(time=tiempo, flux=flujo)


def test_normalizar_nombre_archivo() -> None:
    assert fetcher.normalizar_nombre_archivo("TIC 100100827", 2) == "TIC_100100827_sector_02.fits"
    assert fetcher.normalizar_nombre_archivo("TIC 123", "desconocido") == "TIC_123_sector_desconocido.fits"


def test_limpiar_curva_elimina_nan_y_pico_superior_pero_conserva_transito() -> None:
    lc_sint = _crear_curva_sintetica(profundidad=0.015)
    lc_limpia = detector.limpiar_curva(lc_sint)

    flujo = np.asarray(lc_limpia.flux.value, dtype=float)
    assert np.all(np.isfinite(flujo))
    assert np.max(flujo) < 1.05  # el pico artificial de 1.15 debe haber sido eliminado
    assert np.min(flujo) < 0.99  # el tránsito profundo real debe seguir presente


def test_buscar_transito_bls_recupera_periodo_y_profundidad() -> None:
    periodo_real = 2.0
    prof_real = 0.01
    lc_limpia = detector.limpiar_curva(
        _crear_curva_sintetica(periodo_dias=periodo_real, profundidad=prof_real)
    )
    res = detector.buscar_transito_bls(lc_limpia)

    assert abs(res["periodo_dias"] - periodo_real) < 0.03
    assert abs(res["profundidad_transito"] - prof_real) < 0.0025
    assert res["sde_bls"] > 7.0


def test_emparejar_planeta_nasa_casos_principales() -> None:
    # Error de red -> degradación limpia sin inventar datos
    sin_red = detector.emparejar_planeta_nasa(0.94, None)
    assert sin_red["nasa_archivo_consultado"] == "error_red"
    assert sin_red["nasa_nota_cruce"] == "sin_conexion_a_nasa_archive"

    # Estrella sin planetas confirmados
    vacio = detector.emparejar_planeta_nasa(3.2, [])
    assert vacio["nasa_archivo_consultado"] == "si"
    assert vacio["nasa_nota_cruce"] == "sin_planeta_confirmado_en_archivo"

    # Coincidencia directa en período
    registros = [{"pl_name": "WASP-18 b", "pl_orbper": 0.941452, "pl_trandep": 1.041}]
    match = detector.emparejar_planeta_nasa(0.9402, registros)
    assert match["nasa_planetas_conocidos"] == "WASP-18 b"
    assert match["nasa_nota_cruce"].startswith("coincide_en_periodo_con_planeta_confirmado:")

    # Coincidencia en mitad de período (armónico común en BLS)
    mitad = detector.emparejar_planeta_nasa(0.4705, registros)
    assert mitad["nasa_nota_cruce"].startswith("coincide_con_multiplo_o_mitad_del_periodo:")

    # Otro período distinto
    distinto = detector.emparejar_planeta_nasa(5.5, registros)
    assert distinto["nasa_nota_cruce"] == "estrella_con_planeta_pero_otro_periodo"


def test_exportar_y_cargar_csv_auditable(tmp_path: Path) -> None:
    ruta_csv = tmp_path / "candidatos.csv"
    fila = {col: "" for col in detector.COLUMNAS_CSV}
    fila.update(
        {
            "id_estrella": "TIC 100100827",
            "mision": "TESS",
            "sector": 2,
            "periodo_dias": 0.940209,
            "profundidad_transito": 0.008265,
            "fuente": "NASA/MAST TESS (vía lightkurve)",
            "fecha_descarga": "2026-12-27T13:49:38+00:00",
            "estado_verificacion": detector.ESTADO_INICIAL,
        }
    )
    detector.exportar_csv([fila], ruta_csv)

    # Validamos encabezado exacto y saltos de línea LF
    contenido = ruta_csv.read_bytes()
    assert b"\r\n" not in contenido
    with ruta_csv.open(encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        assert reader.fieldnames == detector.COLUMNAS_CSV
        filas = list(reader)
        assert len(filas) == 1
        assert filas[0]["estado_verificacion"] == "pendiente_revision_humana"

    # Validamos compatibilidad con `app.cargar_candidatos` y `app.guardar_candidatos`
    df = app.cargar_candidatos(ruta_csv)
    assert isinstance(df, pd.DataFrame)
    assert df.at[0, "notas_auditoria"] == ""
    df.at[0, "estado_verificacion"] = "candidata_prometedora"
    app.guardar_candidatos(df, ruta_csv)
    df2 = app.cargar_candidatos(ruta_csv)
    assert df2.at[0, "estado_verificacion"] == "candidata_prometedora"


def test_construir_url_consulta_nasa() -> None:
    url = app.construir_url_consulta_nasa("TIC 100100827")
    assert url.startswith("https://exoplanetarchive.ipac.caltech.edu/TAP/sync?")
    assert "TIC%20100100827" in url
