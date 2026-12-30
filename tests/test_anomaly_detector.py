"""
Pruebas unitarias offline para la Etapa 3 (`anomaly_detector.py`).
"""

from __future__ import annotations

import sys
from pathlib import Path

import lightkurve as lk
import numpy as np
import pandas as pd

SRC_DIR = Path(__file__).resolve().parent.parent / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

import anomaly_detector  # noqa: E402
import feature_extractor  # noqa: E402


def _hacer_curva(tipo: str, seed: int) -> lk.LightCurve:
    rng = np.random.default_rng(seed)
    tiempo = np.arange(0.0, 12.0, 2.0 / (24.0 * 60.0))
    flujo = 1.0 + rng.normal(0.0, 0.0003, size=tiempo.size)
    sap_bkg = 100.0 + rng.normal(0.0, 1.5, size=tiempo.size)

    if tipo == "exocometa":
        t0 = 6.0
        bajada = (tiempo >= t0 - 0.08) & (tiempo < t0)
        subida = (tiempo >= t0) & (tiempo <= t0 + 0.50)
        flujo[bajada] -= 0.025 * ((tiempo[bajada] - (t0 - 0.08)) / 0.08)
        flujo[subida] -= 0.025 * (1.0 - (tiempo[subida] - t0) / 0.50)
    elif tipo == "monotransit":
        t0 = 5.5
        dist = np.abs(tiempo - t0)
        en_ev = dist <= 0.18
        flujo[en_ev] -= 0.018

    lc = lk.LightCurve(time=tiempo, flux=flujo)
    lc["sap_bkg"] = sap_bkg
    return lc


def test_isolation_forest_rankea_eventos_raros_arriba_y_respeta_columnas(tmp_path: Path) -> None:
    filas = []
    # 18 estrellas tranquilas (ruido gaussiano) + 2 eventos raros bien marcados
    for i in range(18):
        lc = _hacer_curva("normal", seed=100 + i)
        filas.append(
            feature_extractor.extraer_features(
                {"tic_id": str(1000 + i), "sector": 2, "tmag": 9.0, "es_toi_conocido": False, "lightcurve": lc}
            )
        )
    # Exocometa y monotránsito sintéticos
    filas.append(
        feature_extractor.extraer_features(
            {"tic_id": "9001", "sector": 2, "tmag": 8.4, "es_toi_conocido": False, "lightcurve": _hacer_curva("exocometa", 1)}
        )
    )
    filas.append(
        feature_extractor.extraer_features(
            {"tic_id": "9002", "sector": 2, "tmag": 8.2, "es_toi_conocido": False, "lightcurve": _hacer_curva("monotransit", 2)}
        )
    )
    # Confirmamos que NaN en asimetría no rompe IsolationForest y se preserva en el CSV
    filas[0]["indice_asimetria_bajada_subida"] = float("nan")

    df = anomaly_detector.puntuar_anomalias(filas)
    assert list(df.columns) == anomaly_detector.COLUMNAS_CSV
    assert (df["estado_verificacion"] == "pendiente_revision_humana").all()

    # Ambos eventos raros deben aparecer dentro del Top 3
    top3 = set(df.head(3)["tic_id"].astype(str))
    assert {"9001", "9002"}.issubset(top3)

    # El NaN original debe seguir siendo NaN en el DataFrame (no imputado en la salida)
    fila_nan = df[df["tic_id"] == "1000"].iloc[0]
    assert pd.isna(fila_nan["indice_asimetria_bajada_subida"])

    # Exportación LF válida
    csv_path = tmp_path / "monotransits_candidatos.csv"
    anomaly_detector.exportar_csv(df, csv_path)
    assert b"\r\n" not in csv_path.read_bytes()


def test_generar_grafico_y_bitacora_siguen_convencion(tmp_path: Path) -> None:
    lc = _hacer_curva("exocometa", seed=77)
    feats = feature_extractor.extraer_features(
        {"tic_id": "777001", "sector": 2, "tmag": 8.1, "es_toi_conocido": False, "lightcurve": lc}
    )
    df = anomaly_detector.puntuar_anomalias([feats])
    fila = df.iloc[0]

    ruta_png = anomaly_detector.generar_grafico_evento(lc, fila, tmp_path)
    assert ruta_png.name == "TIC-777001_sector02.png"
    assert ruta_png.exists() and ruta_png.stat().st_size > 10_000

    df.at[0, "grafico_reporte"] = str(ruta_png.as_posix())
    ruta_md = anomaly_detector.generar_bitacora_markdown(
        df_top=df,
        sector=2,
        total_procesadas=1,
        reports_dir=tmp_path,
        commit_hash="abc1234",
    )
    texto = ruta_md.read_text(encoding="utf-8")
    assert "TIC-777001" in texto
    assert "abc1234" in texto
    assert "descartado_artefacto" in texto
    assert "pendiente_revision_humana" in texto


def test_filtrar_eventos_repetitivos_excluye_jupiteres_calientes() -> None:
    lc_unico = _hacer_curva("monotransit", seed=10)
    lc_rep = _hacer_curva("normal", seed=11)
    t = np.asarray(lc_rep.time.value, dtype=float)
    f = np.asarray(lc_rep.flux.value, dtype=float)
    for t0 in (2.0, 3.0, 4.0, 5.0):
        f[np.abs(t - t0) <= 0.05] -= 0.015
    lc_rep = lk.LightCurve(time=t, flux=f)

    f_unico = feature_extractor.extraer_features(
        {"tic_id": "8001", "sector": 2, "tmag": 8.5, "es_toi_conocido": False, "lightcurve": lc_unico}
    )
    f_rep = feature_extractor.extraer_features(
        {"tic_id": "8002", "sector": 2, "tmag": 8.5, "es_toi_conocido": False, "lightcurve": lc_rep}
    )

    unicos, repetitivos = anomaly_detector.filtrar_eventos_repetitivos([f_unico, f_rep])
    assert [x["tic_id"] for x in unicos] == ["8001"]
    assert [x["tic_id"] for x in repetitivos] == ["8002"]


def test_marcar_epocas_simultaneas_detecta_sistematica() -> None:
    df = pd.DataFrame(
        {
            "tic_id": ["1", "2", "3", "4"],
            "t_evento_btjd": [1354.11, 1354.12, 1354.10, 1365.50],
        }
    )
    res = anomaly_detector.marcar_epocas_simultaneas(df)
    assert res["posible_evento_simultaneo"].tolist() == [True, True, True, False]


def test_exportar_append_y_progreso_campana(tmp_path: Path) -> None:
    ruta_csv = tmp_path / "monotransits_candidatos.csv"
    f1 = {col: "" for col in anomaly_detector.COLUMNAS_CSV}
    f1.update({"tic_id": "111", "sector": 2, "profundidad_relativa": 0.01})
    f2 = {col: "" for col in anomaly_detector.COLUMNAS_CSV}
    f2.update({"tic_id": "222", "sector": 2, "profundidad_relativa": 0.02})
    anomaly_detector.exportar_csv(pd.DataFrame([f1]), ruta_csv, append=False)
    anomaly_detector.exportar_csv(pd.DataFrame([f1, f2]), ruta_csv, append=True)
    leido = pd.read_csv(ruta_csv, dtype={"tic_id": str})
    assert list(leido["tic_id"]) == ["111", "222"]

    ruta_prog = tmp_path / "progreso_campana.json"
    anomaly_detector.registrar_progreso_campana(
        ruta_prog,
        {"sector": 2, "offset": 0, "batch_size": 250, "escaneadas_ok": 250, "sobrevivientes": 1},
    )
    res2 = anomaly_detector.registrar_progreso_campana(
        ruta_prog,
        {"sector": 2, "offset": 250, "batch_size": 500, "escaneadas_ok": 500, "sobrevivientes": 2},
    )
    assert res2["total_escaneadas_ok"] == 750
    assert res2["cantidad_lotes"] == 2

    cfg = anomaly_detector.cargar_configuracion()
    assert "progress_path" in cfg and "max_prof" in cfg and "max_sap_bkg_z" in cfg


def test_resolver_siguiente_lote_avanza_y_cambia_sector(tmp_path: Path) -> None:
    ruta_prog = tmp_path / "progreso_campana.json"
    # Sin archivo aún -> arranca en sector_inicial=3, offset=0
    assert anomaly_detector.resolver_siguiente_lote(ruta_prog, lambda s: 7854, sector_inicial=3) == (3, 0)

    # Dentro del Sector 3 (quedan estrellas después de 2200)
    anomaly_detector.registrar_progreso_campana(
        ruta_prog,
        {"sector": 3, "offset": 0, "batch_size": 2200, "escaneadas_ok": 2200, "descartadas_sap_bkg": 2},
    )
    assert anomaly_detector.resolver_siguiente_lote(ruta_prog, lambda s: 7854) == (3, 2200)

    # Cuando se termina el Sector 3 -> pasa automáticamente a Sector 4, offset=0
    res = anomaly_detector.registrar_progreso_campana(
        ruta_prog,
        {"sector": 3, "offset": 6200, "batch_size": 1700, "escaneadas_ok": 1654, "descartadas_sap_bkg": 1},
    )
    assert res["total_descartadas_sap_bkg"] == 3
    assert anomaly_detector.resolver_siguiente_lote(ruta_prog, lambda s: 7854) == (4, 0)
