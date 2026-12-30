"""
Pruebas unitarias offline para la Etapa 1 (`batch_fetcher.py`) y la Etapa 2
(`feature_extractor.py`) del pipeline de eventos raros.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import lightkurve as lk
import numpy as np
import pandas as pd

SRC_DIR = Path(__file__).resolve().parent.parent / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

import batch_fetcher  # noqa: E402
import feature_extractor  # noqa: E402


def _curva_base(duracion_dias: float = 10.0, paso_min: float = 2.0) -> tuple[np.ndarray, np.ndarray]:
    rng = np.random.default_rng(7)
    tiempo = np.arange(0.0, duracion_dias, paso_min / (24.0 * 60.0))
    flujo = 1.0 + rng.normal(0.0, 0.0003, size=tiempo.size)
    return tiempo, flujo


def test_normalizar_tic_id_y_filtro_toi() -> None:
    assert batch_fetcher.normalizar_tic_id("TIC 100100827") == "100100827"
    assert batch_fetcher.normalizar_tic_id("100100827.0") == "100100827"

    df = pd.DataFrame(
        {
            "TICID": [100, 101, 102, 103, 104],
            "Tmag": [2.1, 8.5, 7.2, 12.1, 9.0],
            "RA": [9.0, 10.0, 11.0, 12.0, 13.0],
            "Dec": [-19.0, -20.0, -21.0, -22.0, -23.0],
        }
    )
    estrellas, resumen = batch_fetcher.filtrar_estrellas_sector_df(
        df_sector=df,
        sector=2,
        batch_size=10,
        tmag_min=6.0,
        tmag_max=10.0,
        exclusiones={"102"},
        excluir_conocidos=True,
    )
    ids = [e["tic_id"] for e in estrellas]
    assert ids == ["101", "104"]  # 100 saturada (<6), 102 TOI, 103 débil (>10)
    assert resumen["excluidas_toi_o_confirmados"] == 1
    assert all(e["es_toi_conocido"] is False for e in estrellas)

    estrellas_off, resumen_off = batch_fetcher.filtrar_estrellas_sector_df(
        df_sector=df,
        sector=2,
        batch_size=10,
        offset=1,
        tmag_min=6.0,
        tmag_max=10.0,
        exclusiones={"102"},
        excluir_conocidos=True,
    )
    assert [e["tic_id"] for e in estrellas_off] == ["104"]
    assert resumen_off["offset_aplicado"] == 1


def test_limpiar_y_normalizar_quita_picos_superiores_pero_conserva_caida() -> None:
    tiempo, flujo = _curva_base()
    # Inyectamos pico hacia arriba (rayo cósmico), NaN y caída profunda hacia abajo
    flujo[100] = 1.25
    flujo[200] = np.nan
    caida = (tiempo >= 4.0) & (tiempo <= 4.3)
    flujo[caida] -= 0.02

    lc = lk.LightCurve(time=tiempo, flux=flujo * 1000.0)
    t_limpio, f_limpio = feature_extractor.limpiar_y_normalizar(lc)

    assert np.all(np.isfinite(f_limpio))
    assert np.max(f_limpio) < 1.05
    assert np.min(f_limpio) < 0.985


def test_monotransit_simetrico_da_asimetria_cercana_a_cero() -> None:
    tiempo, flujo = _curva_base()
    t0 = 5.0
    mitad = 0.25  # 6 h bajada + 6 h subida (simétrico en V/triángulo suave)
    dist = np.abs(tiempo - t0)
    en_evento = dist < mitad
    flujo[en_evento] -= 0.015 * (1.0 - dist[en_evento] / mitad)

    lc = lk.LightCurve(time=tiempo, flux=flujo)
    feats = feature_extractor.extraer_features(
        {"tic_id": "999001", "sector": 2, "tmag": 8.5, "es_toi_conocido": False, "lightcurve": lc}
    )

    assert abs(feats["t_evento_btjd"] - t0) < 0.05
    assert feats["profundidad_relativa"] > 0.012
    assert abs(feats["indice_asimetria_bajada_subida"]) < 0.15
    assert feats["skewness"] < -2.0
    assert feats["kurtosis"] > 10.0
    assert feats["cerca_de_hueco"] is False


def test_exocometa_bajada_rapida_subida_lenta_da_asimetria_positiva() -> None:
    tiempo, flujo = _curva_base()
    t0 = 4.5
    dur_bajada = 0.08  # ~1.9 horas
    dur_subida = 0.45  # ~10.8 horas (cola larga de polvo)

    bajada = (tiempo >= t0 - dur_bajada) & (tiempo < t0)
    subida = (tiempo >= t0) & (tiempo <= t0 + dur_subida)
    flujo[bajada] -= 0.015 * ((tiempo[bajada] - (t0 - dur_bajada)) / dur_bajada)
    flujo[subida] -= 0.015 * (1.0 - (tiempo[subida] - t0) / dur_subida)

    lc = lk.LightCurve(time=tiempo, flux=flujo)
    feats = feature_extractor.extraer_features(
        {"tic_id": "999002", "sector": 2, "tmag": 9.1, "es_toi_conocido": False, "lightcurve": lc}
    )

    assert feats["indice_asimetria_bajada_subida"] > 0.45
    assert feats["dur_subida_horas"] > feats["dur_bajada_horas"] * 2.5


def test_perfil_invertido_bajada_lenta_subida_rapida_da_asimetria_negativa() -> None:
    tiempo, flujo = _curva_base()
    t0 = 5.5
    dur_bajada = 0.45
    dur_subida = 0.08

    bajada = (tiempo >= t0 - dur_bajada) & (tiempo < t0)
    subida = (tiempo >= t0) & (tiempo <= t0 + dur_subida)
    flujo[bajada] -= 0.015 * ((tiempo[bajada] - (t0 - dur_bajada)) / dur_bajada)
    flujo[subida] -= 0.015 * (1.0 - (tiempo[subida] - t0) / dur_subida)

    lc = lk.LightCurve(time=tiempo, flux=flujo)
    feats = feature_extractor.extraer_features(
        {"tic_id": "999003", "sector": 2, "tmag": 9.1, "es_toi_conocido": False, "lightcurve": lc}
    )

    assert feats["indice_asimetria_bajada_subida"] < -0.45


def test_evento_pegado_a_hueco_marca_flag_y_asimetria_nan() -> None:
    tiempo, flujo = _curva_base()
    # Creamos un hueco artificial entre t=4.95 y t=5.40 (> 0.1 d)
    mascara_datos = (tiempo < 4.95) | (tiempo > 5.40)
    tiempo = tiempo[mascara_datos]
    flujo = flujo[mascara_datos]

    # Caída justo antes del hueco (truncada del lado derecho)
    en_evento = (tiempo >= 4.70) & (tiempo < 4.95)
    flujo[en_evento] -= 0.02 * ((tiempo[en_evento] - 4.70) / 0.25)

    lc = lk.LightCurve(time=tiempo, flux=flujo)
    feats = feature_extractor.extraer_features(
        {"tic_id": "999004", "sector": 2, "tmag": 8.0, "es_toi_conocido": False, "lightcurve": lc},
        recortar_bordes_dias=0.0,
    )

    assert feats["cerca_de_hueco"] is True
    assert math.isnan(feats["indice_asimetria_bajada_subida"])


def test_recortar_bordes_elimina_rampa_inicio() -> None:
    tiempo, flujo = _curva_base(duracion_dias=10.0)
    # Rampa profunda falsa en los primeros 90 min (similar a BTJD 1354.108 en S02)
    flujo[tiempo < 0.06] -= 0.03
    # Monotránsito real más leve en el medio del sector
    flujo[np.abs(tiempo - 5.0) <= 0.12] -= 0.012

    lc = lk.LightCurve(time=tiempo, flux=flujo)
    feats = feature_extractor.extraer_features(
        {"tic_id": "999005", "sector": 2, "tmag": 8.5, "es_toi_conocido": False, "lightcurve": lc}
    )

    # Con el recorte de 6 h por defecto debe ignorar la rampa de t=0 y detectar t=5.0
    assert abs(feats["t_evento_btjd"] - 5.0) < 0.05
    assert feats["num_eventos_similares"] == 1
    assert feats["es_evento_repetitivo"] is False


def test_contar_eventos_similares_distingue_unico_de_repetitivo() -> None:
    # Monotránsito único
    t_unico, f_unico = _curva_base(duracion_dias=12.0)
    en_unico = np.abs(t_unico - 6.0) <= 0.12
    f_unico[en_unico] -= 0.015
    feats_unico = feature_extractor.extraer_features(
        {"tic_id": "999010", "sector": 2, "tmag": 8.2, "es_toi_conocido": False, "lightcurve": lk.LightCurve(time=t_unico, flux=f_unico)}
    )
    assert feats_unico["num_eventos_similares"] == 1
    assert feats_unico["es_evento_repetitivo"] is False
    assert math.isnan(feats_unico["separacion_min_eventos_dias"])

    # Júpiter caliente / binaria eclipsante con caídas cada ~1.0 día
    t_rep, f_rep = _curva_base(duracion_dias=10.0)
    for t0 in (1.5, 2.5, 3.5, 4.5, 5.5, 6.5):
        f_rep[np.abs(t_rep - t0) <= 0.05] -= 0.012
    feats_rep = feature_extractor.extraer_features(
        {"tic_id": "999011", "sector": 2, "tmag": 8.2, "es_toi_conocido": False, "lightcurve": lk.LightCurve(time=t_rep, flux=f_rep)}
    )
    assert feats_rep["num_eventos_similares"] == 6
    assert feats_rep["es_evento_repetitivo"] is True
    assert abs(feats_rep["separacion_min_eventos_dias"] - 1.0) < 0.05

    # Binaria eclipsante con eclipse secundario desigual (40% primario + 18% secundario)
    t_eb, f_eb = _curva_base(duracion_dias=18.0)
    f_eb[np.abs(t_eb - 5.0) <= 0.15] -= 0.40
    f_eb[np.abs(t_eb - 14.0) <= 0.15] -= 0.18
    feats_eb = feature_extractor.extraer_features(
        {"tic_id": "999012", "sector": 2, "tmag": 8.0, "es_toi_conocido": False, "lightcurve": lk.LightCurve(time=t_eb, flux=f_eb)}
    )
    assert feats_eb["num_eventos_similares"] == 2
    assert feats_eb["es_evento_repetitivo"] is True
    assert abs(feats_eb["separacion_min_eventos_dias"] - 9.0) < 0.1


def test_parsear_indice_curl_sector() -> None:
    muestra = """#!/bin/sh
curl -C - -L -o tess2018234235059-s0002-0000000100100827-0121-s_lc.fits https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/tess2018234235059-s0002-0000000100100827-0121-s_lc.fits
curl -C - -L -o tess2018234235059-s0002-0000000055499945-0121-s_lc.fits https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/tess2018234235059-s0002-0000000055499945-0121-s_lc.fits
"""
    indice = batch_fetcher.parsear_indice_curl_sector(muestra)
    assert set(indice.keys()) == {"100100827", "55499945"}
    assert indice["100100827"].startswith("https://mast.stsci.edu/api/v0.1/Download/file/")


def test_iterar_lote_concurrente(monkeypatch) -> None:
    def _fake_download(objetivo, timeout_seg=45, urls_sector=None):
        tic = str(objetivo["tic_id"])
        if tic == "fail":
            raise RuntimeError("error simulado")
        if tic == "empty":
            return None
        return {"tic_id": tic, "sector": 2, "lightcurve": [1, 2, 3]}

    monkeypatch.setattr(batch_fetcher, "descargar_curva_pdcsap_en_memoria", _fake_download)
    estrellas = [
        {"tic_id": str(i), "sector": 2, "tmag": 8.0} for i in range(10)
    ] + [
        {"tic_id": "fail", "sector": 2, "tmag": 8.0},
        {"tic_id": "empty", "sector": 2, "tmag": 8.0},
    ]

    items_seq = list(batch_fetcher.iterar_lote_en_memoria(estrellas, max_workers=1))
    items_par = list(batch_fetcher.iterar_lote_en_memoria(estrellas, max_workers=4))
    assert {x["tic_id"] for x in items_seq} == {str(i) for i in range(10)}
    assert {x["tic_id"] for x in items_par} == {str(i) for i in range(10)}


def test_metrica_fondo_sap_bkg_distingue_artefacto_de_eclipse_real() -> None:
    rng = np.random.default_rng(42)
    tiempo, flujo = _curva_base(duracion_dias=10.0)
    t0 = 5.0
    flujo[np.abs(tiempo - t0) <= 0.08] -= 0.015

    # 1. Pico positivo agudo en sap_bkg (asteroide / reflejo tipo TIC-43364525) -> VETO
    bkg_pico = 2500.0 + rng.normal(0.0, 5.0, size=tiempo.size)
    bkg_pico[np.abs(tiempo - t0) <= 0.04] += 170.0
    lc_pico = lk.LightCurve(time=tiempo, flux=flujo)
    lc_pico["sap_bkg"] = bkg_pico
    res_pico = feature_extractor.calcular_metrica_fondo_sap_bkg(lc_pico, t_evento=t0, duracion_horas=3.0)
    assert res_pico["sap_bkg_z_pos"] > 20.0
    assert res_pico["posible_artefacto_fondo"] is True

    # 2. Loma/pico curvo de luz dispersa (tipo TIC-89545255 / TIC-350027679) -> VETO
    bkg_loma = 2000.0 + rng.normal(0.0, 6.0, size=tiempo.size)
    bkg_loma += 180.0 * np.exp(-0.5 * ((tiempo - t0) / 0.12) ** 2)
    lc_loma = lk.LightCurve(time=tiempo, flux=flujo)
    lc_loma["sap_bkg"] = bkg_loma
    res_loma = feature_extractor.calcular_metrica_fondo_sap_bkg(lc_loma, t_evento=t0, duracion_horas=3.0)
    assert res_loma["sap_bkg_z_pos"] > 20.0
    assert res_loma["posible_artefacto_fondo"] is True

    # 3. Pendiente lineal lisa de luz dispersa (tipo TIC-279949020 S03 / TIC-3815360 S30) -> NO VETA
    bkg_pendiente = 2100.0 + 1200.0 * (tiempo - t0) + rng.normal(0.0, 6.0, size=tiempo.size)
    lc_pend = lk.LightCurve(time=tiempo, flux=flujo)
    lc_pend["sap_bkg"] = bkg_pendiente
    res_pend = feature_extractor.calcular_metrica_fondo_sap_bkg(lc_pend, t_evento=t0, duracion_horas=3.0)
    assert res_pend["sap_bkg_z_pos"] < 5.0
    assert res_pend["posible_artefacto_fondo"] is False

    # 4. Muesca negativa PSF propia de eclipse real profundo (tipo TIC-69911347) -> NO VETA
    bkg_real = 2600.0 + rng.normal(0.0, 5.0, size=tiempo.size)
    bkg_real[np.abs(tiempo - t0) <= 0.08] -= 35.0
    lc_real = lk.LightCurve(time=tiempo, flux=flujo)
    lc_real["sap_bkg"] = bkg_real
    res_real = feature_extractor.calcular_metrica_fondo_sap_bkg(lc_real, t_evento=t0, duracion_horas=3.0)
    assert res_real["sap_bkg_z_pos"] < 5.0
    assert res_real["posible_artefacto_fondo"] is False

    # 5. Curva sin columna sap_bkg -> NaN y NO veta
    lc_sin = lk.LightCurve(time=tiempo, flux=flujo)
    res_sin = feature_extractor.calcular_metrica_fondo_sap_bkg(lc_sin, t_evento=t0, duracion_horas=3.0)
    assert math.isnan(res_sin["sap_bkg_z_pos"])
    assert res_sin["posible_artefacto_fondo"] is False
