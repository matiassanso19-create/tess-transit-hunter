"""
Módulo 3: app.py
----------------
Interfaz visual simple en Streamlit para auditar a ojo los candidatos
exportados por `detector.py` en `data/processed/candidatos.csv`.

Enfoque anti-caja negra y rigor científico:
- Reutiliza `limpiar_curva` directamente desde `detector.py` para garantizar
  que lo que ves en pantalla sea EXACTAMENTE lo mismo que analizó BLS.
- Permite inspeccionar la curva completa (con marcas de cada tránsito predicho)
  y la curva plegada en fase (para distinguir forma en U, forma en V o ruido).
- Permite actualizar únicamente `estado_verificacion` y `notas_auditoria` en
  `data/processed/candidatos.csv`. Ninguna señal se marca automáticamente como
  planeta confirmado.

Cómo ejecutarlo:
    streamlit run src/app.py
"""

from __future__ import annotations

import os
import sys
from pathlib import Path
from urllib.parse import quote

import lightkurve as lk
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import streamlit as st
from dotenv import load_dotenv

# Aseguramos que `src/` esté en el path para importar `detector.py`
SRC_DIR = Path(__file__).resolve().parent
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from detector import limpiar_curva  # noqa: E402

NOMBRE_CSV = "candidatos.csv"

# Estados controlados para el triaje humano (nunca "confirmado" automático)
ESTADOS_PERMITIDOS = [
    "pendiente_revision_humana",
    "candidata_prometedora",
    "falso_positivo",
    "requiere_mas_sectores",
    "contrastar_nasa_archive",
]


def obtener_ruta_csv() -> Path:
    """Devuelve la ruta al CSV auditable según `.env` (o `data/processed/candidatos.csv`)."""
    load_dotenv()
    processed_dir = Path(os.getenv("DATA_PROCESSED_DIR", "data/processed"))
    return processed_dir / NOMBRE_CSV


def cargar_candidatos(ruta_csv: Path) -> pd.DataFrame:
    """Carga `candidatos.csv` preservando strings vacíos en lugar de convertirlos a NaN."""
    if not ruta_csv.exists():
        raise FileNotFoundError(
            f"No existe {ruta_csv}. Ejecutá primero `python src/fetcher.py` "
            "y `python src/detector.py`."
        )
    return pd.read_csv(ruta_csv, keep_default_na=False)


def guardar_candidatos(df: pd.DataFrame, ruta_csv: Path) -> None:
    """Guarda los cambios de triaje humano en UTF-8 con saltos de línea LF limpios."""
    df.to_csv(ruta_csv, index=False, encoding="utf-8", lineterminator="\n")


def construir_url_consulta_nasa(id_estrella: str) -> str:
    """
    Construye una consulta pública directa (TAP JSON) al NASA Exoplanet Archive
    para verificar si esa estrella ya tiene planetas confirmados registrados.
    """
    tic_seguro = id_estrella.replace("'", "")
    consulta = (
        "select hostname,pl_name,tic_id,pl_orbper,pl_trandep "
        f"from pscomppars where tic_id='{tic_seguro}'"
    )
    return (
        "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?"
        f"query={quote(consulta)}&format=json"
    )


def cargar_y_limpiar_curva(archivo_local: str) -> lk.LightCurve:
    """Lee el archivo `.fits` local y aplica la misma limpieza usada en `detector.py`."""
    ruta = Path(archivo_local)
    if not ruta.exists():
        raise FileNotFoundError(
            f"No se encontró el archivo local '{archivo_local}'. "
            "Corré `python src/fetcher.py` para volver a descargarlo."
        )
    lc_cruda = lk.read(str(ruta))
    return limpiar_curva(lc_cruda)


@st.cache_data(show_spinner="Leyendo y limpiando curva de luz local...")
def cargar_y_limpiar_curva_cache(archivo_local: str) -> tuple[np.ndarray, np.ndarray]:
    """
    Envuelve la lectura/limpieza en caché de Streamlit devolviendo arreglos
    NumPy simples (tiempo en BTJD y flujo normalizado) para que la app responda
    rápido al cambiar de candidata o guardar notas.
    """
    lc_limpia = cargar_y_limpiar_curva(archivo_local)
    tiempo = np.asarray(lc_limpia.time.value, dtype=float)
    flujo = np.asarray(lc_limpia.flux.value, dtype=float)
    return tiempo, flujo


def construir_figura_completa(
    tiempo: np.ndarray,
    flujo: np.ndarray,
    id_estrella: str,
    sector: str,
    periodo_dias: float,
    t0_btjd: float,
) -> plt.Figure:
    """
    Grafica toda la curva de luz limpia del sector y superpone líneas verticales
    discontinuas en cada instante predicho de tránsito (`t0 + k * periodo`).
    Esto permite verificar a ojo si la caída se repite de manera consistente.
    """
    fig, ax = plt.subplots(figsize=(10, 3.6))
    ax.plot(tiempo, flujo, ".", color="#1f4e79", markersize=1.8, alpha=0.55, label="Flujo limpio")

    # Calculamos todos los tránsitos esperados dentro de la ventana observada
    k_min = int(np.floor((np.min(tiempo) - t0_btjd) / periodo_dias))
    k_max = int(np.ceil((np.max(tiempo) - t0_btjd) / periodo_dias))
    etiqueta_agregada = False
    for k in range(k_min, k_max + 1):
        t_transito = t0_btjd + k * periodo_dias
        if np.min(tiempo) <= t_transito <= np.max(tiempo):
            etiqueta = "Tránsito predicho (BLS)" if not etiqueta_agregada else None
            ax.axvline(
                t_transito,
                color="#d9534f",
                linestyle="--",
                linewidth=0.9,
                alpha=0.55,
                label=etiqueta,
            )
            etiqueta_agregada = True

    ax.axhline(1.0, color="#666666", linestyle=":", linewidth=0.9)
    ax.set_title(f"{id_estrella} — Sector {sector} | Curva de luz limpia completa")
    ax.set_xlabel("Tiempo (BTJD)")
    ax.set_ylabel("Brillo relativo normalizado")
    ax.legend(loc="lower right", frameon=True, fontsize=8)
    ax.grid(alpha=0.2)
    fig.tight_layout()
    return fig


def construir_figura_plegada(
    tiempo: np.ndarray,
    flujo: np.ndarray,
    id_estrella: str,
    sector: str,
    periodo_dias: float,
    t0_btjd: float,
    duracion_horas: float,
    profundidad_transito: float,
) -> plt.Figure:
    """
    Pliega la curva en fase centrada en el tránsito (`fase = 0`).

    - Las mediciones crudas (puntos semitransparentes) muestran la dispersión real.
    - La mediana por intervalo (*binned*) resalta la forma del tránsito: una base
      plana en **U** suele ser compatible con un planeta; una **V** muy aguda
      suele alertar sobre una estrella binaria eclipsante (falso positivo común).
    """
    # Fase en el rango [-0.5, +0.5] ciclos orbitales respecto de t0_btjd
    fase = ((tiempo - t0_btjd + 0.5 * periodo_dias) % periodo_dias) / periodo_dias - 0.5
    fase_horas = fase * periodo_dias * 24.0

    # Ventana de zoom alrededor de la caída (mínimo 6 h, máximo 24 h o medio período)
    mitad_ventana_h = min(max(duracion_horas * 3.0, 6.0), min(24.0, periodo_dias * 12.0))
    mascara = np.abs(fase_horas) <= mitad_ventana_h
    x = fase_horas[mascara]
    y = flujo[mascara]

    fig, ax = plt.subplots(figsize=(10, 3.8))
    ax.plot(x, y, ".", color="#7fa6c9", markersize=2.2, alpha=0.35, label="Mediciones individuales")

    # Promedio robusto (mediana) en 35 intervalos para visualizar la forma real
    if len(x) >= 35:
        bordes = np.linspace(-mitad_ventana_h, mitad_ventana_h, 36)
        centros = 0.5 * (bordes[:-1] + bordes[1:])
        medianas = []
        for lo, hi in zip(bordes[:-1], bordes[1:]):
            en_bin = (x >= lo) & (x < hi)
            medianas.append(np.median(y[en_bin]) if np.any(en_bin) else np.nan)
        ax.plot(
            centros,
            medianas,
            "-o",
            color="#c0392b",
            markersize=3.5,
            linewidth=1.6,
            label="Mediana por intervalo (binned)",
        )

    ax.axhline(1.0, color="#555555", linestyle=":", linewidth=0.9, label="Nivel base (1.0)")
    ax.axhline(
        1.0 - profundidad_transito,
        color="#2e8b57",
        linestyle="--",
        linewidth=1.0,
        label=f"Profundidad BLS (-{profundidad_transito * 100:.3f}%)",
    )
    ax.set_xlim(-mitad_ventana_h, mitad_ventana_h)
    ax.set_title(
        f"{id_estrella} — Sector {sector} | Tránsito plegado en fase (P = {periodo_dias:.5f} d)"
    )
    ax.set_xlabel("Tiempo desde el centro del tránsito (horas)")
    ax.set_ylabel("Brillo relativo normalizado")
    ax.legend(loc="lower right", frameon=True, fontsize=8)
    ax.grid(alpha=0.2)
    fig.tight_layout()
    return fig


def main() -> None:
    """Construye la aplicación web de inspección y triaje humano."""
    st.set_page_config(page_title="tess-transit-hunter | Auditoría", layout="wide")
    st.title("tess-transit-hunter — Auditoría visual de candidatos TESS")
    st.info(
        "**Rigor científico:** una caída periódica de brillo NO es un planeta confirmado. "
        "Usá esta vista para revisar la forma y repetitividad del tránsito, descartar "
        "falsos positivos a ojo y contrastar siempre con el NASA Exoplanet Archive."
    )

    ruta_csv = obtener_ruta_csv()
    try:
        df = cargar_candidatos(ruta_csv)
    except Exception as exc:  # noqa: BLE001 — mostramos el error de forma clara en UI
        st.error(str(exc))
        st.stop()

    if df.empty:
        st.warning("El archivo `candidatos.csv` no tiene filas todavía.")
        st.stop()

    # Barra lateral: selector de candidata + resumen de estados
    st.sidebar.header("Selección de candidata")
    opciones = [
        f"{fila['id_estrella']} — Sector {fila['sector']} ({fila['estado_verificacion']})"
        for _, fila in df.iterrows()
    ]
    indice = st.sidebar.selectbox(
        "Elegí una fila para auditar:",
        options=range(len(df)),
        format_func=lambda i: opciones[i],
    )
    st.sidebar.subheader("Resumen de estados")
    st.sidebar.dataframe(
        df["estado_verificacion"].value_counts().rename_axis("estado").reset_index(name="cantidad"),
        hide_index=True,
        width="stretch",
    )

    fila = df.iloc[indice]
    id_estrella = str(fila["id_estrella"])
    sector = str(fila["sector"])
    periodo_dias = float(fila["periodo_dias"])
    duracion_horas = float(fila["duracion_horas"])
    t0_btjd = float(fila["t0_btjd"])
    profundidad = float(fila["profundidad_transito"])
    sde_bls = float(fila["sde_bls"])

    # Métricas principales de la señal
    c1, c2, c3, c4, c5 = st.columns(5)
    c1.metric("Estrella", id_estrella)
    c2.metric("Período", f"{periodo_dias:.5f} d")
    c3.metric("Profundidad", f"{profundidad * 100:.3f}%")
    c4.metric("Duración", f"{duracion_horas:.2f} h")
    c5.metric("SDE (BLS)", f"{sde_bls:.2f}")

    # Metadatos de trazabilidad y enlace al NASA Exoplanet Archive
    with st.expander("Metadatos de origen y verificación externa", expanded=True):
        url_nasa = construir_url_consulta_nasa(id_estrella)
        detalle_nasa = ""
        if "nasa_archivo_consultado" in df.columns:
            detalle_nasa = (
                f"  \n- **Cruce automático NASA Archive (solo lectura):** "
                f"`{fila['nasa_archivo_consultado']}` | "
                f"planetas conocidos: `{fila['nasa_planetas_conocidos'] or 'ninguno'}` | "
                f"período ref.: `{fila['nasa_periodo_ref_dias'] or '—'}` d | "
                f"prof. ref.: `{fila['nasa_profundidad_ref_pct'] or '—'}`% | "
                f"`{fila['nasa_nota_cruce']}`"
            )
        st.markdown(
            f"- **Misión / Sector:** `{fila['mision']}` / sector `{sector}`  \n"
            f"- **Fuente:** {fila['fuente']}  \n"
            f"- **URL directa del dato:** [{fila['url_fuente']}]({fila['url_fuente']})  \n"
            f"- **Fecha de descarga:** `{fila['fecha_descarga']}`  \n"
            f"- **Fecha de análisis:** `{fila['fecha_analisis']}`  \n"
            f"- **Archivo local:** `{fila['archivo_local']}`  \n"
            f"- **Contraste NASA Exoplanet Archive (TAP JSON):** [Consultar {id_estrella}]({url_nasa})"
            f"{detalle_nasa}"
        )

    # Gráficos científicos
    st.subheader("Inspección visual de la curva de luz")
    try:
        tiempo, flujo = cargar_y_limpiar_curva_cache(str(fila["archivo_local"]))

        fig_completa = construir_figura_completa(
            tiempo=tiempo,
            flujo=flujo,
            id_estrella=id_estrella,
            sector=sector,
            periodo_dias=periodo_dias,
            t0_btjd=t0_btjd,
        )
        st.pyplot(fig_completa)
        plt.close(fig_completa)

        fig_plegada = construir_figura_plegada(
            tiempo=tiempo,
            flujo=flujo,
            id_estrella=id_estrella,
            sector=sector,
            periodo_dias=periodo_dias,
            t0_btjd=t0_btjd,
            duracion_horas=duracion_horas,
            profundidad_transito=profundidad,
        )
        st.pyplot(fig_plegada)
        plt.close(fig_plegada)
    except FileNotFoundError as exc:
        st.warning(str(exc))

    # Formulario de triaje humano (actualiza solo estado y notas en el CSV)
    st.subheader("Auditoría humana")
    estado_actual = str(fila["estado_verificacion"])
    indice_estado = (
        ESTADOS_PERMITIDOS.index(estado_actual) if estado_actual in ESTADOS_PERMITIDOS else 0
    )

    with st.form(key=f"form_triaje_{indice}"):
        nuevo_estado = st.selectbox(
            "Estado de verificación",
            options=ESTADOS_PERMITIDOS,
            index=indice_estado,
        )
        nuevas_notas = st.text_area(
            "Notas de auditoría (ej. forma en U/V, outliers, contraste con NASA Archive)",
            value=str(fila["notas_auditoria"]),
            height=90,
        )
        guardado = st.form_submit_button("Guardar revisión en candidatos.csv")

        if guardado:
            df.at[indice, "estado_verificacion"] = nuevo_estado
            df.at[indice, "notas_auditoria"] = nuevas_notas.strip()
            guardar_candidatos(df, ruta_csv)
            st.success(f"Guardado: {id_estrella} (sector {sector}) -> `{nuevo_estado}`.")
            st.rerun()

    st.subheader("Tabla completa (`data/processed/candidatos.csv`)")
    st.dataframe(df, hide_index=True, width="stretch")


if __name__ == "__main__":
    main()
