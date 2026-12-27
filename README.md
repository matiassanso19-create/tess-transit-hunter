# tess-transit-hunter

Proyecto abierto y educativo en Python para **descargar, analizar y auditar curvas de luz de estrellas** usando datos públicos de la misión **TESS** de la NASA (a través de MAST y `lightkurve`), en busca de posibles tránsitos de exoplanetas.

> **Principio científico (rigor de datos):** una caída periódica de brillo **NO** es un planeta confirmado. Puede tratarse de una estrella binaria eclipsante, manchas estelares o ruido instrumental. Toda señal detectada nace con `estado_verificacion = pendiente_revision_humana` y debe contrastarse contra el [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/) y mediante inspección humana.

---

## Arquitectura (por etapas, enfoque anti-caja negra)

| Etapa | Módulo | Responsabilidad | Estado |
| :--- | :--- | :--- | :--- |
| 1 | `src/fetcher.py` | Descarga curvas de luz de 3–5 estrellas de prueba de TESS, guarda `.fits` locales en `data/raw/` y registra metadatos de trazabilidad en `data/raw/manifiesto_descargas.json`. | Completa |
| 2 | `src/detector.py` | Limpia ruido básico, busca caídas periódicas de brillo (BLS) y exporta `data/processed/candidatos.csv` con columnas auditables. | Completa |
| 3 | `src/app.py` | Interfaz visual simple para inspeccionar cada candidata y descartar falsos positivos a ojo. | Completa |

---

## Estructura de carpetas

```text
tess-transit-hunter/
├── .env.example
├── .gitignore
├── README.md
├── requirements.txt
├── data/
│   ├── raw/
│   │   └── .gitkeep
│   └── processed/
│       ├── .gitkeep
│       └── candidatos.csv
├── src/
│   ├── fetcher.py
│   ├── detector.py
│   └── app.py
└── tests/
    └── test_pipeline.py
```

Los archivos pesados descargados en `data/raw/` (`.fits` y el manifiesto local) están ignorados por Git para mantener el repositorio liviano y reproducible.

---

## Instalación rápida

```bash
python3 -m venv venv
source venv/bin/activate        # En Windows: venv\Scripts\activate
pip install -r requirements.txt
cp .env.example .env            # Opcional: si querés personalizar parámetros
```

## Uso — Etapa 1 (`fetcher.py`)

```bash
python src/fetcher.py
```

Al finalizar, vas a encontrar en `data/raw/`:
- Un archivo `.fits` por estrella descargada (ej. `TIC_100100827_sector_02.fits`).
- `manifiesto_descargas.json`, con los metadatos de auditoría de cada descarga (`id_estrella`, `mision`, `sector`, `autor_pipeline`, `cadencia_seg`, `fecha_descarga`, `fuente`, `url_fuente`, `archivo_local`, `num_puntos`, `estado_verificacion`).

## Uso — Etapa 2 (`detector.py`)

```bash
python src/detector.py
```

Lee las curvas locales registradas en `data/raw/manifiesto_descargas.json`, aplica limpieza básica (`remove_nans`, `normalize`, `remove_outliers`, `flatten`), ejecuta el periodograma *Box Least Squares* (BLS), consulta en **modo solo lectura** el [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/) (`pscomppars`) como referencia informativa y genera `data/processed/candidatos.csv` con toda la trazabilidad. `estado_verificacion` se inicializa **siempre** en `pendiente_revision_humana`.

## Uso — Etapa 3 (`app.py`)

```bash
streamlit run src/app.py
```

Abre una interfaz web local que reutiliza la misma limpieza de `detector.py` para mostrar:
- La curva de luz limpia completa con los tránsitos predichos marcados.
- El tránsito plegado en fase con mediana por intervalo (*binned*) para distinguir forma en U, forma en V o ruido.
- Metadatos de origen, resultado del cruce de solo lectura contra el NASA Exoplanet Archive, enlace directo TAP JSON y formulario para actualizar `estado_verificacion` y `notas_auditoria` en `data/processed/candidatos.csv`.

## Pruebas automatizadas (`pytest`)

```bash
pytest -v
```

La suite en `tests/test_pipeline.py` corre offline y de forma determinística: valida nombres de archivo, limpieza de ruido/outliers preservando tránsitos, recuperación de período y profundidad con BLS sobre datos sintéticos, lógica de cruce contra el NASA Exoplanet Archive (incluida degradación por error de red y armónicos 0.5× / 2×), contrato de columnas LF del CSV y compatibilidad con `app.py`.
