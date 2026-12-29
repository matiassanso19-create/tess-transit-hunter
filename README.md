# tess-transit-hunter

Pipeline abierto y educativo en Python para detectar **eventos raros** en curvas de luz públicas de la misión **TESS** de la NASA:
- **Monotransits** (caídas únicas y simétricas, típicas de planetas de período largo).
- **Caídas asimétricas** (bajada abrupta + recuperación lenta en cola, típicas de exocometas o nubes de polvo).

Todo en estrellas que **NO** figuren ya catalogadas como `TOI` o exoplanetas confirmados en el [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/).

> **Rigor y trazabilidad:** ningún evento detectado se asume confirmado. Toda fila de `data/processed/monotransits_candidatos.csv` nace con `estado_verificacion = pendiente_revision_humana` y debe auditarse visualmente usando los gráficos de `data/reports/` y la plantilla [bitacora_auditoria_template.md](docs/bitacora_auditoria_template.md).

---

## Arquitectura (3 módulos, enfoque anti-caja negra)

| Etapa | Módulo | Responsabilidad | Estado |
| :--- | :--- | :--- | :--- |
| 1 | `src/batch_fetcher.py` | Consulta estrellas brillantes de un sector desde las listas oficiales de MIT/NASA (`tess.mit.edu`), excluye previamente `TOIs` y exoplanetas confirmados (vía `toi` + `pscomppars`) y descarga `PDCSAP_FLUX` en memoria con un generador (`yield`). | Completa |
| 2 | `src/feature_extractor.py` | Limpia picos hacia arriba con `MAD`, normaliza por mediana, suaviza por segmentos continuos (sin cruzar huecos) y calcula `std`, `IQR`, `skewness`, `kurtosis`, `t_evento_btjd`, `profundidad_relativa`, `duracion_horas`, `cerca_de_hueco` e `indice_asimetria_bajada_subida`. | Completa |
| 3 | `src/anomaly_detector.py` | Aplica `SimpleImputer` + `RobustScaler` + `IsolationForest` (`anomaly_score = -decision_function`, mayor = más raro), exporta `data/processed/monotransits_candidatos.csv`, guarda `.fits` en `data/raw/` solo para el Top N, genera gráficos de zoom (`TIC-{tic_id}_sector{sector:02d}.png`, con panel `sap_bkg`) y prellena la bitácora `data/reports/bitacora_auditoria_S{sector:02d}.md`. | Completa |

Los módulos de la versión inicial periódica (BLS + Streamlit) se conservan sin cambios en `legacy/`.

---

## Estructura de carpetas

```text
tess-transit-hunter/
├── .env.example
├── .gitignore
├── README.md
├── requirements.txt
├── docs/
│   └── bitacora_auditoria_template.md
├── data/
│   ├── raw/
│   │   └── .gitkeep                    # Ignorado en Git; solo .fits del Top N
│   ├── processed/
│   │   ├── .gitkeep
│   │   ├── cache_exclusiones_nasa.json # Snapshot liviano fechado (toi + pscomppars)
│   │   └── monotransits_candidatos.csv # Salida auditable final
│   └── reports/
│       └── .gitkeep                    # Ignorado en Git; PNGs y bitácora del Top 20
├── src/
│   ├── batch_fetcher.py
│   ├── feature_extractor.py
│   └── anomaly_detector.py
├── tests/
│   ├── test_features.py
│   └── test_anomaly_detector.py
└── legacy/                             # v1 archivada (BLS + Streamlit)
```

---

## Instalación

```bash
python3 -m venv venv
source venv/bin/activate        # En Windows: venv\Scripts\activate
pip install -r requirements.txt
cp .env.example .env            # Opcional: personalizar sector, lote, Tmag o Top N
```

## Uso rápido

```bash
# 1) Vista previa de estrellas sin TOI del Sector 2 (sin consultar MAST)
python src/batch_fetcher.py --sector 2 --batch-size 250 --tmag-min 6.0 --tmag-max 10.0 --dry-run

# 2) Corrida completa acumulativa hacia 10.000 estrellas (6 hilos concurrentes; filtra repetitivos, prof/IQR < 4.0 y prof > 3%)
python src/anomaly_detector.py --sector 2 --batch-size 1000 --offset 1250 --workers 6 --tmag-min 6.0 --tmag-max 10.0 --min-prof-iqr 4.0 --max-prof 0.03 --append --top-n 20

# 3) Modo offline usando los .fits ya descargados en data/raw/
python src/anomaly_detector.py --local-fits data/raw --top-n 20
# (Usar --incluir-repetitivos, --min-prof-iqr 0 o --max-prof 0 para desactivar filtros)

# 4) Pruebas automatizadas offline
pytest -v
```
