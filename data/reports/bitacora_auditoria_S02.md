# Bitácora de Auditoría Visual — `tess-transit-hunter`

## 1. Metadatos de la corrida
- **Sector TESS analizado:** `Sector 02`
- **Fecha de ejecución:** `2026-12-29`
- **Cantidad de estrellas procesadas:** `2 estrellas`
- **Archivo fuente de resultados:** `data/processed/monotransits_candidatos.csv`
- **Criterio de exclusión previo:** Excluidos todos los `TOI` y exoplanetas confirmados en el NASA Exoplanet Archive al momento de la consulta.
- **Versión del script / commit de GitHub:** `d704763`

---

## 2. Resumen del Top 2 (Vista rápida)

| Rank | TIC ID | `t_evento_btjd` | Profundidad (%) | Duración (hs) | Asimetría | `anomaly_score` | Estado |
|---:|---|---:|---:|---:|---:|---:|---|
| 1 | `TIC-350027679` | `1380.22` | `0.841` | `1.87` | `NaN` | `0.0000` | `descartado_artefacto` |
| 2 | `TIC-43364525` | `1375.85` | `0.518` | `1.27` | `0.368` | `0.0000` | `descartado_artefacto` |

**Estados válidos:**
- `pendiente_revision_humana`
- `descartado_artefacto`
- `descartado_binaria`
- `descartado_conocido`
- `candidato_interesante`

---

## 3. Fichas de auditoría individual

### Candidato #1 — `TIC-350027679`
- **Gráfico de referencia:** `data/reports/TIC-350027679_sector02.png`
- **Fecha exacta del mínimo (`t_evento_btjd`):** `1380.219646`
- **Cerca de hueco/borde (auto-check):** `Sí (revisar borde/gap)`
- **Evento simultáneo con ≥ 3 estrellas (auto-check):** `No`
- **Eventos profundos similares en el sector:** `1`
- **Métricas clave:**
  - Profundidad relativa: `0.841%`
  - Duración aproximada: `1.87 hs`
  - `skewness`: `-0.179` | `kurtosis`: `1.333`
  - Índice de asimetría (bajada vs. subida): `NaN`
  - `anomaly_score`: `0.0000`

#### Checklist de inspección visual (marcar con `x`)
- [ ] **No coincide con un hueco de datos** *(cae pegado al borde final del Sector 2)*
- [ ] **No hay picos similares en el fondo del cielo (`sap_bkg`)** ni luz dispersa de la Tierra/Luna *(gran loma de luz dispersa 3.700 → 5.200 e⁻/s)*
- [ ] **Forma física coherente:** U (monotransit) / bajada brusca + cola lenta (exocometa) / V aguda (binaria)
- [x] **No figura ya catalogado** en ExoFOP-TESS / Simbad *(0 TOIs, 0 CTOIs, 0 planetas)*

#### Veredicto y notas
- **Estado:** `descartado_artefacto`
- **Motivo del descarte / Observaciones:** Caída de -0.841% truncada en el borde final del Sector 2 (`dur_subida_horas = 0.0`, `asim = NaN`), con gran dispersión (±0.5%) sobre loma de luz dispersa en `sap_bkg` (3.700 → 5.200 e⁻/s).
- **Próximo paso (si es `candidato_interesante`):** N/A
- **Fecha de revisión:** `2026-12-29`

### Candidato #2 — `TIC-43364525`
- **Gráfico de referencia:** `data/reports/TIC-43364525_sector02.png`
- **Fecha exacta del mínimo (`t_evento_btjd`):** `1375.852109`
- **Cerca de hueco/borde (auto-check):** `No`
- **Evento simultáneo con ≥ 3 estrellas (auto-check):** `No`
- **Eventos profundos similares en el sector:** `1`
- **Métricas clave:**
  - Profundidad relativa: `0.518%`
  - Duración aproximada: `1.27 hs`
  - `skewness`: `-0.262` | `kurtosis`: `2.379`
  - Índice de asimetría (bajada vs. subida): `0.368`
  - `anomaly_score`: `0.0000`

#### Checklist de inspección visual (marcar con `x`)
- [x] **No coincide con un hueco de datos**
- [ ] **No hay picos similares en el fondo del cielo (`sap_bkg`)** ni luz dispersa de la Tierra/Luna *(pico agudo +170 e⁻/s en `sap_bkg`, 2.580 → 2.750 e⁻/s, exactamente en t=0)*
- [ ] **Forma física coherente:** U (monotransit) / bajada brusca + cola lenta (exocometa) / V aguda (binaria) *(bump previo +0.28% y sobre-corrección negativa por objeto en el fondo)*
- [x] **No figura ya catalogado** en ExoFOP-TESS / Simbad *(0 TOIs, 0 CTOIs, 0 planetas)*

#### Veredicto y notas
- **Estado:** `descartado_artefacto`
- **Motivo del descarte / Observaciones:** Falso positivo clásico por paso de objeto brillante / reflejo en el fondo del cielo (`sap_bkg` sube de 2.580 a 2.750 e⁻/s exactamente sobre el evento), causando una subida previa (+0.28%) y sobre-corrección negativa (-0.518%) en `PDCSAP_FLUX` que imitaba un evento asimétrico tipo exocometa (`asim = +0.368`).
- **Próximo paso (si es `candidato_interesante`):** N/A
- **Fecha de revisión:** `2026-12-29`
