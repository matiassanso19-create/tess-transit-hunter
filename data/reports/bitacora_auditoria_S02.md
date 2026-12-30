# Bitácora de Auditoría Visual — `tess-transit-hunter`

## 1. Metadatos de la corrida
- **Sector TESS analizado:** `Sector 02`
- **Fecha de ejecución:** `2026-12-30`
- **Cantidad de estrellas procesadas:** `2 estrellas`
- **Archivo fuente de resultados:** `data/processed/monotransits_candidatos.csv`
- **Criterio de exclusión previo:** Excluidos todos los `TOI` y exoplanetas confirmados en el NASA Exoplanet Archive al momento de la consulta.
- **Versión del script / commit de GitHub:** `ac2503b`

---

## 2. Resumen del Top 2 (Vista rápida)

| Rank | TIC ID | `t_evento_btjd` | Profundidad (%) | Duración (hs) | Asimetría | `anomaly_score` | Estado |
|---:|---|---:|---:|---:|---:|---:|---|
| 1 | `TIC-300039099` | `1379.65` | `2.450` | `5.77` | `NaN` | `0.0000` | `pendiente_revision_humana` |
| 2 | `TIC-89545255` | `1372.54` | `0.589` | `4.83` | `-0.503` | `0.0000` | `pendiente_revision_humana` |

**Estados válidos:**
- `pendiente_revision_humana`
- `descartado_artefacto`
- `descartado_binaria`
- `descartado_conocido`
- `candidato_interesante`

---

## 3. Fichas de auditoría individual

### Candidato #1 — `TIC-300039099`
- **Gráfico de referencia:** `data/reports/TIC-300039099_sector02.png`
- **Fecha exacta del mínimo (`t_evento_btjd`):** `1379.653447`
- **Cerca de hueco/borde (auto-check):** `Sí (revisar borde/gap)`
- **Evento simultáneo con ≥ 3 estrellas (auto-check):** `No`
- **Eventos profundos similares en el sector:** `1`
- **Métricas clave:**
  - Profundidad relativa: `2.450%`
  - Duración aproximada: `5.77 hs`
  - `skewness`: `-1.362` | `kurtosis`: `9.440`
  - Índice de asimetría (bajada vs. subida): `NaN`
  - `anomaly_score`: `0.0000`

#### Checklist de inspección visual (marcar con `x`)
- [ ] **No coincide con un hueco de datos**
- [ ] **No hay picos similares en el fondo del cielo (`sap_bkg`)** ni luz dispersa de la Tierra/Luna
- [ ] **Forma física coherente:** U (monotransit) / bajada brusca + cola lenta (exocometa) / V aguda (binaria)
- [ ] **No figura ya catalogado** en ExoFOP-TESS / Simbad

#### Veredicto y notas
- **Estado:** `pendiente_revision_humana`
- **Motivo del descarte / Observaciones:** _pendiente_
- **Próximo paso (si es `candidato_interesante`):** _pendiente_
- **Fecha de revisión:** `YYYY-MM-DD`

### Candidato #2 — `TIC-89545255`
- **Gráfico de referencia:** `data/reports/TIC-89545255_sector02.png`
- **Fecha exacta del mínimo (`t_evento_btjd`):** `1372.541558`
- **Cerca de hueco/borde (auto-check):** `Sí (revisar borde/gap)`
- **Evento simultáneo con ≥ 3 estrellas (auto-check):** `No`
- **Eventos profundos similares en el sector:** `1`
- **Métricas clave:**
  - Profundidad relativa: `0.589%`
  - Duración aproximada: `4.83 hs`
  - `skewness`: `-0.334` | `kurtosis`: `1.529`
  - Índice de asimetría (bajada vs. subida): `-0.503`
  - `anomaly_score`: `0.0000`

#### Checklist de inspección visual (marcar con `x`)
- [ ] **No coincide con un hueco de datos**
- [ ] **No hay picos similares en el fondo del cielo (`sap_bkg`)** ni luz dispersa de la Tierra/Luna
- [ ] **Forma física coherente:** U (monotransit) / bajada brusca + cola lenta (exocometa) / V aguda (binaria)
- [ ] **No figura ya catalogado** en ExoFOP-TESS / Simbad

#### Veredicto y notas
- **Estado:** `pendiente_revision_humana`
- **Motivo del descarte / Observaciones:** _pendiente_
- **Próximo paso (si es `candidato_interesante`):** _pendiente_
- **Fecha de revisión:** `YYYY-MM-DD`
