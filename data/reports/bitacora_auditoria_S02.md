# Bitácora de Auditoría Visual — `tess-transit-hunter`

## 1. Metadatos de la corrida
- **Sector TESS analizado:** `Sector 02`
- **Fecha de ejecución:** `2026-12-29`
- **Cantidad de estrellas procesadas:** `1 estrellas`
- **Archivo fuente de resultados:** `data/processed/monotransits_candidatos.csv`
- **Criterio de exclusión previo:** Excluidos todos los `TOI` y exoplanetas confirmados en el NASA Exoplanet Archive al momento de la consulta.
- **Versión del script / commit de GitHub:** `71a5d5f`

---

## 2. Resumen del Top 1 (Vista rápida)

| Rank | TIC ID | `t_evento_btjd` | Profundidad (%) | Duración (hs) | Asimetría | `anomaly_score` | Estado |
|---:|---|---:|---:|---:|---:|---:|---|
| 1 | `TIC-117546826` | `1381.27` | `0.626` | `17.43` | `NaN` | `0.0000` | `pendiente_revision_humana` |

**Estados válidos:**
- `pendiente_revision_humana`
- `descartado_artefacto`
- `descartado_binaria`
- `descartado_conocido`
- `candidato_interesante`

---

## 3. Fichas de auditoría individual

### Candidato #1 — `TIC-117546826`
- **Gráfico de referencia:** `data/reports/TIC-117546826_sector02.png`
- **Fecha exacta del mínimo (`t_evento_btjd`):** `1381.268023`
- **Cerca de hueco/borde (auto-check):** `Sí (revisar borde/gap)`
- **Evento simultáneo con ≥ 3 estrellas (auto-check):** `No`
- **Eventos profundos similares en el sector:** `1`
- **Métricas clave:**
  - Profundidad relativa: `0.626%`
  - Duración aproximada: `17.43 hs`
  - `skewness`: `-0.929` | `kurtosis`: `3.445`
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
