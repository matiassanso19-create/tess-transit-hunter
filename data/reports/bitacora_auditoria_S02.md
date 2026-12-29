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
| 1 | `TIC-117546826` | `1381.27` | `0.626` | `17.43` | `NaN` | `0.0000` | `descartado_artefacto` |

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
- [ ] **No coincide con un hueco de datos** *(cae justo en el borde final del Sector 2)*
- [ ] **No hay picos similares en el fondo del cielo (`sap_bkg`)** ni luz dispersa de la Tierra/Luna *(subida fuerte 3.000 → 3.900 e⁻/s con dos picos de 4.100–4.250 e⁻/s sobre el evento)*
- [ ] **Forma física coherente:** U (monotransit) / bajada brusca + cola lenta (exocometa) / V aguda (binaria)
- [x] **No figura ya catalogado** en ExoFOP-TESS / Simbad *(0 TOIs, 0 CTOIs, 0 planetas)*

#### Veredicto y notas
- **Estado:** `descartado_artefacto`
- **Motivo del descarte / Observaciones:** Caída de -0.626% truncada en el borde final del Sector 2 (`dur_subida_horas = 0.0`, `asim = NaN`), coincidiendo con rampa y picos bruscos de luz dispersa en `sap_bkg` (3.000 → 4.250 e⁻/s) sobre una oscilación suave continua (~±0.15%).
- **Próximo paso (si es `candidato_interesante`):** N/A
- **Fecha de revisión:** `2026-12-29`
