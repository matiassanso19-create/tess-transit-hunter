# Bitácora de Auditoría Visual — `tess-transit-hunter`

## 1. Metadatos de la corrida
- **Sector TESS analizado:** `Sector XX`
- **Fecha de ejecución:** `YYYY-MM-DD`
- **Cantidad de estrellas procesadas:** `N estrellas`
- **Archivo fuente de resultados:** `data/processed/monotransits_candidatos.csv`
- **Criterio de exclusión previo:** Excluidos todos los `TOI` y exoplanetas confirmados en el NASA Exoplanet Archive al momento de la consulta.
- **Versión del script / commit de GitHub:** `commit_hash`

---

## 2. Resumen del Top 20 (Vista rápida)

| Rank | TIC ID | `t_evento_btjd` | Profundidad (%) | Duración (hs) | Asimetría | `anomaly_score` | Estado |
|---:|---|---:|---:|---:|---:|---:|---|
| 1 | `TIC-XXXXXXXX` | `XXXX.XX` | `0.00` | `0.0` | `0.00` | `0.00` | `pendiente_revision_humana` |
| 2 | `TIC-XXXXXXXX` | `XXXX.XX` | `0.00` | `0.0` | `0.00` | `0.00` | `pendiente_revision_humana` |
| ... | ... | ... | ... | ... | ... | ... | ... |

**Estados válidos:**
- `pendiente_revision_humana` (aún sin inspeccionar)
- `descartado_artefacto` (fallo instrumental, luz de fondo, corte de datos)
- `descartado_binaria` (estrella binaria eclipsante u oscilación estelar obvia)
- `descartado_conocido` (ya reportado en Simbad / ExoFOP / literatura)
- `candidato_interesante` (señal limpia, amerita inspección más profunda o consulta comunitaria)

---

## 3. Fichas de auditoría individual

*(Copiar y pegar este bloque por cada candidato del Top 20)*

### Candidato #1 — `TIC-XXXXXXXX`
- **Gráfico de referencia:** `data/reports/TIC-XXXXXXXX_sectorXX.png`
- **Fecha exacta del mínimo (`t_evento_btjd`):** `XXXX.XXXX`
- **Métricas clave:**
  - Profundidad relativa: `0.00%`
  - Duración aproximada: `0.0 hs`
  - `skewness`: `0.00` | `kurtosis`: `0.00`
  - Índice de asimetría (bajada vs. subida): `0.00`
  - `anomaly_score`: `0.00`

#### Checklist de inspección visual (marcar con `x`)
- [ ] **No coincide con un hueco de datos** (los saltos por pausa de transmisión del satélite suelen generar falsos mínimos).
- [ ] **No hay picos similares en el fondo del cielo (*background flux*)** ni luz dispersa de la Tierra/Luna.
- [ ] **Forma física coherente:**
  - *Simétrica en forma de "U"* → Posible **monotransit** de planeta de período largo.
  - *Asimétrica (bajada brusca + subida lenta en cola)* → Posible **exocometa** o nube de polvo.
  - *En forma de "V" muy profunda y aguda* → Probable **estrella binaria eclipsante**.
- [ ] **No figura ya catalogado** al buscar el `TIC ID` en ExoFOP-TESS / Simbad.

#### Veredicto y notas
- **Estado:** `pendiente_revision_humana`
- **Motivo del descarte / Observaciones:** *(ej. "Caída coincide exactamente con el reinicio de órbita del sector; artefacto instrumental.")*
- **Próximo paso (si es `candidato_interesante`):** *(ej. "Descargar datos de píxeles TPF con lightkurve para confirmar que la caída viene de la estrella central y no de una estrella vecina.")*
- **Fecha de revisión:** `YYYY-MM-DD`
