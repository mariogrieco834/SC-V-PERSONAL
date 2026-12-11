# Simulation Study Design & Parameter Grid

Questo documento riassume i parametri condivisi, gli scenari del Data-Generating Process (DGP), le configurazioni dei metodi di Cross-Validation e le metriche da raccogliere nello studio di simulazione.

---

## 1. Parametri Fissi Condivisi (uguali per tutti i membri)

| Parametro | Valore | Note tecniche |
| :--- | :--- | :--- |
| **Stimatore di base** | `mgcv::gam(y ~ s(x, k = 40, bs = "cr"))` | Cubic regression spline con $k = 40$ funzioni di base |
| **Dominio** | $x_i = \frac{i - 1}{n - 1} \in [0, 1]$ | Griglia equispaziata |
| **Taglia campionaria ($n$)** | `400` *(principale)* | Opzionale sensibilità: `150`, `600` |
| **Repliche Monte Carlo ($B$)** | `200` | Test pilota iniziale su `10` repliche per stimare i tempi |
| **Seed** | `1:B` | Confronto appaiato: tutti i metodi girano sugli stessi dataset |

### Metriche da salvare per ogni replica $b \in \{1, \dots, B\}$
- **ISE** (*Integrated Squared Error*): $\frac{1}{n}\sum_{i=1}^n \big(\hat{m}(x_i) - m(x_i)\big)^2$
- **Parametro di smoothing e complessità:** $\log(\hat{\lambda})$ e `edf` (`sum(mod$edf)`), più confronto con $\lambda_{\text{oracle}}$ (che minimizza l'ISE sul dataset)
- **Copertura empirica 95%:** frazione di punti in cui $m(x_i) \in [\hat{m}(x_i) - 1.96\,\mathrm{SE}_i,\; \hat{m}(x_i) + 1.96\,\mathrm{SE}_i]$
- **Tempo di esecuzione:** durata del fit/selezione

---

## 2. Data-Generating Process (DGP): Segnale e Rumore

Modello generale: $Y_i = m(x_i) + \varepsilon_i$.

### Funzioni target $m(x)$
1. **$m_1(x)$ — Liscia / smorzata:**
   $$m_1(x) = 2.5 \sin(4\pi x)\, e^{-2x}$$
2. **$m_2(x)$ — Multifrequenza con picco locale:**
   $$m_2(x) = \sin(2\pi x) + 1.5 \exp\big(-100(x - 0.6)^2\big)$$

### Controllo della varianza marginale (SNR)
- **Deviazione standard marginale target:** $\sigma_\varepsilon = \sqrt{\mathrm{Var}(\varepsilon_t)} = 0.6$ *(opzionale sensibilità SNR: `0.3`, `0.9`)*.
- Le innovazioni $\eta_t \sim \mathcal{N}(0, \sigma_\eta^2)$ in `arima.sim()` devono essere riscalate per mantenere $\mathrm{Var}(\varepsilon_t) = \sigma_\varepsilon^2$ costante tra scenari:
  - **AR(1):** $\sigma_\eta = \sigma_\varepsilon \sqrt{1 - \phi^2}$
  - **MA($q$):** $\sigma_\eta = \frac{\sigma_\varepsilon}{\sqrt{1 + \sum_{j=1}^q \theta_j^2}}$
  - **Caso generale ARMA:** $\sigma_\eta = \frac{\sigma_\varepsilon}{\sqrt{1 + \sum_{j=1}^{1000} \psi_j^2}}$ (via `ARMAtoMA()`)

---

## 3. Scenari di Autocorrelazione ($\varepsilon_t$)

| Scenario | Processo | Parametri | Caratteristica isolata |
| :--- | :--- | :--- | :--- |
| **1. Baseline** | i.i.d. | $\phi = 0, \theta = 0$ | Riferimento senza dipendenza |
| **2. AR(1) debole** | AR(1) | $\phi = 0.3$ | Correlazione positiva corta |
| **3. AR(1) moderato** | AR(1) | $\phi = 0.6$ | Decadimento esponenziale medio |
| **4. AR(1) forte** | AR(1) | $\phi = 0.85$ | Correlazione forte e lunga ($\rho(10) \approx 0.20$) |
| **5. AR(1) negativo** | AR(1) | $\phi = -0.5$ | Verifica *oversmoothing* (Chu & Marron, 1991) |
| **6. MA(1)** | MA(1) | $\theta_1 = 0.8$ | Taglio netto dopo lag 1 ($\rho(k)=0$ per $k \ge 2$) |
| **7. MA(6)** | MA(6) | $\boldsymbol{\theta} = (0.8, 0.65, 0.5, 0.35, 0.2, 0.1)$ | Portata finita estesa ($\rho(k)=0$ per $k \ge 7$) |

---

## 4. Configurazione dei Metodi di Cross-Validation

### Baseline Comune (in `R/`)
- **LOOCV standard:** `gam(y ~ s(x, k = 40, bs = "cr"), method = "NCV")` (`nei = NULL`)
- **Random 10-fold CV:** 10 fold assegnati casualmente
- **GCV standard:** `gam(y ~ s(x, k = 40, bs = "cr"), method = "GCV.Cp")`

### Metodo 1 — Buffered CV ($K$-fold a blocchi con buffer)
- **Struttura:** $K = 10$ blocchi contigui ($40$ punti/blocco per $n = 400$); per ciascun fold di validazione si escludono dal training anche $h$ punti a sinistra e $h$ a destra del blocco.
- **Griglia parametro $h$ (raggio buffer):**
  $$h \in \{0,\; 2,\; 6,\; 12,\; 24,\; 40\}$$
  *(Nota: $h=0$ coincide con 10-fold Block CV; $h=40$ arriva a rimuovere fino al ~30% dei dati per fold.)*

### Metodo 2 — Block CV (blocchi contigui puri, senza buffer)
- **Struttura:** $K$-fold a blocchi contigui lungo $x$ (nessuna osservazione scartata tra train e test).
- **Griglia parametro $K$ / dimensione blocco $b = n/K$ (per $n = 400$):**
  $$K \in \{40,\; 20,\; 10,\; 5,\; 4\} \quad \Longleftrightarrow \quad b \in \{10,\; 20,\; 40,\; 80,\; 100\}$$
  *(Nota: $b$ piccolo aumenta il leakage ai bordi; $b$ grande costringe a interpolare buchi ampi fino al 25% del dominio.)*

### Metodo 3 — Neighbourhood Cross-Validation (NCV, Wood 2024)
- **Struttura:** `gam(y ~ s(x, k = 40, bs = "cr"), method = "NCV", nei = nei.cor(h, n))` (leave-$(2h+1)$-out veloce in $O(np^2)$). Per $h = 0$ usare `nei = NULL`.
- **Griglia parametro $h$ (raggio neighbourhood):**
  $$h \in \{1,\; 2,\; 6,\; 12,\; 24\}$$
- **Analisi aggiuntive consigliate:**
  - Confronto tempi di esecuzione: `method = "NCV"` vs loop manuale leave-$(2h+1)$-out;
  - Confronto copertura intervalli al 95% (`NCV` vs `GCV` / `LOOCV`);
  - Verifica `method = "QNCV"` e `nei` a blocchi.

---

## 5. Divisione Operativa & Figure Chiave

- **Moduli condivisi (`R/`):** `config.R` (parametri), `dgp.R` (generatore segnali ed errori con varianza riscalata), `metrics.R` (ISE, edf, copertura, oracolo) + baseline.
- **Sviluppo individuale:**
  - **Membro 1:** Buffered CV + sweep su $h$.
  - **Membro 2:** Block CV + sweep su $K$ / $b$.
  - **Membro 3:** NCV (`mgcv`) + sweep su $h$ + benchmark tempi e copertura SE.
- **Figure target del report:**
  1. Curve $\mathrm{ISE}(\lambda)$ vs $\mathrm{CV}(\lambda)$ su un singolo campione AR(1) ($\phi = 0.85$).
  2. Boxplot/violin plot di $\mathrm{ISE}$ ed `edf` tra i 4 metodi nei 7 scenari di autocorrelazione.
  3. Curve a U del trade-off: $\mathrm{ISE}$ medio al variare di $h$ (Buffered / NCV) e di $b$ (Block CV).
  4. Copertura empirica 95% (NCV vs GCV) e tempi di calcolo al crescere di $n$.
