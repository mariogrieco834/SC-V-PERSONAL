# SC-V-PERSONAL

Progetto 3 del corso **MATH 517 – Statistical Computation and Visualisation** (EPFL):
*cross-validation per dati temporalmente dipendenti*.

## Obiettivo

Con errori autocorrelati, la CV classica (LOO, GCV, k-fold) tende a scegliere un λ troppo piccolo e quindi a fare undersmoothing dello spline penalizzato.
Con uno studio di simulazione (framework ADEMP) vogliamo rispondere a quattro domande:

- **RQ1**: quanto l'autocorrelazione distorce λ̂ e l'accuratezza del fit;
- **RQ2**: se le CV modificate (buffered, block, NCV di `mgcv`) correggono il problema;
- **RQ3**: come l'effetto dipende da forza e range della dipendenza (AR(1) con φ ∈ {−0.5, 0, 0.3, 0.6, 0.9}, MA(q));
- **RQ4**: come scegliere la dimensione di buffer/blocco (trade-off bias–varianza).

Modello: y_i = f(x_i) + ε_i, con x_i = i/n, n ∈ {200, 500, 1000}.
Metriche: log₁₀(λ̂/λ_oracolo), edf, ASE(λ̂)/ASE(λ_oracolo), % di λ̂ sul bordo della griglia, MCSE.

## Struttura del repository

```
R/        funzioni (gen_data, select_lambda, oracle_lambda, evaluate, one_replication)
sim/      script degli esperimenti E1–E6
results/  output delle simulazioni (.rds, formato long)
figs/     figure
report/   report finale
```

## Cosa fare

1. **Settimana 1 – codice base e pilota**
   - `gen_data` con verifica dell'ACF empirica rispetto a quella teorica;
   - metodi di CV e oracolo, con stessa base (`s(x, bs = "cr", k = 40)`) e stessa griglia di λ;
   - test di sanità: con φ = 0 i metodi concordano, buffered con l = 0 coincide con la LOO;
   - pilota (50 repliche) per scegliere il numero di repliche R.
2. **Settimana 2 – esperimenti principali** E1–E4 (RQ1–RQ4), controllando MCSE e bordi della griglia.
3. **Settimana 3 – estensioni e figure**: E5 semi-sintetico (opzionale), E6 blocchi bordo/interni, figure finali.
4. **Settimana 4 – report**: introduzione, letteratura, metodi, risultati per RQ, discussione.

## Regole pratiche

- Linguaggio: **R** + `mgcv`; parallelizzazione con `future.apply`.
- Seed per replica: `seed = id_scenario * 1e4 + replica`.
- Ognuno lavora sui propri file; le funzioni rispettano l'interfaccia comune in `R/`.
