# Ensemble della frana di Forgia Vecchia (Vulcano) — Report tecnico
**Data di Generazione:** {{ generation_date }}

---

### 1. Riepilogo Esecutivo
L'ensemble analizza la propagazione della frana di Forgia Vecchia, modellata
come flusso granulare, al variare dello spessore iniziale e dei coefficienti
di resistenza basale di Voellmy.

- **Data di Esecuzione del Workflow:** {{ execution_date }}
- **Simulazioni Totali Pianificate:** {{ total_planned_sims }}
- **Stato di Esecuzione:** {{ completed_sims }} / {{ total_planned_sims }} ({{ completion_percentage }}%) completate con successo.
- **Output Scalari Analizzati:** `{{ scalar_outputs|join(', ') }}`
- **Output Spaziali Analizzati:** `{{ spatial_outputs|join(', ') }}`

#### Risultati Chiave
{% for finding in key_findings %}
- **Parametri più Influenti per `{{ finding.output }}`:** {{ finding.params }}
{% endfor %}
- **Cluster Comportamentali Identificati:** {{ clustering_summary }}

---

### 2. Definizione dello Spazio dei Parametri e Qualità del Campionamento
Questa sezione documenta il disegno sperimentale.

{% if has_full_sobol_sample %}
**2.1. Metodologia di campionamento**

> I set di parametri di input per l'ensemble sono stati generati utilizzando la libreria Python **`SALib`**, un pacchetto ampiamente utilizzato per l'analisi di sensibilità. Nello specifico, l'implementazione combina una **sequenza di Sobol** con l'**algoritmo di campionamento di Saltelli** per creare un set di campioni ottimizzato per l'analisi di sensibilità globale basata sulla varianza.
>
> Una **sequenza di Sobol** è un tipo di sequenza quasi-casuale a bassa discrepanza. A differenza dei numeri puramente casuali, le sequenze di Sobol sono progettate per riempire lo spazio dei parametri nel modo più uniforme possibile, rendendole estremamente efficienti per l'integrazione numerica e l'analisi di sensibilità.
>
> L'**algoritmo di Saltelli** viene quindi utilizzato per strutturare questi campioni per l'analisi. Prende due sequenze di Sobol indipendenti (matrici A e B) e le combina per generare un set di campioni finale più grande. La procedura, come implementata in `SALib`, genera un totale di `N * (2*D + 2)` campioni, dove `N` è un numero di campioni base e `D` è il numero di parametri di input continui.
>
> Questo set strutturato include:
> 1. I punti della matrice originale A.
> 2. I punti della matrice originale B.
> 3. Una serie di punti "ibridi", in cui ogni punto proviene principalmente dalla matrice A ma ha il valore di un parametro preso dalla riga corrispondente nella matrice B.
>
> Questa specifica disposizione è un requisito per il metodo di analisi di Sobol, poiché consente il calcolo efficiente e robusto di:
> - **Indici del primo ordine (S1):** L'effetto diretto di un parametro.
> - **Indici di ordine totale (ST):** L'effetto totale di un parametro, incluse tutte le sue interazioni con altri parametri.
>
> In sintesi, l'uso della libreria `SALib` per implementare una **sequenza di Sobol** con l'**algoritmo di Saltelli** garantisce che il disegno sperimentale sia ottimizzato per la successiva analisi di sensibilità di Sobol, fornendo una base rigorosa e riproducibile per quantificare l'influenza dei parametri.

{% else %}
Il report descrive i membri disponibili. Il disegno Sobol completo richiede {{ sobol_expected_samples }} campioni.
{% endif %}

**2.2. Definizione dei Parametri**

**Parametri Continui:**
{{ param_table_continuous }}

**Parametri Discreti:**
{{ param_table_discrete }}

{% if pair_plot_path %}
**2.3. Visualizzazione dello Spazio di Campionamento**
> Il seguente grafico a coppie visualizza lo spazio di campionamento generato, mostrando le distribuzioni univariate (diagonale) e le relazioni bivariate (fuori diagonale).

![Grafico a coppie dei parametri campionati]({{ pair_plot_path }})

{% endif %}

**2.4. Correlazioni dei Parametri di Input (ρ di Spearman)**
> Per verificare la qualità del campionamento, abbiamo calcolato la correlazione di rango di Spearman tra tutti i parametri di input. Valori prossimi allo zero indicano che i parametri sono stati campionati in modo indipendente.

![Mappa di calore della correlazione dei parametri di input]({{ input_corr_plot_path }})

---

### 3. Diagnostica sull'Esecuzione delle Simulazioni

**3.1. Stato di Completamento**
-   **Totale Pianificate:** {{ total_planned_sims }}
-   **Completate con Successo:** {{ completed_sims }}
-   **Fallite o Mancanti:** {{ failed_sims }}

{% if failed_sims > 0 %}
**Analisi delle Esecuzioni Fallite**
> I seguenti grafici confrontano la distribuzione dei parametri di input per le esecuzioni riuscite rispetto a quelle fallite. Questo può aiutare a diagnosticare se i fallimenti sono correlati a specifiche regioni dello spazio dei parametri.

{% for plot_path in failure_analysis_plots %}
![Grafico analisi fallimenti]({{ plot_path }})
{% endfor %}
{% endif %}

{% if timing_analysis.enabled %}
**3.2. Analisi dei Tempi di Esecuzione**
> Il tempo di esecuzione effettivo (wall-clock) è stato registrato per ogni simulazione completata con successo. La tabella sottostante riassume le statistiche chiave dei tempi di esecuzione.

{{ timing_analysis.stats_table }}

> L'istogramma sottostante visualizza la distribuzione dei tempi di esecuzione. Questo può aiutare a identificare se determinate configurazioni di simulazione portano a tempi di esecuzione significativamente più lunghi.

![Distribuzione dei tempi di esecuzione]({{ timing_analysis.histogram_path }})

> Per investigare quali parametri di input influenzano il costo computazionale, i seguenti grafici a dispersione mostrano la relazione tra ciascun parametro di input continuo e il tempo di esecuzione della simulazione.

![Tempo di esecuzione vs Parametri di Input]({{ timing_analysis.scatter_plot_path }})
{% endif %}

---

---

### 4. Output delle Simulazioni Rappresentative

Per fornire esempi concreti degli output delle simulazioni, sono state selezionate delle esecuzioni rappresentative.
{% if representative_runs.is_grouped %}
È stata identificata un'"esecuzione mediana" rappresentativa per ciascuna categoria del parametro discreto `{{ representative_runs.grouping_variable }}`.
{% else %}
È stata identificata una singola "esecuzione mediana" per l'intero ensemble.
{% endif %}
Questa selezione si basa sulla ricerca della simulazione reale i cui parametri di input continui sono collettivamente più vicini alla mediana del gruppo di riferimento.

{% for run in representative_runs.runs %}
---
#### **Esecuzione Rappresentativa per `{{ run.group_name }}`**

L'esecuzione selezionata è **`ensemble.{{ run.id }}`**. La tabella sottostante confronta i valori dei suoi parametri di input con i valori mediani calcolati per il suo gruppo.

**Confronto Parametri per `{{ run.group_name }}`:**
{{ run.params_table }}

**Output Scalari:**
{{ run.scalar_outputs_table }}

**Output Spaziali:**
> {% if run.hillshade_enabled %}È stato aggiunto un modello a ombreggiatura (hillshade) del DEM di sfondo per fornire contesto.{% endif %}

{% for plot in run.spatial_plots %}
![{{ plot.name }} per {{ run.group_name }}]({{ plot.path }})
*(Didascalia: Mappa di {{ plot.description }} per l'esecuzione rappresentativa del gruppo `{{ run.group_name }}`.)*
{% endfor %}
{% endfor %}

---

### 5. Analisi Statistica degli Output Spaziali
Questa sezione presenta i risultati aggregati per ogni tipo di mappa.

> Le seguenti quattro mappe forniscono diverse prospettive statistiche sulla distribuzione spaziale delle variabili. Tutti i valori `NODATA` sono stati trattati come zero in questi calcoli.
>
> - **Mappa della Media (In alto a sinistra):** Questa mappa mostra il **valore medio** della variabile di interesse in ogni pixel, calcolato su tutte le simulazioni. Rappresenta il risultato spaziale più probabile o atteso in base allo spazio dei parametri esplorato.
>
> - **Mappa della Deviazione Standard (In alto a destra):** Questa mappa visualizza la **variabilità o incertezza** in ogni pixel. Valori elevati indicano luoghi in cui i risultati della simulazione per la variabile di interesse sono stati molto sensibili alle variazioni dei parametri di input. Al contrario, valori bassi indicano aree in cui l'output del modello è stato stabile e coerente in tutto l'ensemble. Questo è uno strumento potente per identificare regioni di elevata incertezza del modello.
>
> - **Mappa del 90° Percentile (In basso a sinistra):** Questa mappa rappresenta uno **scenario "ragionevolmente peggiore"**. In ogni pixel, il valore mostrato è quello che è stato superato solo nel 10% delle simulazioni. Questa è una metrica comune nella valutazione del rischio, in quanto fornisce una stima conservativa ma plausibile della potenziale estensione e intensità del fenomeno.
>
> - **Mappa di Probabilità > 0 (In basso a destra):** Questa mappa mostra la **frequenza** con cui ogni pixel ha avuto un valore maggiore di zero. Un valore di 1.0 (100%) significa che il pixel è stato "attivo" in ogni singola simulazione, mentre un valore di 0.5 (50%) significa che è stato attivo nella metà delle esecuzioni. Questa mappa delinea efficacemente l'"impronta" potenziale totale del fenomeno ed evidenzia le zone marginali o di transizione in cui l'attivazione è incerta.

{% for output in spatial_analysis %}
---
##### 5.{{ loop.index }}. Analisi per il Tipo di Mappa: `{{ output.name }}`

{% for plot in output.stat_map_plots %}
![Mappe statistiche per {{ output.name }} ({{ plot.group_name }})]({{ plot.path }})
*(In alto a sx: Media, In alto a dx: Deviazione Standard (Incertezza), In basso a sx: 90° percentile, In basso a dx: frequenza di spessore > 0)*
{% endfor %}

{% endfor %}

---

### 6. Analisi Probabilistica degli Output Binari
> Questa sezione analizza l'ensemble di mappe binarie (contenenti valori di 0 o 1), come definite nella sezione `binary_maps` della configurazione. Per ogni tipo, è stata generata una mappa di probabilità. Ogni pixel in una mappa di probabilità rappresenta la frequenza (da 0.0 a 1.0) con cui quel pixel ha avuto un valore di `1` in tutte le simulazioni riuscite. I valori `NODATA` sono stati trattati come `0` in questo calcolo.

{% for analysis in binary_map_analysis %}
**Analisi per la Mappa Binaria: `{{ analysis.map_name }}`**

> La mappa sottostante mostra la probabilità di `{{ analysis.description }}`. Le aree con una probabilità vicina a 1.0 (giallo brillante) sono state costantemente attive, mentre le aree con probabilità intermedie (blu/verde) sono state attive solo in una frazione delle simulazioni, indicando un'incertezza maggiore.

{% for plot in analysis.plots %}
![Mappa di frequenza per {{ analysis.map_name }} ({{ plot.group_name }})]({{ plot.path }})
*(Didascalia: Mappa di probabilità per `{{ analysis.map_name }}`. La scala di colori va da 0 (mai attivo) a 1 (sempre attivo).)*
{% endfor %}
{% endfor %}

---

---

---

### 6. Analisi dei Punti di Interesse (POI)

> Per specifiche località di interesse, è stata eseguita un'analisi quantitativa del rischio. Ciò fornisce approfondimenti mirati in punti critici, integrando l'analisi spaziale complessiva. Sono stati analizzati i seguenti punti, definiti in `CONFIG/maps_to_process.json`:

{{ poi_summary.coordinates_table }}

{% if poi_summary.location_map_path %}
> La mappa sottostante mostra la posizione di ciascun Punto di Interesse sovrapposta al Modello Digitale di Elevazione di sfondo per un contesto geografico.

![Mappa Posizione POI]({{ poi_summary.location_map_path }})
*(Didascalia: Posizione dei Punti di Interesse specificati.)*
{% endif %}

> Per ogni output spaziale, è stata estratta la distribuzione completa dei valori di tutte le simulazioni riuscite in questi punti.

{% if poi_summary.binary_stats_table_global %}
**6.1. Probabilità di Occorrenza per le Mappe Binarie**
> La tabella sottostante mostra la **probabilità globale** (frequenza di occorrenza del valore `1`) in ogni POI, calcolata sull'intero ensemble.

{{ poi_summary.binary_stats_table_global }}
{% endif %}

{% if poi_summary.binary_stats_tables_grouped %}
> Per comprendere come le scelte discrete influenzano il rischio, le seguenti tabelle mostrano le stesse probabilità, ma **stratificate** in base ai valori della variabile di raggruppamento discreta `{{ poi_summary.grouping_variable }}`. Questo evidenzia come la probabilità in un punto specifico cambi in base a diversi scenari.

{% for group_table in poi_summary.binary_stats_tables_grouped %}
**Probabilità per `{{ group_table.group_name }}`:**
{{ group_table.table }}
{% endfor %}
{% endif %}

{% for analysis in poi_analysis %}
---
**Analisi per il Tipo di Mappa Scalare: `{{ analysis.map_name }}`**

> La tabella sottostante riassume le statistiche chiave per `{{ analysis.map_name }}` in ogni Punto di Interesse. Ciò consente un confronto quantitativo diretto dei valori attesi e della variabilità tra le località critiche.

{{ analysis.stats_table }}

> Le seguenti curve di probabilità di superamento forniscono una visione più dettagliata del profilo di rischio. Ogni curva mostra la probabilità (asse Y) che il valore di `{{ analysis.map_name }}` superi una certa soglia (asse X) in quel punto specifico.

![Curve di Superamento per {{ analysis.map_name }}]({{ analysis.plot_path }})
*(Didascalia: Curve di probabilità di superamento per `{{ analysis.map_name }}` nei punti di interesse specificati.)*
{% endfor %}

### 7. Analisi degli Output Scalari
Questa sezione fornisce un'analisi dettagliata per ogni variabile di output scalare trovata in `results.csv`.

{% if is_sobol_performed %}
> È stata eseguita un'Analisi di Sensibilità Globale (GSA) utilizzando il metodo di Sobol per quantificare l'influenza di ciascun parametro di input sui parametri di output. Il metodo di Sobol è una tecnica basata sulla varianza che scompone la varianza totale dell'output del modello in frazioni che possono essere attribuite a singoli parametri di input o alle loro interazioni.
>
> I due principali indici presentati nel report sono:
>
> #### Indice del Primo Ordine (S1)
> L'indice del primo ordine, $S_i$, misura il contributo diretto di un singolo parametro $X_i$ alla varianza totale dell'output $Y$. Rappresenta l'"effetto principale" del parametro, escludendo qualsiasi effetto derivante dalle sue interazioni con altri parametri. In termini pratici, $S_i$ quantifica la riduzione attesa nella varianza dell'output se potessimo fissare il parametro $X_i$ al suo valore reale.
> 
> È calcolato come:
> $$ S_i = \frac{V_{X_i}(E_{X_{\sim i}}[Y|X_i])}{V(Y)} $$
> 
> Dove:
> - $V(Y)$ è la varianza totale dell'output del modello.
> - $E_{X_{\sim i}}[Y|X_i]$ è il valore atteso (media) dell'output $Y$ quando il parametro $X_i$ è fissato, mediato su tutti gli altri parametri ($X_{\sim i}$).
> - $V_{X_i}(...)$ è la varianza di questa aspettativa condizionale, calcolata su tutti i possibili valori di $X_i$.
>
> #### Indice di Ordine Totale (ST)
> L'indice di ordine totale, $ST_i$, misura il contributo totale di un parametro $X_i$ alla varianza dell'output, includendo il suo effetto principale diretto **e** tutti gli effetti derivanti dalle sue interazioni con qualsiasi altra combinazione di parametri. È la misura più completa dell'importanza di un parametro. Un valore basso di $ST_i$ (vicino a zero) indica che il parametro $X_i$ non è influente e potrebbe potenzialmente essere fissato in analisi future senza una significativa perdita di informazioni.
> 
> È calcolato come:
> $$ ST_i = \frac{E_{X_{\sim i}}[V_{X_i}(Y|X_{\sim i})]}{V(Y)} = 1 - \frac{V_{X_{\sim i}}(E_{X_i}[Y|X_{\sim i}])}{V(Y)} $$
> 
> Dove:
> - $E_{X_{\sim i}}[V_{X_i}(Y|X_{\sim i})]$ rappresenta la varianza residua attesa di $Y$ se potessimo fissare tutti i parametri *tranne* $X_i$.
>
> #### Come Interpretare i Risultati
> - **S1 elevato:** Il parametro ha una forte influenza indipendente sull'output.
> - **ST elevato ma S1 basso:** Il parametro è influente principalmente attraverso le sue **interazioni** con altri parametri. La differenza ($ST_i - S_i$) quantifica la forza di queste interazioni.
> - **ST basso:** Il parametro ha un effetto trascurabile sulla varianza dell'output all'interno dell'intervallo campionato.
> - **Somma degli indici S1 ($\sum S_i$):** Se la somma di tutti gli indici del primo ordine è vicina a 1, il modello è in gran parte additivo (le interazioni non sono significative). Se la somma è molto inferiore a 1, le interazioni giocano un ruolo importante nel comportamento del modello.


**7.1. Riepilogo degli Indici di Sensibilità di Ordine Totale (ST)**
> La tabella sottostante fornisce un riepilogo di alto livello dell'analisi di sensibilità, mostrando l'Indice di Sobol di Ordine Totale (ST) for ogni parametro di input su tutti gli output scalari. Un valore ST più alto indica una maggiore influenza del parametro sull'output. Ciò consente un rapido confronto dell'importanza dei parametri tra i diversi risultati del modello.

{{ sobol_summary_table }}
{% else %}
Analisi Sobol omessa. Il disegno richiede {{ sobol_expected_samples }} risultati completi e validi.
{% endif %}

{% for output in scalar_analysis %}
---
#### 7.{{ loop.index }}. Analisi per l'Output: `{{ output.name }}`

**7.{{ loop.index }}.1. Distribuzione dell'Output**
> Il grafico sottostante visualizza la distribuzione di probabilità della variabile di output `{{ output.name }}` su tutte le simulazioni riuscite. Combina due diverse visualizzazioni della distribuzione dei dati:
> - **Istogramma (barre blu):** Le barre rappresentano la frequenza dei valori di output, raggruppati in intervalli discreti o "bin". Ciò fornisce una visione diretta di quante esecuzioni di simulazione hanno prodotto output all'interno di un intervallo specifico.
> - **Stima di Densità Kernel (KDE) (linea blu):** La linea continua è una stima smussata della funzione di densità di probabilità dell'output. Aiuta a visualizzare la forma sottostante della distribuzione, indipendentemente dalla scelta dei bin, mostrando chiaramente picchi (modi) e asimmetria. Insieme, questi elementi aiutano a identificare la natura della risposta del modello (ad esempio, se è unimodale, multimodale o asimmetrica).

![Istogramma di {{ output.name }}]({{ output.histogram_path }})

{% if output.scatter_plot_path %}
**7.{{ loop.index }}.2. Relazioni Input-Output**
> I grafici sottostanti visualizzano la relazione tra ciascun parametro di input e l'output `{{ output.name }}`. Sono essenziali per comprendere la natura e la forza delle correlazioni.
>
> Ogni sottografico contiene tre elementi chiave:
> - **Punti di Dispersione (punti blu):** Ogni punto rappresenta una singola esecuzione della simulazione, tracciando il suo specifico valore di input (asse x) rispetto al valore di output risultante (asse y). La dispersione di questi punti mostra la varianza complessiva nella risposta del modello.
> - **Linea di Regressione Lineare (rossa):** Questa linea rappresenta la tendenza lineare di migliore adattamento attraverso i punti dati. La sua pendenza indica la natura della relazione: una pendenza ascendente suggerisce una correlazione positiva (all'aumentare dell'input, l'output tende ad aumentare), mentre una pendenza discendente suggerisce una correlazione negativa.
> - **Intervallo di Confidenza (sfumatura rossa chiara):** Questa banda rappresenta l'intervallo di confidenza al 95% per la linea di regressione. Visualizza l'incertezza nella tendenza stimata. Una banda più ampia indica una maggiore dispersione nei dati e meno certezza sulla linea di tendenza, mentre una banda più stretta significa una tendenza più sicura e statisticamente significativa.

![Grafici a Dispersione Input vs. {{ output.name }}]({{ output.scatter_plot_path }})

{% endif %}
{% if output.sobol_enabled %}
**7.{{ loop.index }}.3. Analisi di Sensibilità Globale (Sobol)**

È stata eseguita un'Analisi di Sensibilità Globale (GSA) utilizzando il metodo di Sobol per quantificare l'influenza di ciascun parametro di input sull'output `{{ output.name }}`. Due indici principali sono presentati nel seguente grafico a barre.

![Indici di Sobol per {{ output.name }}]({{ output.sobol_plot_path }})


**Effetti di Interazione Principali (Indici di Secondo Ordine, S2):**
La mappa di calore sottostante mostra la forza delle interazioni tra coppie di parametri. Un valore elevato di S2 per una coppia $(X_i, X_j)$ indica che il loro effetto combinato è significativamente diverso dalla somma dei loro effetti individuali.

![Indici di Sobol di Secondo Ordine per {{ output.name }}]({{ output.sobol_s2_plot_path }})
{% endif %}
{% endfor %}

---

{% if clustering_analysis.enabled and 'k_optimal' in clustering_analysis %}
### 8. Scoperta di Pattern Comportamentali Emergenti

Per andare oltre l'analisi delle singole variabili e comprendere il comportamento di alto livello del modello, è stato applicato l'apprendimento automatico non supervisionato ai risultati della simulazione. L'obiettivo è identificare automaticamente gruppi distinti (cluster) di risultati e quindi determinare le "ricette" di parametri di input che li producono. Questo può rivelare strutture nascoste, come diversi regimi operativi o modalità di fallimento.

**8.1. Selezione del Numero Ottimale di Cluster ({{ clustering_analysis.algorithm | upper }})**

Un passo fondamentale nel clustering è determinare il numero ottimale di cluster, `k`, che descrive meglio il raggruppamento naturale all'interno dei dati. Un modello troppo semplice (basso `k`) potrebbe trascurare strutture importanti, mentre uno troppo complesso (alto `k`) potrebbe sovradattarsi al rumore.

{% if clustering_analysis.algorithm == 'gmm' %}
> Abbiamo utilizzato i **Modelli di Mistura Gaussiana (GMM)** e il **Criterio di Informazione Bayesiano (BIC)** per trovare il numero più probabile di cluster. Il GMM è un modello probabilistico flessibile e un punteggio BIC più basso indica un migliore equilibrio tra l'adattamento del modello e la sua complessità. Il modello è stato testato per un intervallo di conteggi di cluster da 1 a {{ clustering_analysis.gmm_max_k }}.

![Grafico Punteggio BIC per GMM]({{ clustering_analysis.bic_plot_path }})
*(Il punteggio BIC è minimizzato a **k = {{ clustering_analysis.k_optimal }}**, suggerendo che i dati sono meglio descritti da **{{ clustering_analysis.k_optimal }}** cluster distinti.)*

{% elif clustering_analysis.algorithm == 'kmeans' %}
> Abbiamo utilizzato il **Metodo del Gomito** e il **Punteggio di Silhouette** con l'algoritmo K-Means per stimare il numero ottimale di cluster. Il "gomito" nel grafico dell'inerzia (a sinistra) suggerisce un punto di rendimenti decrescenti per l'aggiunta di ulteriori cluster. Il punteggio di silhouette (a destra) misura quanto ben separati sono i cluster risultanti.

![Grafici Diagnostici K-Means]({{ clustering_analysis.kmeans_diag_plot_path }})
*(Grafici diagnostici per K-Means. Sulla base di questi, k = **{{ clustering_analysis.k_optimal }}** è stato selezionato per l'analisi finale.)*
{% endif %}

**8.2. Risultati del Clustering degli Output**

{% if clustering_analysis.k_optimal > 1 %}
> Sulla base dell'analisi precedente, le simulazioni sono state raggruppate in **{{ clustering_analysis.k_optimal }}** cluster comportamentali distinti utilizzando l'algoritmo {{ clustering_analysis.algorithm | upper }}. Il grafico a dispersione sottostante visualizza questi cluster nello spazio degli output.

![Cluster nello Spazio degli Output]({{ clustering_analysis.cluster_plot_path }})
*(Visualizzazione dei {{ clustering_analysis.k_optimal }} cluster. Ogni punto rappresenta una simulazione, colorata in base al cluster assegnato.)*

**8.3. Caratterizzazione dei Cluster: Profili dei Parametri di Input**
> Quali condizioni di input portano a ciascun comportamento distinto? Il grafico sottostante mostra i valori tipici dei parametri di input per ogni cluster identificato. I valori sono normalizzati da 0 (min) a 1 (max) per il confronto su scale diverse. Ciò rivela la "ricetta" per ogni regime comportamentale.

![Profili di Input dei Cluster]({{ clustering_analysis.profile_plot_path }})
*(Un grafico a coordinate parallele che mostra il profilo dei parametri di input per ciascun cluster. Si possono osservare pattern distinti (ad esempio, il Cluster 0 potrebbe essere caratterizzato da valori elevati di un parametro e bassi di un altro).)*

**8.4. Regole Interpretabili: Classificazione con Albero Decisionale**
> Per rendere queste "ricette" più esplicite, è stato addestrato un classificatore ad albero decisionale per prevedere l'appartenenza a un cluster a partire dai parametri di input. Questo modello fornisce un insieme di regole semplici e leggibili dall'uomo che spiegano cosa spinge la simulazione verso diversi regimi comportamentali.

![Classificatore ad Albero Decisionale]({{ clustering_analysis.tree_plot_path }})

{% else %}
> L'analisi ha concluso che il numero ottimale di cluster è **1**. Ciò indica che, sulla base delle variabili di output selezionate, il modello esibisce un **singolo regime comportamentale continuo** piuttosto che gruppi distinti e separati. I risultati della simulazione formano un unico gruppo coeso e, pertanto, un'ulteriore caratterizzazione dei cluster non è applicabile.
{% endif %}
{% elif clustering_analysis.enabled %}
### 8. Scoperta di Pattern Comportamentali Emergenti
> L'analisi di clustering era abilitata ma non è stato possibile completarla. Ciò potrebbe essere dovuto a un numero insufficiente di punti dati o ad altri problemi. Si prega di controllare l'output della console per eventuali avvisi.
{% endif %}

{% if bayesian_inversion %}
### Inversione bayesiana da mappe osservate

- **Membri confrontati:** {{ bayesian_inversion.members }} / {{ bayesian_inversion.expected_members }}
{% for dataset in bayesian_inversion.datasets %}
- **{{ "Estensione" if dataset.settings.mode == "binary" else "Spessori" }}.** Osservazione `{{ dataset.observed_raster }}`, mappa simulata `{{ dataset.simulated_raster }}`, {{ dataset.observed_cells }} celle valide e {{ dataset.effective_cells }} celle effettive{% if dataset.final_time is not none %}, a {{ dataset.final_time }} s{% endif %}.
  Soglie nei rispettivi raster: simulata > {{ dataset.settings.simulated_threshold }}, osservata > {{ dataset.settings.observed_threshold }}.{% if dataset.settings.mode == "scalar" %} Nel confronto scalare {% if dataset.settings.apply_thresholds %}i valori sotto soglia o uguali alla soglia sono posti a zero{% else %}le soglie si applicano solo al confronto binario IoU{% endif %}.{% endif %}
{% endfor %}

{% if bayesian_inversion.log_parameters %}
Per i parametri campionati in scala logaritmica ({{ bayesian_inversion.log_parameters | join(', ') }}), densità, statistiche e MAP sono calcolati nella coordinata log₁₀. I punteggi per membro riportano anche i valori nelle unità originali.
{% endif %}

{% if bayesian_inversion.mode == 'joint' %}
La verosimiglianza congiunta è il prodotto delle due verosimiglianze, assumendo indipendenza condizionale degli errori tra i dataset. Le due analisi singole usano lo stesso insieme a priori.
{% endif %}

{% if bayesian_inversion.best %}
Il membro **{{ bayesian_inversion.best.sample_id }}** ha la verosimiglianza più alta.
{% if bayesian_inversion.map_sample_id is defined %}
Il membro **{{ bayesian_inversion.map_sample_id }}** ha la densità a posteriori più alta tra quelli simulati (MAP campionato).
{% endif %}

{% for dataset in bayesian_inversion.datasets %}
**{{ "Estensione" if dataset.settings.mode == "binary" else "Spessori" }}.** IoU {{ '%.3f' | format(dataset.iou) }}{% if dataset.rmse is not none %}, RMSE {{ '%.4g' | format(dataset.rmse) }} nelle unità del raster{% endif %}.

![Sovrapposizione delle estensioni osservata e simulata]({{ dataset.overlap_plot }})

L’arancione indica l’estensione osservata e il blu quella del membro con
la verosimiglianza più alta. I riempimenti trasparenti mostrano l’intersezione.
Le due estensioni sono definite dalle rispettive soglie.

![Mappa simulata con contorno osservato]({{ dataset.footprint_plot }})

![Osservazione, membro con il fit migliore e differenza]({{ dataset.comparison_plot }})
{% endfor %}

[Punteggi per membro]({{ bayesian_inversion.scores_path }})
{% endif %}

{% if bayesian_inversion.posterior_plot %}
I pesi di verosimiglianza aggiornano i campioni della distribuzione a priori.
La distribuzione a posteriori è un'approssimazione sui membri simulati.
La dimensione effettiva dei pesi è {{ '%.1f' | format(bayesian_inversion.ess) }}
su {{ bayesian_inversion.members }}. Valori bassi indicano che pochi membri
dominano l'inferenza.

{% if bayesian_inversion.mode == 'joint' %}
| Dati | Dimensione effettiva | Miglior fit | MAP |
| --- | ---: | ---: | ---: |
{% for posterior in bayesian_inversion.posterior_sets -%}
| {{ posterior.label }} | {{ '%.1f' | format(posterior.ess) }} | {{ posterior.best_id }} | {{ posterior.map_id }} |
{% endfor %}
{% endif %}

{{ bayesian_inversion.summary }}

[Statistiche dei parametri (CSV)]({{ bayesian_inversion.summary_path }})

I pannelli mostrano le densità marginali, l’intervallo credibile al 90%, la media, il membro con fit migliore e il MAP campionato. Un triangolo senza curva indica un posteriore concentrato che non consente una stima stabile della densità.

![Densità marginali a priori e a posteriori]({{ bayesian_inversion.posterior_plot }})
{% else %}
Le distribuzioni a posteriori vengono calcolate quando sono disponibili
tutte le mappe del disegno a priori.
{% endif %}
{% endif %}
