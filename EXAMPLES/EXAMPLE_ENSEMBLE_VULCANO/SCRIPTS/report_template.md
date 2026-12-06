# Vulcano Forgia Vecchia Landslide Ensemble — Technical Report
**Generation Date:** {{ generation_date }}

---

### 1. Executive Summary
This ensemble investigates granular landslide runout from Forgia Vecchia
under uncertain initial thickness and Voellmy basal resistance.

- **Workflow Execution Date:** {{ execution_date }}
- **Total Planned Simulations:** {{ total_planned_sims }}
- **Execution Status:** {{ completed_sims }} / {{ total_planned_sims }} ({{ completion_percentage }}%) successfully completed.
- **Analyzed Scalar Outputs:** `{{ scalar_outputs|join(', ') }}`
- **Analyzed Spatial Outputs:** `{{ spatial_outputs|join(', ') }}`

#### Key Findings
{% for finding in key_findings %}
- **Most Influential Parameters for `{{ finding.output }}`:** {{ finding.params }}
{% endfor %}
- **Identified Behavioral Clusters:** {{ clustering_summary }}

---

### 2. Parameter Space Definition and Sampling Quality
This section documents the experimental design.

{% if has_full_sobol_sample %}
**2.1. Sampling Methodology: Sobol Sequence with Saltelli's Algorithm**

> The input parameter sets for the ensemble were generated using the **`SALib`** Python library, a widely used package for sensitivity analysis. Specifically, the implementation combines a **Sobol sequence** with the **Saltelli sampling algorithm** to create a sample set optimally designed for variance-based global sensitivity analysis.
>
> A **Sobol sequence** is a type of quasi-random, low-discrepancy sequence. Unlike pure random numbers, Sobol sequences are designed to fill the parameter space as uniformly as possible, making them highly efficient for numerical integration and sensitivity analysis.
>
> The **Saltelli algorithm** is then used to structure these samples for the analysis. It takes two independent Sobol sequences (matrices A and B) and combines them to generate a final, larger sample set. The procedure, as implemented in `SALib`, generates `N * (2*D + 2)` total samples, where `N` is a base sample number and `D` is the number of continuous input parameters.
>
> This structured set includes:
> 1.  The points from the original matrix A.
> 2.  The points from the original matrix B.
> 3.  A series of "hybrid" points, where each point is mostly from matrix A but has one parameter's value taken from the corresponding row in matrix B.
>
> This specific arrangement is a requirement for the Sobol analysis method, as it allows for the efficient and robust calculation of:
> -   **First-order indices (S1):** The direct effect of a parameter.
> -   **Total-order indices (ST):** The total effect of a parameter, including all its interactions with other parameters.
>
> In summary, the use of the `SALib` library to implement a **Sobol sequence** with the **Saltelli algorithm** ensures that the experimental design is optimally tailored for the subsequent Sobol sensitivity analysis, providing a rigorous and reproducible foundation for quantifying parameter influence.

{% else %}
This report describes the available members. The complete Sobol design requires {{ sobol_expected_samples }} samples.
{% endif %}

**2.2. Parameter Definitions**

**Continuous Parameters:**
{{ param_table_continuous }}

**Discrete Parameters:**
{{ param_table_discrete }}

{% if pair_plot_path %}
**2.3. Sample Space Visualization**
> The following pair plot visualizes the generated sample space, showing univariate distributions (diagonal) and bivariate relationships (off-diagonal).

![Pair Plot of Sampled Parameters]({{ pair_plot_path }})

{% endif %}

**2.4. Input Parameter Correlations (Spearman's ρ)**
> To verify the quality of the sampling, we computed the Spearman rank correlation between all input parameters. Values close to zero indicate that the parameters were sampled independently.

![Input Parameter Correlation Heatmap]({{ input_corr_plot_path }})

---

### 3. Simulation Execution Diagnostics

**3.1. Completion Status**
-   **Total Planned:** {{ total_planned_sims }}
-   **Successfully Completed:** {{ completed_sims }}
-   **Failed or Missing:** {{ failed_sims }}

{% if failed_sims > 0 %}
**Analysis of Failed Runs**
> The following plots compare the distribution of input parameters for successful versus failed runs. This can help diagnose if failures are correlated with specific regions of the parameter space.

{% for plot_path in failure_analysis_plots %}
![Failure Analysis Plot]({{ plot_path }})
{% endfor %}
{% endif %}

{% if timing_analysis.enabled %}
**3.2. Execution Time Analysis**
> The wall-clock execution time was recorded for each successful simulation. The table below summarizes the key statistics of the run times.

{{ timing_analysis.stats_table }}

> The histogram below visualizes the distribution of the execution times. This can help identify if certain simulation setups lead to significantly longer run times.

![Execution Time Distribution]({{ timing_analysis.histogram_path }})

> To investigate which input parameters influence the computational cost, the following scatter plots show the relationship between each continuous input parameter and the simulation execution time.

![Execution Time vs Input Parameters]({{ timing_analysis.scatter_plot_path }})
{% endif %}

---

---

### 4. Representative Simulation Outputs

To provide concrete examples of simulation outputs, representative runs were selected. 
{% if representative_runs.is_grouped %}
A representative "median run" was identified for each category of the discrete parameter `{{ representative_runs.grouping_variable }}`.
{% else %}
A single "median run" was identified for the entire ensemble.
{% endif %}
This selection is based on finding the real simulation whose continuous input parameters are collectively closest to the median of the relevant group.

{% for run in representative_runs.runs %}
---
#### **Representative Run for `{{ run.group_name }}`**

The selected run is **`ensemble.{{ run.id }}`**. The table below compares its input parameter values to the calculated median values for its group.

**Parameter Comparison for `{{ run.group_name }}`:**
{{ run.params_table }}

**Scalar Outputs:**
{{ run.scalar_outputs_table }}

**Spatial Outputs:**
> {% if run.hillshade_enabled %}A hillshade of the background DEM has been added for context.{% endif %}

{% for plot in run.spatial_plots %}
![{{ plot.name }} for {{ run.group_name }}]({{ plot.path }})
*(Caption: {{ plot.description }} map for the representative run of group `{{ run.group_name }}`.)*
{% endfor %}
{% endfor %}

---

### 5. Statistical Analysis of Spatial Outputs
This section presents aggregated results for each map type.

> The following four maps provide different statistical perspectives on the spatial distribution of the variables. All `NODATA` values have been treated as zero in these calculations.
>
> - **Mean Map (Top-Left):** This map shows the **average value** of variable of interest at each pixel, calculated across all simulations. It represents the most likely or expected spatial outcome based on the explored parameter space.
>
> - **Standard Deviation Map (Top-Right):** This map visualizes the **variability or uncertainty** at each pixel. High values indicate locations where the simulation results for variable of interest were highly sensitive to changes in the input parameters. Conversely, low values indicate areas where the model's output was stable and consistent across the ensemble. This is a powerful tool for identifying regions of high model uncertainty.
>
> - **90th Percentile Map (Bottom-Left):** This map represents a **"reasonable worst-case" scenario**. At each pixel, the value shown is the one that was exceeded in only 10% of the simulations. This is a common metric in risk assessment, as it provides a conservative but plausible estimate of the potential extent and intensity of the phenomenon.
>
> - **Probability > 0 Map (Bottom-Right):** This map shows the **frequency** with which each pixel had a value greater than zero. A value of 1.0 (100%) means the pixel was "active" in every single simulation, while a value of 0.5 (50%) means it was active in half of the runs. This map effectively outlines the total potential "footprint" of the phenomenon and highlights the marginal or transitional zones where activation is uncertain.

{% for output in spatial_analysis %}
---
##### 5.{{ loop.index }}. Analysis for Map Type: `{{ output.name }}`

{% for plot in output.stat_map_plots %}
![Statistical Maps for {{ output.name }} ({{ plot.group_name }})]({{ plot.path }})
*(Caption: Statistical maps for `{{ output.name }}` calculated for the **{{ plot.group_name }}**. Top-Left: Mean, Top-Right: Standard Deviation (Uncertainty), Bottom-Left: 90th Percentile (Worst-Case), Bottom-Right: Probability > 0)*
{% endfor %}
{% endfor %}

---

### 6. Probabilistic Analysis of Binary Outputs
> This section analyzes the ensemble of binary maps... For each type, probability maps were generated for the entire ensemble (Global) and, if applicable, for each subgroup defined by the discrete grouping variable.

{% for analysis in binary_map_analysis %}
---
**Analysis for Binary Map: `{{ analysis.map_name }}`**

> The maps below show the probability of `{{ analysis.description }}`. Areas with a probability near 1.0 (bright yellow) were consistently active, while areas with intermediate probabilities (blue/green) were active only in a fraction of the simulations, indicating higher uncertainty.

{% for plot in analysis.plots %}
![Probability Map for {{ analysis.map_name }} ({{ plot.group_name }})]({{ plot.path }})
*(Caption: Probability map for `{{ analysis.description }}`. This map shows the result specifically for the **{{ plot.group_name }}**.)*
{% endfor %}
{% endfor %}

---

### 7. Point of Interest (POI) Analysis

> For specific locations of interest, a quantitative risk analysis was performed. This provides targeted insights at critical locations, complementing the overall spatial analysis. The following points, defined in `CONFIG/maps_to_process.json`, were analyzed:

{{ poi_summary.coordinates_table }}

{% if poi_summary.location_map_path %}
> The map below shows the location of each Point of Interest overlaid on the background Digital Elevation Model for geographic context.

![POI Location Map]({{ poi_summary.location_map_path }})
*(Caption: Location of the specified Points of Interest.)*
{% endif %}

> For each spatial output, the full distribution of values from all successful simulations was extracted at these points.

{% if poi_summary.binary_stats_table_global %}
**7.1. Occurrence Probability for Binary Maps**
> The table below shows the **global probability** (frequency of occurrence of value `1`) at each POI, calculated over the entire ensemble.

{{ poi_summary.binary_stats_table_global }}
{% endif %}

{% if poi_summary.binary_stats_tables_grouped %}
> To understand how discrete choices affect risk, the following tables show the same probabilities, but **stratified** by the values of the discrete grouping variable `{{ poi_summary.grouping_variable }}`. This highlights how the probability at a specific point changes under different scenarios.

{% for group_table in poi_summary.binary_stats_tables_grouped %}
**Probabilities for `{{ group_table.group_name }}`:**
{{ group_table.table }}
{% endfor %}
{% endif %}

{% for analysis in poi_analysis %}
---
**Analysis for Scalar Map Type: `{{ analysis.map_name }}`**

> The table below summarizes key statistics for `{{ analysis.map_name }}` at each Point of Interest. This allows for a direct quantitative comparison of expected values and variability across critical locations.

{{ analysis.stats_table }}

> The following exceedance probability curves provide a more detailed view of the risk profile. Each curve shows the probability (Y-axis) that the value of `{{ analysis.map_name }}` will exceed a certain threshold (X-axis) at that specific point.

![Exceedance Curves for {{ analysis.map_name }}]({{ analysis.plot_path }})
*(Caption: Exceedance probability curves for `{{ analysis.map_name }}` at the specified points of interest.)*
{% endfor %}

### 8. Analysis of Scalar Outputs
This section provides a detailed analysis for each scalar output variable found in `results.csv`.

{% if is_sobol_performed %}
> Global Sensitivity Analysis (GSA) was performed using the Sobol method to quantify the influence of each input parameter on the output parameters. The Sobol method is a variance-based technique that decomposes the total variance of the model output into fractions that can be attributed to individual input parameters or their interactions.
>
> Two main indices presented in the report are:
>
> #### First-Order Index (S1)
> The first-order index, $S_i$, measures the direct contribution of a single parameter $X_i$ to the total variance of the output $Y$. It represents the "main effect" of the parameter, excluding any effects from its interactions with other parameters. In practical terms, $S_i$ quantifies the expected reduction in the output variance if we could fix the parameter $X_i$ to its true value.
> 
> It is calculated as:
> $$ S_i = \frac{V_{X_i}(E_{X_{\sim i}}[Y|X_i])}{V(Y)} $$
> 
> Where:
> - $V(Y)$ is the total variance of the model output.
> - $E_{X_{\sim i}}[Y|X_i]$ is the expected value (mean) of the output $Y$ when the parameter $X_i$ is fixed, averaged over all other parameters ($X_{\sim i}$).
> - $V_{X_i}(...)$ is the variance of this conditional expectation, taken over all possible values of $X_i$.
>
> #### Total-Order Index (ST)
> The total-order index, $ST_i$, measures the total contribution of a parameter $X_i$ to the output variance, including its direct main effect **and** all effects from its interactions with any other combination of parameters. It is the most comprehensive measure of a parameter's importance. A low $ST_i$ value (close to zero) indicates that the parameter $X_i$ is non-influential and could potentially be fixed in future analyses without significant loss of information.
> 
> It is calculated as:
> $$ ST_i = \frac{E_{X_{\sim i}}[V_{X_i}(Y|X_{\sim i})]}{V(Y)} = 1 - \frac{V_{X_{\sim i}}(E_{X_i}[Y|X_{\sim i}])}{V(Y)} $$
> 
> Where:
> - $E_{X_{\sim i}}[V_{X_i}(Y|X_{\sim i})]$ represents the expected remaining variance of $Y$ if we could fix all parameters *except* for $X_i$.
>
> #### How to Interpret the Results
> - **High S1:** The parameter has a strong, independent influence on the output.
> - **High ST but low S1:** The parameter is influential primarily through its **interactions** with other parameters. The difference ($ST_i - S_i$) quantifies the strength of these interactions.
> - **Low ST:** The parameter has a negligible effect on the output variance within the sampled range.
> - **Sum of S1 indices ($\sum S_i$):** If the sum of all first-order indices is close to 1, the model is largely additive (interactions are not significant). If the sum is much less than 1, interactions play a major role in the model's behavior.


**8.1. Summary of Total-Order Sensitivity Indices (ST)**
> The table below provides a high-level summary of the sensitivity analysis, showing the Total-Order Sobol Index (ST) for each input parameter across all scalar outputs. A higher ST value indicates a greater influence of the parameter on the output. This allows for a quick comparison of parameter importance across different model results.

{{ sobol_summary_table }}
{% else %}
Sobol analysis is pending a complete design. {{ sobol_skip_reason }}
{% endif %}

{% for output in scalar_analysis %}
---
#### 8.{{ loop.index }}. Analysis for Output: `{{ output.name }}`

**8.{{ loop.index }}.1. Output Distribution**
> The plot below visualizes the probability distribution of the output variable `{{ output.name }}` across all successful simulations. It combines two different views of the data's distribution:
> - **Histogram (blue bars):** The bars represent the frequency of output values, grouped into discrete intervals or "bins". This provides a direct look at how many simulation runs resulted in outputs within a specific range.
> - **Kernel Density Estimate (KDE) (blue line):** The continuous line is a smoothed estimate of the probability density function of the output. It helps to visualize the underlying shape of the distribution, independent of the choice of bins, clearly showing peaks (modes) and skewness. Together, these elements help to identify the nature of the model's response (e.g., whether it is unimodal, multimodal, or skewed).

![Histogram of {{ output.name }}]({{ output.histogram_path }})

{% if output.scatter_plot_path %}
**8.{{ loop.index }}.2. Input-Output Relationships**
> The plots below visualize the relationship between each input parameter and the output `{{ output.name }}`. They are essential for understanding the nature and strength of the correlations.
>
> Each subplot contains three key elements:
> - **Scatter Points (blue dots):** Each point represents a single simulation run, plotting its specific input value (x-axis) against its resulting output value (y-axis). The spread of these points shows the overall variance in the model's response.
> - **Linear Regression Line (red):** This line represents the best-fit linear trend through the data points. Its slope indicates the nature of the relationship: an upward slope suggests a positive correlation (as the input increases, the output tends to increase), while a downward slope suggests a negative correlation.
> - **Confidence Interval (light red shade):** This band represents the 95% confidence interval for the regression line. It visualizes the uncertainty in the estimated trend. A wider band indicates more scatter in the data and less certainty about the trend line, while a narrower band signifies a more confident and statistically significant trend.

![Scatter Plots Input vs. {{ output.name }}]({{ output.scatter_plot_path }})

{% endif %}
{% if output.sobol_enabled %}
**8.{{ loop.index }}.3. Global Sensitivity Analysis (Sobol)**

Global Sensitivity Analysis (GSA) was performed using the Sobol method to quantify the influence of each input parameter on the output `{{ output.name }}`. Two main indices are presented in the following bar chart.

![Sobol Indices for {{ output.name }}]({{ output.sobol_plot_path }})


**Main Interaction Effects (Second-Order Indices, S2):**
The heatmap below shows the strength of interactions between pairs of parameters. A high value for S2 for a pair $(X_i, X_j)$ indicates that their combined effect is significantly different from the sum of their individual effects.

![Sobol Second-Order Indices for {{ output.name }}]({{ output.sobol_s2_plot_path }})
{% endif %}
{% endfor %}

---

{% if clustering_analysis.enabled and 'k_optimal' in clustering_analysis %}
### 9. Discovery of Emergent Behavior Patterns

To move beyond analyzing individual variables and understand the model's high-level behavior, unsupervised machine learning was applied to the simulation outcomes. The goal is to automatically identify distinct groups (clusters) of results and then determine the input parameter "recipes" that produce them. This can reveal hidden structures, such as different operational regimes or failure modes.

**9.1. Optimal Cluster Number Selection ({{ clustering_analysis.algorithm | upper }})**

A critical step in clustering is determining the optimal number of clusters, `k`, that best describes the natural grouping within the data. A model that is too simple (low `k`) may overlook important structures, while one that is too complex (high `k`) may overfit to noise.

{% if clustering_analysis.algorithm == 'gmm' %}
> We employed **Gaussian Mixture Models (GMM)** and the **Bayesian Information Criterion (BIC)** to find the most probable number of clusters. GMM is a flexible probabilistic model, and a lower BIC score indicates a better balance between model fit and complexity. The model was tested for a range of cluster counts from 1 to {{ clustering_analysis.gmm_max_k }}.

![GMM BIC Score Plot]({{ clustering_analysis.bic_plot_path }})
*(The BIC score is minimized at **k = {{ clustering_analysis.k_optimal }}**, suggesting that the data is best described by **{{ clustering_analysis.k_optimal }}** distinct cluster(s).)*

{% elif clustering_analysis.algorithm == 'kmeans' %}
> We used the **Elbow Method** and **Silhouette Score** with the K-Means algorithm to estimate the optimal number of clusters. The "elbow" in the inertia plot (left) suggests a point of diminishing returns for adding more clusters. The silhouette score (right) measures how well-separated the resulting clusters are.

![K-Means Diagnostic Plots]({{ clustering_analysis.kmeans_diag_plot_path }})
*(Diagnostic plots for K-Means. Based on these, k = **{{ clustering_analysis.k_optimal }}** was selected for the final analysis.)*
{% endif %}

**9.2. Outcome Clustering Results**

{% if clustering_analysis.k_optimal > 1 %}
> Based on the analysis above, the simulations were grouped into **{{ clustering_analysis.k_optimal }}** distinct behavioral clusters using the {{ clustering_analysis.algorithm | upper }} algorithm. The scatter plot below visualizes these clusters in the output space.

![Output Space Clusters]({{ clustering_analysis.cluster_plot_path }})
*(Visualization of the {{ clustering_analysis.k_optimal }} clusters. Each point represents one simulation, colored by its assigned cluster.)*

**9.3. Cluster Characterization: Input Parameter Profiles**
> What input conditions lead to each distinct behavior? The plot below shows the typical input parameter values for each identified cluster. Values are normalized from 0 (min) to 1 (max) for comparison across different scales. This reveals the "recipe" for each behavioral regime.

![Cluster Input Profiles]({{ clustering_analysis.profile_plot_path }})
*(A parallel coordinates plot showing the input parameter profile for each cluster. Distinct patterns can be seen (e.g., Cluster 0 may be characterized by high values of one parameter and low values of another).)*

**9.4. Interpretable Rules: Decision Tree Classification**
> To make these "recipes" more explicit, a decision tree classifier was trained to predict cluster membership from the input parameters. This model provides a set of simple, human-readable rules that explain what drives the simulation into different behavioral regimes.

![Decision Tree Classifier]({{ clustering_analysis.tree_plot_path }})

{% else %}
> The analysis concluded that the optimal number of clusters is **1**. This indicates that, based on the selected output variables, the model exhibits a **single, continuous behavioral regime** rather than distinct, separate groups. The simulation outcomes form a single cohesive group, and therefore, further cluster characterization is not applicable.
{% endif %}
{% elif clustering_analysis.enabled %}
### 9. Discovery of Emergent Behavior Patterns
> The clustering analysis was enabled but could not be completed. This may be due to an insufficient number of data points or other issues. Please check the console output for warnings.
{% endif %}

{% if bayesian_inversion %}
### Bayesian inversion against an observed raster

- **Members compared:** {{ bayesian_inversion.members }} / {{ bayesian_inversion.expected_members }}
{% for dataset in bayesian_inversion.datasets %}
- **{{ "Extent" if dataset.settings.mode == "binary" else "Thickness" }}.** Observation `{{ dataset.observed_raster }}`, simulated raster `{{ dataset.simulated_raster }}`, {{ dataset.observed_cells }} valid cells and {{ dataset.effective_cells }} effective cells{% if dataset.final_time is not none %}, at {{ dataset.final_time }} s{% endif %}.
  Thresholds in the respective raster units: simulated > {{ dataset.settings.simulated_threshold }}, observed > {{ dataset.settings.observed_threshold }}.{% if dataset.settings.mode == "scalar" %} For the scalar comparison, {% if dataset.settings.apply_thresholds %}values at or below their threshold are set to zero{% else %}thresholds apply only to the binary IoU metric{% endif %}.{% endif %}
{% endfor %}

{% if bayesian_inversion.log_parameters %}
For log-sampled parameters ({{ bayesian_inversion.log_parameters | join(', ') }}), densities, statistics and the MAP use the log₁₀ coordinate. Member scores also retain values in the original units.
{% endif %}

{% if bayesian_inversion.mode == 'joint' %}
The joint likelihood is the product of the two likelihoods and assumes conditionally independent errors between the datasets. Both individual analyses use the same sampled prior.
{% endif %}

{% if bayesian_inversion.best %}
Member **{{ bayesian_inversion.best.sample_id }}** has the highest likelihood.
{% if bayesian_inversion.map_sample_id is defined %}
Member **{{ bayesian_inversion.map_sample_id }}** has the highest posterior density among the simulated members (sampled MAP).
{% endif %}

{% for dataset in bayesian_inversion.datasets %}
**{{ "Extent" if dataset.settings.mode == "binary" else "Thickness" }}.** IoU {{ '%.3f' | format(dataset.iou) }}{% if dataset.rmse is not none %}, RMSE {{ '%.4g' | format(dataset.rmse) }} in raster units{% endif %}.

![Overlay of the observed and simulated footprints]({{ dataset.overlap_plot }})

Orange shows the observed extent and blue shows the highest-likelihood
member. The transparent fills reveal the overlap. Each footprint uses its
configured threshold.

![Simulated map with the observed outline]({{ dataset.footprint_plot }})

![Observation, best member and difference]({{ dataset.comparison_plot }})
{% endfor %}

[Member scores]({{ bayesian_inversion.scores_path }})
{% endif %}

{% if bayesian_inversion.posterior_plot %}
Likelihood weights update the sampled prior. The posterior is an approximation
over the simulated members. The effective sample size of the weights is
{{ '%.1f' | format(bayesian_inversion.ess) }} out of {{ bayesian_inversion.members }}.
Low values indicate that a few members dominate the inference.

{% if bayesian_inversion.mode == 'joint' %}
| Data | Effective sample size | Best fit | MAP |
| --- | ---: | ---: | ---: |
{% for posterior in bayesian_inversion.posterior_sets -%}
| {{ posterior.label }} | {{ '%.1f' | format(posterior.ess) }} | {{ posterior.best_id }} | {{ posterior.map_id }} |
{% endfor %}
{% endif %}

{{ bayesian_inversion.summary }}

[Parameter statistics (CSV)]({{ bayesian_inversion.summary_path }})

The panels show marginal densities, the 90% credible interval, the mean, the best fit and the sampled MAP. A triangle without a curve marks a concentrated posterior with no stable density estimate.

![Prior and posterior marginal densities]({{ bayesian_inversion.posterior_plot }})
{% else %}
Posterior distributions are calculated when all maps in the prior design are available.
{% endif %}
{% endif %}
