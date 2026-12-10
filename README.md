## Project Structure & Core Scripts
- **Grid_Search.m**: Performs a multi-objective parallel grid search optimization of network parameters ($J_E, J_I, a_E, b_E, d_E$) across experimental conditions, utilizing checkpointing and automated sequential filtering.
- **Classification.m**: Unified script to process experimental data via Bruno Toolbox or aggregate successful model permutations to compute Medians, IQRs, and statistical similarity metrics (L1 error, Cosine similarity, Chi-square).
- **FiringRate.m** & **FringRate_Comparison.m**: Computes population-level temporal firing rates, individual neuronal frequencies, and performs Wilcoxon rank-sum tests with Holm-Bonferroni correction.
- **ISI_Analysis.m**: Analyzes Inter-Spike Intervals (ISI), generates comparative histograms, and evaluates pairwise differences across conditions.
- **Raster_Plot.m**: Generates rate-sorted raster plots with high-performance vectorized line rendering.
- **Maps.m**: Visualizes spatial neuronal distribution maps alongside network topology (excitatory and inhibitory connections).
- **Recurrence_Analysis.m**: Computes PCA trajectories of smoothed neural activity and detects recurrence percentages and coalescence times.
- **Commun_PCA.m**: Fits a shared Principal Component Analysis (PCA) space across all conditions for direct, unifies multi-dimensional trajectory comparisons.
- **Parameter_Analysis.m**: Extracts optimal model parameters, filters successful permutations, and tracks paired deltas and trajectory changes across condition transitions.
- **Functions/**: Centralized repository of auxiliary functions:
  - format_spikes.m: standardized spike formatting
  - export_figure.m: multi-format figure exporting
  - get_project_colors.m: color consistency 
  - apply_holm_correction.m: statistical p-value corrections
  - evaluate_grid_point.m: Simulates and evaluates parameter combinations for network optimization
  - ReduceDataFx.m: Filters and prepares experimental spike recordings for Bruno Toolbox
  - RunBrunoAnalysis.m, fitMLEdistribution, Analyse_Spike_Train_Properties_MOD.m: Bruno et al. 2015 modified code


## Execution Workflow

To run the full pipeline from experimental data to optimized model analysis, follow these **3 sequential phases**. Make sure the `Functions/` directory and Bruno Toolbox are added to your MATLAB path before starting.

### Phase 1: Generate Experimental Targets (`mode_type = 'data'`)
The optimization engine requires experimental firing rates, neuronal classification percentages, and spatial coordinates as targets. Run the following two scripts first (in any order) with `mode_type = 'data'`:

1. **`FiringRate.m`**
   * Computes experimental population and per-neuron firing rates across all 4 conditions.
   * **Output**: `Firing_Rate_Results/Data/Complete_Firing_Rate_Results.mat` (stores target median frequencies and the path to experimental spatial positions `x`, `y`).
2. **`Classification.m`**
   * Reduces experimental recordings and runs Bruno Toolbox to classify neurons (`Non_oscillatory`, `Oscillator`, `Burster`, `Pauser`).
   * **Output**: `Bruno_Analysis/Class_data_Bruno.mat` (stores target classification percentages).

---

### Phase 2: Multi-Objective Grid Search Optimization
Once the Phase 1 target files exist, run the parameter optimization:

3. **`Grid_Search.m`**
   * Automatically loads the experimental targets generated in Phase 1.
   * Evaluates parameter combinations ($J_E, J_I, a_E, b_E, d_E$) in parallel using `red_izh_catalogo_permutado.m`.
   * Applies sequential filtering (firing rate tolerance followed by Bruno classification L1 error) and saves checkpoints automatically.
   * Re-runs the best parameter set per condition and exports the compiled model files.
   * **Output**: `Grid_Results/Models/Modelo_IZH_seed_XXX_perm_XXX.mat` and `Optimized_Models_Index.mat`.

---

### Phase 3: Model Analysis & Experimental Comparison (`mode_type = 'model'`)
With the optimized `.mat` models available in `Grid_Results/Models/`, switch `mode_type = 'model'` and run any of the analysis scripts in any order:

* **`Classification.m`**: Aggregates all successful permutations for a catalog seed, computes Median and IQR percentages, and evaluates statistical similarity against experimental data (L1 error, Cosine similarity, Chi-square test).
* **`FiringRate.m` & `FringRate_Comparison.m`**: Computes model firing rates and performs pairwise Wilcoxon signed-rank tests with Holm-Bonferroni correction.
* **`Parameter_Analysis.m`**: Tracks optimal parameter distributions, trajectories, and paired deltas across condition transitions.
* **`Commun_PCA.m`**: Fits a shared Principal Component Analysis (PCA) space across all 4 conditions to compare 2D/3D population trajectories.
* **`Recurrence_Analysis.m`**: Computes PCA-based recurrence matrices, recurrence percentages, and coalescence times.
* **`ISI_Analysis.m`**: Analyzes Inter-Spike Interval (ISI) distributions across conditions.
* **`Raster_Plot.m`**: Generates high-performance, rate-sorted raster plots.
* **`Maps.m`**: Plots spatial neuronal distributions and excitatory/inhibitory network connectivity.

> **Note:** Scripts such as `Commun_PCA.m`, `Recurrence_Analysis.m`, `ISI_Analysis.m`, `Raster_Plot.m`, and `Maps.m` can also be executed independently in `mode_type = 'data'` at any time to visualize experimental recordings.
