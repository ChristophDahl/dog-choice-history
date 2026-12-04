# Choice history and spatial preferences in quantity discrimination in dogs

Reproduction package for the study *Beyond the current stimulus: Choice history and spatial preferences in quantity discrimination in dogs*, by Jennifer D. Mugleston, Shin-Miau Huang and Christoph D. Dahl.

This repository contains the frozen, pseudonymised trial data, the original model-fitting implementation and reference numerical exports, including the scheduled-break analysis. 

## Quick start (MATLAB R2020a)

Unzip or clone the repository into a new directory. In MATLAB, set Current Folder to that directory and run:

```matlab
restoredefaultpath; clear functions; rehash
addpath(pwd)
reproduce_figures
```

This builds `outputs/reference/all` from the included data and CSV archives, verifies the common trial identities, and creates `figures/publication_final_a2/fig01` through `fig06` plus `figS01`. It does **not** refit models. The complete-figure exporter uses `exportgraphics` for vector PDF, 300-dpi PNG and 600-dpi TIFF, and `print` for EPS. Editable `.fig` files are also saved. Arial must be installed. Figure 7 is a separate editable TikZ source (`figures/fig07_conceptual.tex`), also embedded in the outlook candidate manuscript. Compile it using a TeX distribution with TikZ and standalone; it contains no empirical data.

Do not use `addpath(genpath(pwd))`: it adds generated duplicate workspace copies of the same functions. The setup function adds only the appropriate workspace and its two estimator directories. Run a fresh MATLAB session for a different workspace mode if necessary.

## Independently verify the archived results

Optional Python 3.10+ environment (pandas and NumPy; no MATLAB needed for this step):

```sh
python -m pip install -r requirements.txt
python tools/verify_release.py
python tools/build_final_inventory.py
```

The verification checks the data and reproduces all 35 frozen aggregate publication tables. The last command writes regenerated tables under `outputs/rebuilt_reference_inputs`. These checks reproduce the numerical summaries from the archived model outputs; they are not new numerical fits. The exact archive-to-table provenance is in `reference/publication_final_inputs/source_manifest.csv` and `results_inventory.csv`.

## Refit the models from the included data

In a fresh MATLAB session at the repository root:

```matlab
restoredefaultpath; clear functions; rehash
addpath(pwd)
workspace = setup_repository('recompute');
reproduce_analysis('baseline')
reproduce_analysis('sequence')
reproduce_analysis('uncertainty')
reproduce_analysis('extended')
reproduce_analysis('bootstrap')
reproduce_analysis('individual')
reproduce_analysis('recovery')
reproduce_analysis('break')
```

Or use `reproduce_analysis('all')`. The full refit includes 2,200 original bootstrap refits, 1,600 extended bootstrap refits, 400 final hierarchical simulations (plus earlier recovery controls), and 600 scheduled-break bootstrap refits. This can be computationally expensive. The drivers preserve the original seeds and replicate counts. Several stages use checkpoints; some bootstrap stages deliberately refuse to overwrite an existing run directory. On restarting, consult the underlying driver rather than deleting results blindly. No cached archived fits are supplied to the recomputation workspace. Source models use nested adaptive Gaussian-Hermite quadrature and the included base-MATLAB numerical routines. This code was originally used in MATLAB R2020a Update 5; the portable orchestration and tight exports have not yet been executed in MATLAB. `docs/reproduction.md` provides the result mapping and limitations.

## Repository contents

- `data/cleaned/`: scheduled quantity choices and analysis-relevant dog covariates, pseudonymised; no names or raw owner records.
- `data/snapshot/`: authoritative 1,813 valid discrimination choices, original folds, all 1,830 scheduled trials, and detection/training table needed by the legacy audit. Detection trials are not part of the reported discrimination analyses.
- `code/workspace_template/`: original quantity-only analysis and numerical estimator functions, copied locally by setup.
- `run_a2_*.m`, `a2_*.m`: sequential, hierarchical, bootstrap, recovery, sensitivity and publication figure code.
- `reference/archives/`: pseudonymised CSV-only exports of the validated analysis runs; no raw MATLAB checkpoints.
- `reference/publication_final_inputs/`: numerical tables used in publication figures and results.
- `tools/`: numerical inventory regeneration and release checks.
- `docs/`: data dictionary, analysis mapping and release notes.

The data use the dog's viewpoint for signed choice and target direction. Recorded trial chronology is used within dog–modality cells only; missing choices break history and no cross-modality ordering is assumed. Correctness is not an independently manipulated reward. The scheduled-break sensitivity reset additionally excludes transitions across trials 10/11 and 20/21. Known-dog folds and chronological one-step prediction are different evaluation schemes and must not be pooled.

## License

The MATLAB analysis code and Python verification tools
are released under the [MIT License](LICENSE).

Copyright (c) 2026 Christoph D. Dahl.

The accompanying behavioural data, numerical results
and figures are subject to separate licensing terms.
A Creative Commons Attribution 4.0 International
(CC BY 4.0) licence is intended, subject to approval
by the authors and confirmation of the applicable
ethical and data-sharing requirements.

## Release and citation

This repository accompanies the manuscript:

Mugleston, J. D., Huang, S.-M., & Dahl, C. D.
Beyond the current stimulus: Choice history and spatial
preferences in quantity discrimination in dogs.

The article DOI and permanent repository release DOI
will be added once available. The final version of this
repository will be archived through Zenodo.

When using the data or code, please cite both the
associated publication and the archived repository release.

The repository includes the numerical reference results
underlying the manuscript. Independent numerical
reproduction through the standalone MATLAB pipeline
remains to be verified.


