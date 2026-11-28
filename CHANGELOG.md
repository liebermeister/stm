# Changelog

Version numbers have the form MAJOR.MINOR.PATCH. MAJOR changes when existing calls may stop working.

## Not released yet

- Units (2026-11-28): bug fix in `resources/models-article/Escherichia_coli_ccm/scripts/e_coli_ccm_STM_make_model.m`: `thermo_pb_options.log_c` was set to the concentrations instead of their logarithms (`log(c_data)`); model files `e_coli_ccm_SKM_ModelState.tsv` and `e_coli_noor_2016_plus_overflow_oxa_internal_ModelState.tsv`: units declared (`Unit='mM'`, `'mM/s'`, `'kJ/mol'`; values unchanged), `StandardConcentration='mM'` written as `'1mM'`
- `stm_explicit_sample_elasticities_ms` (2026-11-23): RT from `RT()` (Metabolic Network Toolbox: user setting `RT_setting`, default R * 298.15 K) instead of the fixed value 2.4790 (only used for the Delta G sanity check)
- `stm_sample_similar_states` (2026-11-22): optional 8th argument `latent` (struct with fields `z_c`, `z_v`): standard normal numbers used instead of `randn` for the tentative states (for MCMC sampling in IMF); without it, unchanged. `sample_saturation_parameters`: the message "Inserting given alpha values" only with `verbose`
- `stm_construct_reference_state` (2026-11-22): new option `respect_irreversibility` (default 0: unchanged). With 1, irreversible reactions (`network.reversible == 0`) get the flux direction +1 in the flux projection, unless `flux_directions_reactions`/`flux_directions_signs` say otherwise (used by `imf_make_reference_state` of IMF; before, a model with irreversible reactions could get backward fluxes in them)
- New folder `stm/stm_explicit_formulas` (2026-11-18): explicitly written (didactic) versions of general functions, not used by other functions: `stm_explicit_sample_elasticities_ms` (elasticity sampling for the 'ms' rate law, formulas written out) and `stm_explicit_saturation_to_kinetics_ms` (kinetic constants from saturation values); from IMF (`imf_sample_elasticities_SM`, `imf_elasticities_to_kinetics`). Same results as `stm_sample_elasticities` with kinetic law 'ms' (test `tests/test_explicit_formulas.m`).
- `stm_construct_reference_state`, `concentration_method = 'thermo-feasible'` (2026-11-18, ERROR CORRECTED): the prior mean of the log concentrations (`tpo.log_c`) was set to the measured concentrations instead of their logarithms. The balanced concentrations therefore deviated systematically from the data (in the E. coli CCM model of IMF: exactly twice the measured values, median), and the equilibrium constants were adjusted accordingly. Now `tpo.log_c = log(c_data)`; with the E. coli CCM model, the median deviation from the data is 1%. Test: section "thermo-feasible with feasible data" in `tests/test_reference_state_construction.m`. Reference states built with earlier versions should be rebuilt.
- New function `stm_sample_similar_states` (folder `stm_reference_state_construction`, 2026-11-18): random stationary, thermodynamically feasible metabolic states (c, v) around a given state (lognormal perturbation, `project_fluxes`, `thermo_pb`); from IMF (`imf_sample_metabolic_states`).
- `stm_construct_reference_state` (2026-11-15): new option `zero_flux_reactions` (reaction ids whose flux is fixed at zero in the flux projection, e.g. uptake of carbon sources not available in a growth condition; flux data of these reactions are ignored with a warning). Biomass reactions (network field `biomass_reactions`, Metabolic Network Toolbox) get the constraint v >= 0 (zero allowed); negative flux data for them are ignored with a warning, a negative direction in `flux_directions_signs` is an error. The field `biomass_reactions` is kept in the output network (reduced to the remaining reactions; `network_remove_action` dropped it). Tests in `tests/test_reference_state_construction.m`
- `stm_reference_state_graphics`: the default target reaction is the first entry of `network.biomass_reactions` (new optional network field of the Metabolic Network Toolbox, SBtab attribute `BiomassReactionID`), if this field exists; otherwise `Biomass production`, as before (2026-11-15)
- New function `stm_construct_reference_state` (folder `stm/stm_reference_state_construction`): metabolic reference state (stationary fluxes, concentrations, equilibrium constants) from incomplete flux and concentration data: projection of the flux data onto stationary fluxes (`project_fluxes`; sign constraints from the data, from given flux directions and from production/consumption of external metabolites), removal of reactions with zero flux (and, optionally, of unused metabolites), and concentrations from the data with the median for missing values (`'median'`), or by thermodynamic parameter balancing (`'thermo-feasible'`, `thermo_pb`). Data can be read and mapped to a model with `mnt_map_state_data` and `mnt_keq_from_kinetic_data` (Metabolic Network Toolbox, current development version). Used for the E. coli models of the IMF toolbox. Test `tests/test_reference_state_construction.m`
- `stm_construct_reference_state`: default maximal driving force `theta_threshold_generic_max` raised from 10 to 20 (in units of RT, about 50 kJ/mol; the default of `thermo_pb` in the Metabolic Network Toolbox). With 10 RT, the thermodynamic balancing lowered the equilibrium constants of strongly irreversible reactions (e.g. by up to 10^4.9 for 6-phosphogluconate dehydratase in the E. coli models of IMF) only to respect the cap (2026-11-14)
- Help text of `stm_default_options` and `stm_sample_elasticities`: `stm_options.zc`, `stm_options.zv` are the coefficients of a linear target function z = zc'*c + zv'*v. Second-order response coefficients for such targets (`result.control.Rtarget_sc_uu`) are correct for combinations of several variables only with a Metabolic Network Toolbox from November 2026 or later (fixed `compute_modular_response_second`)
- `README.md`: list of errors in the formulae of the STM article (section "Erratum", "Errors in the article")

- Model files in `resources/models-article/Escherichia_coli_ccm/original_model`: Regulation tables with TableID `Regulation` (was `EnzymeRegulation`) and columns `!Regulator`, `!Target` (were `!Compound`, `!Reaction`; the regulator columns now come first) and new columns `!RegulatorType`, `!TargetType` (`metabolite`, `enzyme`), as in SBtab 1.2 (requires the current development version of the Metabolic Network Toolbox; older versions ignore the regulation)
- Model files: column `!MetabolicRegulation` of Reaction tables renamed to `!KineticRegulation` (SBtab 1.1 and 1.2; requires the current development version of the Metabolic Network Toolbox, older versions ignore the regulation); the column was removed from `structural-thermokinetic-modelling_Definition.tsv`
- `stm_default_options` moved from the Metabolic Network Toolbox to STM (`stm/stm_default_options.m`); name, arguments and outputs are unchanged. The general flux and thermodynamic defaults come from the new mnt function `flux_constraints_default_options` (Config file `flux-constraints_Config.tsv` in mnt); the STM-specific default values are read from the SBtab Config file `stm/structural-thermokinetic-modelling_Config.tsv`. Needs a Metabolic Network Toolbox with `flux_constraints_default_options` (later than 1.3.0); the dependency check gives an error otherwise
- New file `stm/structural-thermokinetic-modelling_ToolInputOutput.tsv` (SBtab 1.2 table type ToolInputOutput) describing the input tables of STM (for information only; not used by the code)
Requires the current development versions of matlab-utils (`multiple_testing_fdr`, new `verbose` argument of `convex_sampling_hit_and_run`) and of the Metabolic Network Toolbox (`stm_options.mu_sampling_method`). See "Erratum" in `README.md` for changes that affect results.

- Thermodynamic forces are sampled uniformly from the feasible polytope (`stm_options.mu_sampling_method = 'hit-and-run'`); the previous selection of polytope vertices is available as `'extreme_points'`
- Scripts for building the E. coli model moved from `stm/models/e_coli_ccm` to `resources/models-article/Escherichia_coli_ccm/scripts`
- `multiple_testing_fdr` moved to matlab-utils and corrected; new function `fdr_two_sided`
- Cooperativities `h` are used when computing turnover rates; fixed sign error with `mu_eqconstraint`; no clipping of small mass-action ratios; fluxes given by `v_min` above zero are respected
- A seed sets the random number generator only once, so different model variables are no longer built from identical random numbers; `interaction_statistics` no longer draws identical samples
- Inactive reactions: `no_equilibrium` is applied correctly, and elasticities of reactions at equilibrium are computed from the one-way rates
- Multi-reactions: fixed crash with second-order elasticities and overwriting of other elasticities
- Numerical rank in the large-network branch of `stm_sample_elasticities` with a relative tolerance
- `spectral_density_to_smooth_variance`: variances were too large by a factor of pi
- `solve_quadratic2`: corrected derivation (factor 1/2) and the state of the random number generator is restored
- Fixed `stm_simulate_perturbation_sample` (means over the runs), `stm_discover_perturbation_sample` (default priors), `check_hyperantagonistic`, `pvalue_from_countnumber` (nan values), `stm_compare_ensembles` (scalar outputs), `segre_epistasis` (lethal mutations), `energetics_control_and_noise` (given concentrations), `matrix_circle_scale`, likelihood functions (kinetic law of the model)
- `synergy_count_cycles`: help text states which cycles are counted
- Unstable states: `stm_sample_model` and `stm_sample_elasticities` return `control.stable = 0` and nan control coefficients; new function `stm_sample_stable_model` draws models until one is stable (with an error after `stm_options.n_max_unstable` unsuccessful attempts), and is used for ensembles, perturbation samples, interaction statistics and MCMC priors; `stm_sample_ensemble` reports the number of discarded models
- `stm_sample_steady_state`: forces above `dmu_limit` that follow from given data give a warning instead of an error
- `influence_anova` and `interaction_anova` warn if there are too few permutations for the false discovery rate (`fdr_check_permutations`)
- New option `stm_options.flag_control`: skip control analysis
- New tests in `tests/test_regressions.m`

## 1.0.0 (2026-10-31)

First numbered version.

- HTML documentation removed from the repository (it can be regenerated with m2html)
- Version function `stm_version`; `stm_dependencies` checks the required versions
- Fixed demo scripts and `stm_default_options`, tests and README
- `stm_default_options` removed: the identical function in the Metabolic Network Toolbox is used
- `stm_sample_model` and `stm_sample_elasticities` check the dependencies automatically, once per Matlab session
- All functions and folders starting with `es_` (and the folder `es-utils`) renamed to `stm_` (`stm-utils`); the structs `es_options` and `es_constraints` are now `stm_options` and `stm_constraints`

The state before the cleanup of October 2026 is available under the git tag `v0.9-legacy`.
