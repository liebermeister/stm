function [network, v, c, keq, info] = stm_construct_reference_state(network, v_data, c_data, keq, options)

% [network, v, c, keq, info] = stm_construct_reference_state(network, v_data, c_data, keq, options)
%
% Construct a metabolic reference state (stationary fluxes, metabolite concentrations, equilibrium
% constants) for a network model from (incomplete) flux and concentration data
%
%  1. Stationary fluxes: projection of the flux data onto stationary flux distributions (project_fluxes),
%     with the flux signs of the data as constraints, zero fluxes in the data kept at zero, and
%     optional constraints on flux directions and on external production rates
%  2. Reactions with zero flux are removed (optional)
%  3. Concentrations (and, possibly, equilibrium constants):
%     'median'           measured concentrations; missing values replaced by the median of the measured
%                        values; keq unchanged (the state may be thermodynamically infeasible)
%     'thermo-feasible'  thermodynamic parameter balancing (thermo_pb): concentrations and equilibrium
%                        constants close to the data, with driving forces that match the flux directions
%     'data'             measured concentrations only (missing values remain NaN)
%
% Inputs
%   network  network structure
%   v_data   flux data (one value per reaction, NaN = no data)
%   c_data   concentration data (one value per metabolite, NaN = no data)
%   keq      equilibrium constants (one per reaction; used as data in 'thermo-feasible'); may be NaN or
%            empty for 'median' and 'data'
%   options  struct with (optional) fields
%     .concentration_method       'median' (default), 'thermo-feasible', 'data'
%     .v_std                      standard deviations of the flux data (default []: none)
%     .flux_directions_reactions  reaction ids with predefined flux directions (default {})
%     .flux_directions_signs      their signs (+1 or -1)
%     .respect_irreversibility    1: irreversible reactions (network.reversible == 0) get flux direction +1,
%                                 unless flux_directions_* says otherwise (default 0: network.reversible is
%                                 ignored, as before 2026-11-22)
%     .zero_flux_reactions        reaction ids whose flux is fixed at zero (default {}; e.g. uptake reactions
%                                 of carbon sources not available in a growth condition)
%     .cycle_pairs                pairs of reactions that form a cycle (n x 2 cell array of reaction ids; default {};
%                                 since 2026-11-30), e.g. {'PFK','FBP'; 'PYK','PPS'}: in each pair, at least one of
%                                 the two fluxes is zero. The choice is made for each pair separately by the flux
%                                 projection (project_fluxes, MNT, option cycle_pairs: projections with one or the
%                                 other flux set to zero, the better fit to the data is chosen). Pairs with a
%                                 reaction that is not in the network are ignored (warning).
%     .metabolites_produced       ids of external metabolites with production rate >= 0 (default {})
%     .metabolites_consumed       ids of external metabolites with production rate <= 0 (default {})
%     .remove_zero_fluxes         (default 1) remove reactions with zero flux
%     .remove_unused_metabolites  (default 0) also remove metabolites that no longer occur in any reaction
%     .ignore_external_concentration_data  (default 0) do not use concentration data of external metabolites
%     .project_options            (default struct) further options for the flux projection (project_fluxes, MNT),
%                                 e.g. struct('unknown_flux_zero_tolerance', 0) to keep small fluxes of reactions
%                                 without data (e.g. biosynthesis fluxes in large networks; since 2026-11-30)
%     options for 'thermo-feasible' (allowed concentration ranges and driving forces):
%     .c_min_leeway (0.5), .c_max_leeway (2)   c_min = c_min_leeway * c_data, c_max = c_max_leeway * c_data
%     .c_min_generic (1e-6), .c_max_generic (10)  bounds for metabolites without data
%     .c_geom_std_error_default (1.5)          geometric standard deviation of the concentration data
%     .theta_threshold_generic (0.2)           minimal driving force (in units of RT) in flux direction
%     .theta_threshold_generic_max (20)        maximal driving force (in units of RT; until 2026-11-14: 10)
%     .verbose (0)
%
% Biomass reactions: if the network has the field biomass_reactions (Metabolic Network Toolbox; SBtab
% attribute BiomassReactionID), these reactions get the constraint v >= 0 in the flux projection (zero
% flux is allowed). Negative flux data of these reactions are ignored (with a warning); a negative
% direction in flux_directions_signs gives an error.
% The field is reduced to the reactions that remain in the network.
%
% Outputs
%   network  network structure (without the removed reactions and metabolites)
%   v, c, keq  reference state (keq: input values, or balanced values for 'thermo-feasible')
%   info     struct with fields
%     .ind_keep_reactions, .ind_keep_metabolites  indices of the remaining elements in the input network
%     .v_projected       stationary fluxes before the removal of reactions (input network)
%     .A                 driving forces (kJ/mol), .dG0  standard reaction Gibbs free energies (kJ/mol)
%     .ext_sign          sign constraints for the external metabolites (remaining network)
%     .thermo_pb_options options used in thermo_pb (for 'thermo-feasible')
%     .v_data, .c_data   data for the remaining network
%
% Uses project_fluxes, thermo_pb, driving_force and network_remove_action (Metabolic Network Toolbox).
% To read the data from SBtab files and map them to the model, see mnt_map_state_data and
% mnt_keq_from_kinetic_data (Metabolic Network Toolbox).

eval(default('options','struct', 'keq', '[]'));

options_default = struct('concentration_method', 'median', 'v_std', [], ...
                         'flux_directions_reactions', {{}}, 'flux_directions_signs', [], ...
                         'respect_irreversibility', 0, ...
                         'zero_flux_reactions', {{}}, 'cycle_pairs', {{}}, ...
                         'metabolites_produced', {{}}, 'metabolites_consumed', {{}}, ...
                         'remove_zero_fluxes', 1, 'remove_unused_metabolites', 0, ...
                         'ignore_external_concentration_data', 0, 'project_options', struct, ...
                         'c_min_leeway', 0.5, 'c_max_leeway', 2, 'c_min_generic', 1e-6, 'c_max_generic', 10, ...
                         'c_geom_std_error_default', 1.5, 'theta_threshold_generic', 0.2, ...
                         'theta_threshold_generic_max', 20, 'verbose', 0);
options = join_struct(options_default, options);

[nm, nr] = size(network.N);
v_data = column(v_data);
c_data = column(c_data);
if length(v_data) ~= nr, error('v_data must have one value per reaction'); end
if length(c_data) ~= nm, error('c_data must have one value per metabolite'); end
if isempty(keq), keq = nan(nr,1); end
keq = column(keq);

if options.ignore_external_concentration_data
  c_data(network.external == 1) = nan;
end

% ------------------------------------------------------------
% 1. Stationary fluxes

v_sign = sign(v_data);

% biomass reactions: flux must not be negative (negative data values are ignored)
ind_biomass = [];
if isfield(network, 'biomass_reactions') && ~isempty(network.biomass_reactions)
  ind_biomass = label_names(network.biomass_reactions, network.actions);
  if any(ind_biomass == 0)
    warning('stm_construct_reference_state: biomass reaction(s) %s not found', strjoin(network.biomass_reactions(ind_biomass == 0), ', '));
  end
  ind_biomass = ind_biomass(ind_biomass > 0);
  if any(v_data(ind_biomass) < 0)
    warning('stm_construct_reference_state: negative flux data of biomass reaction(s) are ignored');
    v_data(ind_biomass(v_data(ind_biomass) < 0)) = nan;
  end
  v_sign(ind_biomass(v_sign(ind_biomass) ~= 0)) = 1;   % NaN or +1 -> +1 (v >= 0); a zero flux in the data stays zero
end

if options.respect_irreversibility && isfield(network, 'reversible') && numel(network.reversible) == nr
  is_irrev = (network.reversible(:) == 0) & isnan(v_sign(:));
  v_sign(is_irrev) = 1;
end

if ~isempty(options.flux_directions_reactions)
  ind = label_names(options.flux_directions_reactions, network.actions);
  if any(ind == 0), error('Unknown reaction(s) in flux_directions_reactions'); end
  if any(options.flux_directions_signs(:) < 0 & ismember(ind(:), ind_biomass))
    error('stm_construct_reference_state: negative flux direction given for a biomass reaction');
  end
  v_sign(ind) = options.flux_directions_signs;
end

v_fix = nan(nr,1);
v_fix(v_data == 0) = 0;

% reactions with flux fixed at zero
if ~isempty(options.zero_flux_reactions)
  ind_zero_flux = label_names(options.zero_flux_reactions, network.actions);
  if any(ind_zero_flux == 0), error('Unknown reaction(s) in zero_flux_reactions'); end
  if any(isfinite(v_data(ind_zero_flux)) & v_data(ind_zero_flux) ~= 0)
    warning('stm_construct_reference_state: flux data of reaction(s) in zero_flux_reactions are ignored');
  end
  v_data(ind_zero_flux) = 0;
  v_sign(ind_zero_flux) = 0;
  v_fix(ind_zero_flux)  = 0;
end

project_options = join_struct(struct('verbose', options.verbose), options.project_options);
ext_sign = nan(nm,1);
if ~isempty(options.metabolites_produced) || ~isempty(options.metabolites_consumed)
  ext_sign(nonzeros(label_names(options.metabolites_produced, network.metabolites))) = 1;
  ext_sign(nonzeros(label_names(options.metabolites_consumed, network.metabolites))) = -1;
  project_options.ext_sign = ext_sign(network.external == 1);
end

% cycle pairs: in each pair, at least one flux is zero (since 2026-11-30)
if ~isempty(options.cycle_pairs)
  if size(options.cycle_pairs, 2) ~= 2, error('cycle_pairs must be an n x 2 cell array of reaction ids'); end
  ind_pairs = reshape(label_names(options.cycle_pairs(:), network.actions), [], 2);
  missing = any(ind_pairs == 0, 2);
  if any(missing)
    warning('stm_construct_reference_state: cycle pairs with reactions not in the network are ignored: %s', ...
            strjoin(strcat(options.cycle_pairs(missing,1), '/', options.cycle_pairs(missing,2))', ', '));
  end
  project_options.cycle_pairs = ind_pairs(~missing, :);
end

v = project_fluxes(network.N, find(network.external), v_data, options.v_std, v_sign, project_options, v_fix);
info.v_projected = v;

% ------------------------------------------------------------
% 2. Remove reactions with zero flux

% the layout of the input network (if any) is not kept (it may not match the remaining elements)
if isfield(network, 'graphics_par')
  network = rmfield(network, 'graphics_par');
end
ind_keep_reactions   = (1:nr)';
ind_keep_metabolites = (1:nm)';
if isfield(network, 'biomass_reactions')
  biomass_reactions_input = column(network.biomass_reactions);
end
if options.remove_zero_fluxes
  ind_zero = find(v == 0);
  if options.verbose, fprintf('%d reactions removed because of zero fluxes\n', length(ind_zero)); end
  [network, ind_keep_metabolites, ind_keep_reactions] = network_remove_action(network, ind_zero, options.remove_unused_metabolites);
  ind_keep_metabolites = column(ind_keep_metabolites);
  ind_keep_reactions   = column(ind_keep_reactions);
  if islogical(ind_keep_metabolites), ind_keep_metabolites = find(ind_keep_metabolites); end
  if islogical(ind_keep_reactions),   ind_keep_reactions   = find(ind_keep_reactions);   end
  v        = v(ind_keep_reactions);
  keq      = keq(ind_keep_reactions);
  v_data   = v_data(ind_keep_reactions);
  c_data   = c_data(ind_keep_metabolites);
  ext_sign = ext_sign(ind_keep_metabolites);
end
if exist('biomass_reactions_input', 'var')   % field not kept by network_remove_action
  network.biomass_reactions = biomass_reactions_input(ismember(biomass_reactions_input, network.actions));
end

% ------------------------------------------------------------
% 3. Concentrations and equilibrium constants

info.thermo_pb_options = [];
switch options.concentration_method
  case 'data'
    c = c_data;
  case 'median'
    c = c_data;
    c(isnan(c)) = median(c_data(~isnan(c_data)));
  case 'thermo-feasible'
    tpo.c_min     = options.c_min_leeway * c_data;
    tpo.c_max     = options.c_max_leeway * c_data;
    tpo.log_c     = log(c_data);   % natural log of the data (until 2026-11-17 wrongly c_data itself, which pulled the
                                   % concentrations towards exp(c_data), i.e. mostly to the upper bound c_max_leeway * c_data);
                                   % missing values (NaN) are treated by thermo_pb as log_c = 0 (1 mM)
    tpo.log_c_std = log(options.c_geom_std_error_default) * ones(size(c_data));
    tpo.c_min(isnan(tpo.c_min)) = options.c_min_generic;
    tpo.c_max(isnan(tpo.c_max)) = options.c_max_generic;
    tpo.delta_G0            = -RT * log(keq);
    tpo.theta_threshold     = options.theta_threshold_generic;
    tpo.theta_threshold_max = options.theta_threshold_generic_max;
    [c, dG0, A] = thermo_pb(network.N, v, tpo, options.verbose);
    keq = exp(-1/RT * dG0);
    if any(isnan(A(v ~= 0)))
      error('thermo_pb yields NaN values');
    end
    % check (driving_force throws an error if a flux direction is thermodynamically infeasible)
    driving_force(c, v, network, keq);
    info.thermo_pb_options = tpo;
  otherwise
    error('Unknown concentration method %s', options.concentration_method);
end

% ------------------------------------------------------------
% Output

info.ind_keep_reactions   = ind_keep_reactions;
info.ind_keep_metabolites = ind_keep_metabolites;
info.dG0      = -RT * log(keq);
info.A        = RT * (log(keq) - network.N' * log(c));
info.ext_sign = ext_sign(network.external == 1);
info.v_data   = v_data;
info.c_data   = c_data;
