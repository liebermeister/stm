% Tests for stm_construct_reference_state (reference state from incomplete flux and concentration data)

setup_test_path;

% test network: X (external) -> A -> B -> Y (external), with a side branch A -> C -> Y (R4, R5)
network.metabolites = {'X'; 'A'; 'B'; 'C'; 'Y'};
network.actions     = {'R1'; 'R2'; 'R3'; 'R4'; 'R5'};
network.N = [-1  0  0  0  0; ...
              1 -1  0 -1  0; ...
              0  1 -1  0  0; ...
              0  0  0  1 -1; ...
              0  0  1  0  1];
network.reversible = ones(5,1);
network.external   = [1; 0; 0; 0; 1];
network.regulation_matrix = zeros(5,5);

% flux data: not stationary; the side branch has zero flux; R3 not measured
v_data = [1.1; 0.9; nan; 0; 0];
c_data = [10; 1; nan; nan; 0.1];
keq    = [10; 10; 10; 10; 10];

% Script-based tests: each section below is a separate test

%% median concentrations: stationary fluxes, zero-flux reactions and unused metabolites removed
[network1, v, c, keq1, info] = stm_construct_reference_state(network, v_data, c_data, keq, ...
                                 struct('remove_unused_metabolites', 1));
assert(isequal(network1.actions, {'R1'; 'R2'; 'R3'}));
assert(isequal(network1.metabolites, {'X'; 'A'; 'B'; 'Y'}));
assert(isequal(info.ind_keep_reactions, [1; 2; 3]));
assert(isequal(info.ind_keep_metabolites, [1; 2; 3; 5]));
assert(max(abs(network1.N(network1.external == 0, :) * v)) < 1e-10);
assert(all(v > 0));
assert(abs(v(1) - 1) < 0.15);
% missing concentration (B) replaced by the median of the measured values
assert(isequal(c, [10; 1; 1; 0.1]));
assert(isequal(keq1, keq(1:3)));

%% unused metabolites kept (default)
network1 = stm_construct_reference_state(network, v_data, c_data, keq);
assert(isequal(network1.metabolites, network.metabolites));
assert(length(network1.actions) == 3);

%% predefined flux directions and production signs
% the flux direction of R2 (given) overrides the sign of the data value
[network1, v, ~, ~, info] = stm_construct_reference_state(network, [1; -0.5; nan; 0; 0], c_data, keq, ...
                  struct('flux_directions_reactions', {{'R2'}}, 'flux_directions_signs', 1, 'remove_zero_fluxes', 0, ...
                         'metabolites_produced', {{'Y'}}, 'metabolites_consumed', {{'X'}}, 'concentration_method', 'data'));
assert(all(v(1:3) > 0));
assert(all(v(4:5) == 0));
assert(isequal(info.ext_sign, [-1; 1]));

%% thermodynamically feasible state: driving forces agree with the flux directions
[network1, v, c, keq1, info] = stm_construct_reference_state(network, v_data, c_data, keq, ...
                                 struct('concentration_method', 'thermo-feasible'));
assert(all(info.A .* v > 0));
assert(all(c > 0));
assert(max(abs(info.dG0 + RT * log(keq1))) < 1e-10);
% measured concentrations within the allowed range (factor 2)
assert(all(c([1 2 5]) >= 0.5 * c_data([1 2 5]) - 1e-10 & c([1 2 5]) <= 2 * c_data([1 2 5]) + 1e-10));

%% thermo-feasible with feasible data: the measured concentrations are kept (until 2026-11-17, c was used as
% log c in thermo_pb, and the concentrations were moved to the upper bound 2 * c_data)
c_all = [10; 1; 0.5; 0.5; 0.1];                      % all concentrations measured
keq_large = 1e3 * ones(5,1);                         % all forward driving forces clearly positive
[~, v, c] = stm_construct_reference_state(network, v_data, c_all, keq_large, ...
              struct('concentration_method', 'thermo-feasible', 'remove_zero_fluxes', 0));
assert(max(abs(log(c ./ c_all))) < 1e-3);

%% external concentration data ignored
[~, ~, c] = stm_construct_reference_state(network, v_data, c_data, keq, ...
              struct('ignore_external_concentration_data', 1, 'concentration_method', 'data'));
assert(all(isnan(c([1 5]))) && c(2) == 1);

%% input errors
try
  stm_construct_reference_state(network, v_data(1:3), c_data, keq);
  error('no error for wrong v_data size');
catch err
  assert(~strcmp(err.message, 'no error for wrong v_data size'));
end

%% zero_flux_reactions: fluxes fixed at zero (the flux goes through the other branch)
[network1, v] = stm_construct_reference_state(network, [1; nan; nan; nan; nan], c_data, keq, ...
                  struct('zero_flux_reactions', {{'R2'}}));
assert(~ismember('R2', network1.actions) && ~ismember('R3', network1.actions));
assert(isequal(network1.actions, {'R1'; 'R4'; 'R5'}) && all(v > 0));
assert(max(abs(network1.N(network1.external == 0, :) * v)) < 1e-10);

%% biomass reactions (network.biomass_reactions): flux not negative; field reduced to the remaining reactions
networkB = network;
networkB.biomass_reactions = {'R4'; 'R5'};
% negative data for R4 (biomass) are ignored: R4 >= 0
[network1, v] = evalc_free_construct(networkB, [1; 0.5; nan; -0.5; nan], c_data, keq);
i4 = find(strcmp(network1.actions, 'R4'));
assert(isempty(i4) || v(i4) >= 0);
assert(all(ismember(network1.biomass_reactions, network1.actions)));
% biomass reaction with zero flux is removed from the field
[network1, v] = stm_construct_reference_state(networkB, [1; 1; nan; 0; 0], c_data, keq);
assert(isempty(network1.biomass_reactions));
% a negative direction given for a biomass reaction is an error
err_message = '';
try
  stm_construct_reference_state(networkB, v_data, c_data, keq, struct('flux_directions_reactions', {{'R4'}}, 'flux_directions_signs', -1));
catch err
  err_message = err.message;
end
assert(contains(err_message, 'biomass'));

function [network1, v] = evalc_free_construct(network, v_data, c_data, keq)
warning('off', 'all');
[network1, v] = stm_construct_reference_state(network, v_data, c_data, keq);
warning('on', 'all');
end
