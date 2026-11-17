% Tests for the explicitly written (didactic) functions in stm/stm_explicit_formulas: same results as
% stm_sample_elasticities with kinetic_law 'ms'

setup_test_path;

% X (external) + B -> A + C ; A -> D ; D + C -> Y (external) + B ; regulation: A activates R3, D inhibits R1
N = [-1  0  0; ...
      1 -1  0; ...
     -1  0  1; ...
      1  0 -1; ...
      0  1 -1; ...
      0  0  1];
R = zeros(3,6); R(3,2) = 1; R(1,5) = -1;
ext = [1 0 0 0 0 1]';
v   = [1 1 1]';
c   = [5 1 0.5 0.5 0.8 0.1]';
keq = [20 10 30]';    % all driving forces positive

%% same saturation values -> same elasticities as stm_sample_elasticities (ms); kinetics reproduce the fluxes
rng(3);
res = stm_explicit_sample_elasticities_ms(N, R, v, c, keq);
[stm_options, stm_constraints] = stm_default_options(N);
stm_options = join_struct(stm_options, struct('set_alpha_to_half',0,'sampling_method','none','method_flux_sampling','none', ...
                                              'flag_second_order',0,'kinetic_law','ms','verbose',0));
bM = full(res.beta.sub + res.beta.prd); bM(N' == 0) = nan;
bA = full(res.beta.act); bA(R <= 0) = nan;
bI = full(res.beta.inh); bI(R >= 0) = nan;
stm_constraints.beta_M_fix = bM; stm_constraints.beta_A_fix = bA; stm_constraints.beta_I_fix = bI;
A = RT * (log(keq) - N' * log(c));
r = stm_sample_elasticities(N, R, find(ext), stm_constraints, stm_options, exp(pinv(N') * log(keq)), c, ones(3,1), v, keq, [], [], [], [], A);
assert(max(max(abs(full(res.Ec_scaled) - full(r.elasticities.sc_E_c)))) < 1e-10);

% kinetics from the saturation values reproduce the fluxes
kin = stm_explicit_saturation_to_kinetics_ms(struct('actions', {{'R1';'R2';'R3'}}, 'external', ext), N, R, v, c, keq, res.beta);
assert(max(abs(modular_velocities('ms', N, R, find(ext), kin.u, c, kin.KA, kin.KI, kin.KM, kin.KV, kin.Keq, kin.h) - v)) < 1e-10);
