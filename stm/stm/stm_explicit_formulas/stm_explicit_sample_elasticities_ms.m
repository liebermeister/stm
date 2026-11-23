function result = stm_explicit_sample_elasticities_ms(S,R,v,c,keq)

% STM_EXPLICIT_SAMPLE_ELASTICITIES_MS Explicitly written elasticity sampling for the 'ms' (SM) rate law (didactic version)
%
% result = stm_explicit_sample_elasticities_ms(S,R,v,c,keq)
%
% DIDACTIC VERSION, NOT USED BY OTHER FUNCTIONS. For computations, use stm_sample_elasticities with
% stm_options.kinetic_law = 'ms' (general function: all modular rate laws, flux and concentration
% sampling, second-order elasticities, kinetic constants).
%
% This function writes the formulas of the 'ms' rate law (simultaneous-binding modular rate law, SM)
% explicitly: saturation values beta are sampled uniformly in [0.1, 0.9] and inserted into the
% formula for the scaled elasticities (Liebermeister et al. 2010, Eqs. 33-37). For the same
% saturation values, the elasticities are identical to those of stm_sample_elasticities with
% kinetic_law 'ms' (alpha = 1 - beta; checked numerically on 2026-11-18, difference 4e-14, with
% activators and inhibitors); with stm_constraints.alpha_min = 0.1, alpha_max = 0.9, the sampled
% distributions are the same (only the random numbers are drawn in a different order).
% Kinetic constants for the sampled saturation values: stm_explicit_saturation_to_kinetics_ms.
%
% (Until 2026-11-18 the IMF function imf_sample_elasticities_SM, used for the IMF option
% elasticity_sampling_method = 'stm-SM'.)
%
% See also: stm_sample_elasticities, compute_modular_elasticities, stm_explicit_saturation_to_kinetics_ms
%
% ---- original description ----

% Elasticity sampling for Simultaneous binding Modular (SM) rate law with thermodynamic forces 
%   (for other rate laws, use code from https://github.com/liebermeister/elasticity-sampling)
% The sampling of elasticities is based on a sampling of saturation values (called beta values)
%   defined in the range[0,1] (0: linear range; 1: fully saturated, zeroth-order)
%   Here, by default, beta values are sampled uniformly in range [0.1,0.9] 
%
% Input:
%   S        Stoichiometric matrix (size: metabolites x reactions)
%            note that the matrix contains ALL metabolites (not just internal metabolites)
%   R        Regulation matrix     (size: reactions x metabolites)
%            (elements: 1 for activation, -1 for inhibition, otherwise 0)
%   v        Fluxes (vector)
%   c        Metabolite concentrations (vector)
%   keq      Equilibrium constants (vector)
%            keq = exp(-dg0/RT) or keq = exp(-1/RT * N' * mu0)
% 
%     Ranges for individual types of beta values
%     (same for substrates, products, activators, inhibitors)
%     the upper bound should be lower than 1 (otherwise <c/kX> = infinity)
%  
%     beta_sub_range = [0.1,0.9];
%     beta_prd_range = [0.1,0.9];
%     beta_act_range = [0.1,0.9];
%     beta_inh_range = [0.1,0.9];
%
% Output: struct 'result'
%  result.Ec_scaled: Scaled metabolite elasticity matrix   (size: reactions x metabolites)
%  result.delta_G:    Vector of Gibbs free energies
%  result.beta        Struct containing the matrices of saturation values for substrates (sub), 
%                     products (prd), activators (act), and inhibitors (inh)
%
% Notes:
% 1 The matrices refer to ALL (internal and external) metabolites, 
%   while in the Jacobian for stability analysis refer only to INTERNAL metabolites
% 2 The matrix Ec_scaled corresponds roughly to the "theta" matrix in SKM 
% 3 Uniform sampling is hard-coded in this function 
%   In theory, ranges could be replaced by beta distributions, etc
%  
% Formulae: see Liebermeister et al 2010, Bioinformatics Vol. 26 no. 12 2010, pages 1528–1534
% beta values describe saturation (0: linear range; 1: fully saturated, zeroth-order)
% Here: sample beta values uniformly in range [0.1,0.9] 
%       (same for substrates, products, activators, inhibitors)

beta_sub_range = [0.1,0.9];
beta_prd_range = [0.1,0.9];
beta_act_range = [0.1,0.9];
beta_inh_range = [0.1,0.9];

beta_sub_min = beta_sub_range(1);
beta_sub_max = beta_sub_range(2);
beta_prd_min = beta_prd_range(1);
beta_prd_max = beta_prd_range(2);
beta_act_min = beta_act_range(1);
beta_act_max = beta_act_range(2);
beta_inh_min = beta_inh_range(1);
beta_inh_max = beta_inh_range(2);

% Compute zeta = e^(-Delta G/RT) = v+/v-, where v+ and v- refert to the actual flux direction

nr = size(S,2);
zeta = prod(repmat(c,1,nr).^(-S))' .* keq; % Liebermeister 2010, Eq. 21
zeta(v<0) = 1 ./ zeta(v<0);                % invert to obtain the actual flux direction

% Compute Delta G (only for sanity checks)

RT_value = RT();   % RT in kJ/mol (mnt RT: user setting RT_setting, default R * 298.15 K; before 2026-11-23: fixed value 2.4790)
delta_G = - RT_value * log(zeta);

% -- calculation of theta:

S_directed = S * diag(sign(v));

is_sub = S_directed' < 0;
is_prd = S_directed' > 0;
is_act = R > 0;
is_inh = R < 0;

M_sub = abs(S') .* is_sub;
M_prd = abs(S') .* is_prd;
M_act = abs(R)  .* is_act;
M_inh = abs(R)  .* is_inh;

beta.sub = sparse((beta_sub_min + (beta_sub_max - beta_sub_min) * rand(size(S')) ) .* is_sub);
beta.prd = sparse((beta_prd_min + (beta_prd_max - beta_prd_min) * rand(size(S')) ) .* is_prd);
beta.act = sparse((beta_act_min + (beta_act_max - beta_act_min) * rand(size(S')) ) .* is_act);
beta.inh = sparse((beta_inh_min + (beta_inh_max - beta_inh_min) * rand(size(S')) ) .* is_inh);

% Formula Liebermeister 2010, Eq. 33; First term: Eq 34. Second and third term (for SM rate law): Eq 35, line 3; last two terms: Eq. 37

Ec_scaled = ...
    diag(1 ./ (zeta-1)) * (diag(zeta) * M_sub - M_prd) ...
    - M_sub .* beta.sub ...
    - M_prd .* beta.prd ...
    + M_act .* is_act .* (1-beta.act) ...
    - M_inh .* beta.inh;

% ----------------------------------------------

result.Ec_scaled = Ec_scaled; 
result.delta_G   = delta_G;   
result.beta      = beta;       
 
