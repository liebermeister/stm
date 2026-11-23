function [C_cons, V_cons, C_rand, V_rand] = stm_sample_similar_states(network, c, v, n_samples, c_geom_std, v_geom_std, keq, latent)

% [C_cons, V_cons, C_rand, V_rand] = stm_sample_similar_states(network, c, v, n_samples, c_geom_std, v_geom_std, keq, latent)
%
% Sample metabolic states (metabolite concentration vectors c and flux vectors v) resembling a predefined state
% o The matrices C_rand and V_rand contain states obtained by a simple log-normal sampling (of individual vector elements)
%   These states are not stationary and not be thermodynamically infeasible
% o The matrices C_cons and V_cons contain "corrected" versions of these states in which fluxes are stationary (by projection, keeping the flux direction)
%   and concentrations are adjusted to yield positive thermodynamic forces
% 
% Input 
%   network     metablic network data structure (as used in the Metabolic Network Toolbox)
%   c           original concentration vector
%   v           original flux vector
%   n_samples   (default 1  ) number of samples
%   c_geom_std  (default 1.5) geometric standard deviation (>1) for concentrations (variation around c)
%   v_geom_std  (default 1.5) geometric standard deviation (>1) for fluxes (variation around v)
%   latent      (optional, since 2026-11-22) struct with fields z_c (nm x n_samples) and z_v (nr x n_samples):
%               standard normal numbers to be used instead of randn, so that the tentative states are
%               C_rand = diag(c) * c_geom_std.^z_c, V_rand = diag(v) * v_geom_std.^z_v (e.g. for MCMC sampling
%               in the latent variables; the correction step is the same)
%
% Output
%   C_rand, V_rand "naive" samples, just applying random scaling factors
%   C_cons, V_cons "consistent" samples, generated from C and V, where fluxes are stationary (but keeping their signs)
%                  and fluxes and concentrations are thermodynamically consistent
%
% Uses project_fluxes and thermo_pb (Metabolic Network Toolbox).
% (Until 2026-11-17 the IMF function imf_sample_metabolic_states.)
%
% See also: stm_construct_reference_state, stm_sample_steady_state
%
% Usage example:
%
% model_state_file = [stm_code_basedir filesep 'model_escherichia-coli-ccm' filesep 'model/escherichia-coli-ccm_IMF_ModelState.tsv'];
% [network,c,v] = sbtab_network_state_load(model_state_file);
% [C_cons,V_cons, C_rand,V_rand] = stm_sample_similar_states(network,c,v,5,1.5,1.5);

% ----------------
% Settings
  
if ~exist('n_samples', 'var'),  n_samples  = 1;   end
if ~exist('c_geom_std','var'),  c_geom_std = 1.5; end
if ~exist('v_geom_std','var'),  v_geom_std = 1.5; end
if ~exist('keq', 'var'),  error('Please provide the equilibrium constants (argument keq)'); end

% ----------------
% Variables with independent (log-normal) random scaling

if exist('latent', 'var') && ~isempty(latent)
  z_c = latent.z_c; z_v = latent.z_v;
else
  z_c = randn(length(c),n_samples);
  z_v = randn(length(v),n_samples);
end
C_rand = diag(c) * exp(log(c_geom_std) * z_c);
V_rand = diag(v) * exp(log(v_geom_std) * z_v);


% ----------------
% Consistent variables

v_fix  = nan*v; v_fix(v==0) = 0; 
v_std  = [v_geom_std-1] .* v;
v_sign = sign(v);

delta_G0                    = -RT * log(keq);
thermo_pb_options.delta_G0  = delta_G0; 

for it = 1:n_samples
    
  V_cons(:,it) = project_fluxes(network.N, find(network.external), V_rand(:,it), v_std, v_sign, struct('verbose',0), v_fix);

  thermo_pb_options.log_c     = log(C_rand(:,it));
  thermo_pb_options.log_c_std = log(c_geom_std) * ones(size(c));
  thermo_pb_options.c_min     = 1/(c_geom_std^3) * C_rand(:,it);
  thermo_pb_options.c_max     =    c_geom_std^3  * C_rand(:,it);

  [C_cons(:,it), dG0, A, feasible] = thermo_pb(network.N, V_cons(:,it), thermo_pb_options, 0);

  if feasible == 0 , error('Search for consistent concentrations failed'); end
  
end
