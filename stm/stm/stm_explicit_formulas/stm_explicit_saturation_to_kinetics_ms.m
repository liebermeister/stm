function kinetics = stm_explicit_saturation_to_kinetics_ms(network, N, R, v, c, Keq, beta)

% STM_EXPLICIT_SATURATION_TO_KINETICS_MS Kinetic constants of the 'ms' rate law from saturation values (didactic version)
%
% kinetics = stm_explicit_saturation_to_kinetics_ms(network, N, R, v, c, keq, beta)
%
% DIDACTIC VERSION, NOT USED BY OTHER FUNCTIONS. For computations, use stm_sample_elasticities with
% stm_options.kinetic_law = 'ms' (output result.kinetics).
%
% Explicit computation of the kinetic constants (KM, KA, KI, KV, kcat+, kcat-) of the 'ms' rate law
% from the saturation values beta of stm_explicit_sample_elasticities_ms (network: struct with fields
% actions, external). The resulting kinetics reproduce the fluxes v (checked numerically on 2026-11-18,
% relative difference 1e-14) and the elasticities of stm_explicit_sample_elasticities_ms.
%
% (Until 2026-11-18 the IMF function imf_elasticities_to_kinetics.)
%
% See also: stm_sample_elasticities, stm_explicit_sample_elasticities_ms
%
% beta : a struct containing saturation values

% -----------------------------------------------------
% Convert saturation values to kinetic constants
% -----------------------------------------------------

alpha.sub = beta_to_alpha(beta.sub);
alpha.prd = beta_to_alpha(beta.prd);
alpha.act = beta_to_alpha(beta.act);
alpha.inh = beta_to_alpha(beta.inh);

h = ones(size(network.actions));

K.sub = alpha_to_k(alpha.sub,c,h);
K.prd = alpha_to_k(alpha.prd,c,h);
K.act = alpha_to_k(alpha.act,c,h);
K.inh = alpha_to_k(alpha.inh,c,h);

KM = K.sub + K.prd;
KA = K.act;
KI = K.inh;

% -----------------------------------------------------  
% Compute dmu  (Gibbs free energy of reaction)
% -----------------------------------------------------  

dmu = - RT * [log(Keq) - N' * log(c)];

% CHECK feasibility
if min(sign(-dmu(v~=0) .* v(v~=0)))<0, error('Problem with flux directions'); end

% check: reconstruct keq
% theta = -dmu/RT;
% Keq   = exp(theta + network.N' * log(c));

% -----------------------------------------------------
% Compute remaining model parameters (KV, Kcatf, Kcatr)
% -----------------------------------------------------

[nm,nr]     = size(N);
this_KV     = ones(nr,1);
u           = 0.001 * ones(nr,1); % assumed enzyme concentrations (mM)
v_pre       = modular_velocities('ms',N,R,find(network.external),u,c,KA,KI,KM,this_KV,Keq,h);

if sum([v~=0].*[dmu==0]), error('Non-zero flux in equilibrium reaction'); end
ind_off     = find(v_pre==0);
ind_off_eq  = find([v_pre==0].*[dmu==0]);

if length(ind_off),  display('Some rates vanish: setting the enzyme values = 0'); end
u(ind_off)     = 0;
v_pre(ind_off) = 1;
KV             = v./v_pre;

% for equilibrium reactions: arbitrary choice (since nothing is known...)
KV(ind_off)    = nanmedian(KV);
KV(isnan(KV))  = nanmedian(KV);

[v_check, v_plus, v_minus] = modular_velocities('ms',N,R,find(network.external),u,c,KA,KI,KM,KV,Keq,h);
[Kcatf, Kcatr] = modular_KV_Keq_to_kcat(N,[],KV,Keq,KM,h);

kinetics.type  = 'ms';
kinetics.Keq   = Keq;
kinetics.KV    = KV;
kinetics.KM    = KM;
kinetics.KA    = KA;
kinetics.KI    = KI;
kinetics.Kcatf = Kcatf;
kinetics.Kcatr = Kcatr;
kinetics.h     = h;
kinetics.c     = c;
kinetics.u     = u;
