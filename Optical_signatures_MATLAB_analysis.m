%% Optical signatures: MATLAB preprocessing and reconstruction
%
% PURPOSE
% -------
% This script collects the MATLAB-side calculations that were actually used
% in the manuscript:
% "Optical signatures of nanoparticle surface-layer formation in evaporating
% levitated suspension microdroplets"
% by G. Derkachov and D. Jakubczyk.
% It deliberately separates the final analysis path from older exploratory 
% calculations.
% Collection, ordering and some commenting were done with Chat GPT 5.6
% using the original messy scripts by the above authors and others - see
% the dependency scripts. If something fails to work - please, contact us
% jakub@ifpan.edu.pl, derkaczg@ifpan.edu.pl
%
% All the programming work was carried out as part of research at the Institute of Physics of the Polish Academy of Sciences.
%
% The calculations are:
%   1) reconstruction of the total NP number N from the electrodynamic weighing (fit);
%   2) mass-equivalent radius r_m(t) and liquid mass;
%   3) reconstructed excess volume, protruded-NP equivalent fraction alpha,
%      and effective emerged-layer number N_shell(t);
%   4) Mie-based blue/red normalization over the experimental azimuthal FoV;
%   5) optical factors P(x_lambda,sigma), rho_lambda and eta_lambda;
%   6) radius-dependent Mie curves for the droplet-dominated contribution.
%
% The final common intensity scaling and the construction of the complete
% semi-empirical curves shown in the manuscript were carried out in Origin.
%
% IMPORTANT DISTINCTION
% ---------------------
% Some auxiliary calculations are kept for traceability,
% but they are NOT all part of the final state-variable reconstruction used
% in the manuscript. In particular, the legacy geometrical r_1st_shell and
% N_surf estimates must not be confused with the manuscript definition of
% t_(1-shell), which is obtained from N_shell(t)=1.
%
% EXTERNAL DEPENDENCIES
% ---------------------
%   Calculate_m.m <-- DOI 10.5281/zenodo.18619097
%
%   GeneratePattern.m <-- https://github.com/djbyways/GeneratePattern/tree/Working-w/mex-on-CPU
%   GeneratePatternPT.m
%
% GeneratePattern.m also calls two accelerated helper routines:
%   Mie_pt_vector_mex_C
%   Mie_ab_mex_omp
% If the compiled MEX versions are not available, pure-MATLAB fallback
% versions with the same names can be used. They are slower but sufficient
% for reproducing the calculations - see links to Mätzler MATLAB code below

%   Q_Mie.m =  Mie.m  by Mätzler <-- https://github.com/garatbeo/Mie-Simulation-Maetzler-MATLAB-code
%   Mie_ab.m 
%   Mie_pt.m
%
% 
%
% REQUIRED WORKSPACE INPUTS FOR ONE EXPERIMENTAL DROPLET
% ------------------------------------------------------
%   Ustab   - DC stabilization-voltage trace
%   r_opt   - optically measured droplet-radius trace
%   a_NP    - NP radius [m]
%   fit_NC  - fitted value of N*C expressed in um^3 (legacy fit convention)
%   k_prim  - fitted proportionality coefficient such that k_prim*Ustab is
%             expressed in m^3
%
% r_opt may be supplied in m, um, or nm and is converted to metres below.
% Ustab and r_opt must refer to the same sample positions in time.

%% 0. Constants and analysis settings

Temperature = 22;                 % Experimental temperature [deg C].
lambda_blue = 447.4e-9;           % Blue wavelength [m], s-polarized channel.
lambda_red  = 658e-9;             % Red wavelength [m], p-polarized channel.

rho_NP   = 2.196e3;               % Amorphous SiO2 density [kg/m^3 = mg/mL].
rho_host = 1.0206e3;              % DPG density [kg/m^3 = mg/mL].

% quantum efficiency for KAI-0340 sensor, ON Semiconductor in Pike F-032C camera, Allied Vision
QE_blue = 0.43;                   % Detector quantum efficiency at 447.4 nm.
QE_red  = 0.295;                  % Detector quantum efficiency at 658 nm.

% Effective packing fraction used when converting protruded NP volume into
% an equivalent number of emerged layers, as in Eq. (6) of the manuscript.
phi = 3/4;

% Reference layer number used in the final optical-visibility factor eta.
% The manuscript adopts N_shell_ref = 3 as an operational late-stage
% reference state, close to the optical-radius plateau.
N_shell_ref = 3;
NP_factor = (3/2)*phi*N_shell_ref;   % = 27/8 for phi=3/4 and N_shell=3.

% Experimental azimuthal collection range around 90 deg. The elevation
% angle need not be included explicitly in the Mie calculation, consistent
% with the procedure described in Sec. 2.2 of the manuscript.
theta_FoV = (90-17.7:0.1:90+17.7)*pi/180;

% Angular grid used in the single-NP calculation that generated
% the P(x_lambda,sigma) values. This is a full angular integration and is
% deliberately kept separate from theta_FoV.
theta_single_NP = (-180:0.5:180)*pi/180;

% Radius interval used in the common blue/red Mie normalization.
% It spans approximately one scattering beat. --> Change if another interval
% was used for a particular dataset.
norm_r_max_nm = 7.90e3;
norm_r_min_nm = 7.35e3;
norm_n_r = 5000;

% Number of points used in the LOWESS smoothing of the radius-dependent Mie
% curves. In the analyzed traces this corresponded approximately to one
% morphology-dependent-resonance beat.
mie_smoothing_points = 1000;

%% 1. Input checks, orientation, invalid values and radius units

required_vars = {'Ustab','r_opt','a_NP','fit_NC','k_prim'};
for iv = 1:numel(required_vars)
    if ~exist(required_vars{iv},'var') || isempty(eval(required_vars{iv}))
        error('Define required workspace variable "%s" before running this script.', required_vars{iv});
    end
end

% The following quantities must be numeric because all subsequent tests use
% arithmetic comparisons and finite-value checks.
if ~isnumeric(Ustab) || ~isnumeric(r_opt) || ~isnumeric(a_NP) || ...
        ~isnumeric(fit_NC) || ~isnumeric(k_prim)
    error('Ustab, r_opt, a_NP, fit_NC and k_prim must all be numeric.');
end

% Force the two experimental traces to column vectors. This changes neither
% their values nor their ordering; it only prevents accidental row/column
% mismatches in later element-wise operations.
Ustab = Ustab(:);
r_opt = r_opt(:);

if numel(Ustab) ~= numel(r_opt)
    error('Ustab and r_opt must have the same number of samples.');
end

% The original working script explicitly searched for NaNs at the beginning
% of the radius trace and then separately searched for the first non-zero
% value. Here both ideas are retained but made more general:
%
%   isfinite(r_opt) rejects NaN, +Inf and -Inf;
%   r_opt > 0 rejects zero placeholders and any nonphysical negative radius.
%
% We do NOT delete such entries from the experimental trace. We only use the
% valid positive entries to determine the unit scale and the first physical
% radius. Keeping the original indexing is important because Ustab and r_opt
% must remain synchronized sample-by-sample.
valid_positive_r = isfinite(r_opt) & (r_opt > 0);
finite_r = r_opt(valid_positive_r);
if isempty(finite_r)
    error('r_opt contains no finite positive radii.');
end

% Infer the input length unit from a robust central value rather than from a
% single sample. Typical droplet radii are several micrometres, so values of
% order 1-100 are interpreted as um and values >1000 as nm.
r_scale_test = median(finite_r);
if r_scale_test > 1e3
    r_opt = r_opt*1e-9;            % nm -> m
    fprintf('r_opt converted from nm to m.\n');
elseif r_scale_test > 1
    r_opt = r_opt*1e-6;            % um -> m
    fprintf('r_opt converted from um to m.\n');
end

% Find the FIRST finite, strictly positive radius. This reproduces the
% intention of the two searches in the original code: skip initial NaNs and
% skip initial zeros before the first actual shadowgraphy radius is present.
first_valid_r = find(isfinite(r_opt) & r_opt > 0,1,'first');
a = r_opt(first_valid_r);          % First recorded physical droplet radius [m].

%% 2. NP number and mass-equivalent radius
%
% This section implements the mass-balance quantities corresponding to
% Eqs. (1)-(3) of the manuscript. N is fixed by the early interval in which
% the mass-equivalent and optical radii coincide.

% Legacy fit convention: fit_NC = N*C, where C was expressed in um^3.
% C is NOT a concentration. It is the density-contrast volume term
% a_NP^3*(rho_NP/rho_host - 1) appearing in the fitted relation
% (k'*U - N*C)^(1/3).
C_um3 = (a_NP*1e6)^3 * (rho_NP/rho_host - 1);
N = fit_NC / C_um3;                % Total NP number; constant during evaporation.

% The same C expressed in SI units. This form is used directly with
% k_prim*Ustab, which is assumed here to be expressed in m^3.
C_m3 = a_NP^3 * (rho_NP/rho_host - 1);

% Eq. (2): mass-equivalent radius. Non-finite Ustab values propagate to r_m
% rather than being silently removed. A non-positive finite r_m^3 usually
% indicates an inconsistent fit or data interval and is therefore flagged.
r_m_cubed = k_prim*Ustab - N*C_m3;
if any(r_m_cubed <= 0 & isfinite(r_m_cubed))
    warning('Some reconstructed r_m^3 values are non-positive; inspect fit_NC, k_prim and Ustab.');
end
r_m = nthroot(r_m_cubed,3);        % Mass-equivalent radius [m].

% Dry NP mass expected if all liquid were removed. This fully dry state is probably not reached within
% the recorded experimental interval; m_dry is therefore mainly a reference; see also r_fin in section 5 below.
m_dry = (4*pi/3)*a_NP^3*N*rho_NP;

% Eq. (3): instantaneous DPG mass inferred from the electrodynamic signal.
% This remains physically meaningful as long as the fitted k_prim and N are
% valid for the same droplet charge and trap geometry.
m_host = (4*pi/3)*(rho_host*k_prim*Ustab - rho_NP*N*a_NP^3);

%% 3. Initial concentration implied by reconstructed N
%
% In the preferred analysis direction N is obtained from the electrodynamic
% weighing fit, and the initial concentration is then inferred from N. This avoids
% using the nominal prepared concentration as the primary source of N.

c_NP = N*(a_NP^3*rho_NP)/a^3;     % Initial NP mass concentration [mg/mL].
c_NP_vol = N*a_NP^3/a^3;          % Initial NP volume fraction [dimensionless].

%% 4. Excess volume, protruded-NP equivalents and effective layer number
%
% These are the quantities used in Eqs. (4)-(6) of the manuscript.

% Eq. (4): beta is a DIMENSIONLESS normalized excess-volume parameter. It
% compares the outer volume seen by shadowgraphy, r_opt^3, with the volume
% implied by electrodynamic weighing, k_prim*Ustab. It should not itself be
% read as a literal fraction of protruded particles.
beta = (r_opt.^3 - k_prim*Ustab)/(N*a_NP^3);

% Eq. (5): alpha is the effective protruded fraction. More precisely,
% N*alpha is interpreted as the number of fully protruded-NP equivalents.
% This allows partial protrusion and heterogeneous surface structures to be
% represented by a continuous variable rather than by an integer NP count.
alpha = 3*(beta + rho_NP/rho_host - 1);

% Small negative values can appear before surface emergence because beta is
% a difference of comparable measured quantities. They have no physical
% meaning in the adopted reconstruction and are therefore set to zero.
alpha(alpha < 0) = 0;

% Eq. (6): effective number of emerged NP layers. N_shell is continuous and
% model-derived. N_shell=1 or 3 denotes an EQUIVALENT amount of emerged NP
% material, not necessarily one or three ideal monolayers.
N_shell = (2/9)*N.*alpha.*(a_NP./r_opt).^2;

%% 5. Auxiliary legacy surface-population diagnostics
% The calculations in this section are useful as consistency/intuition checks, but they do NOT define
% beta, alpha or N_shell and they are NOT used to define the manuscript
% times t_(1-shell) and t_(3-shell).

% In the "messy" script the variable r represented a radius reconstructed from
% the electrodynamic signal. The corresponding present notation is r_m.
r_aux = r_m;

% LEGACY geometrical estimate of the radius at completion of a first shell,
% assuming NPs are swept from an initially homogeneous shrinking volume.
% This is a different construction from the final manuscript criterion
% N_shell(t)=1. It is retained only because it was used as an auxiliary check.
fun_1st_shell = @(r_1st_shell) ...
    N*(1-(r_1st_shell/a)^3) - 3*(r_1st_shell/a_NP)^2;
r_1st_shell0 = 7e-6;               % Original numerical starting guess [m].
r_1st_shell = fzero(fun_1st_shell,r_1st_shell0);

% Auxiliary initial contribution: NPs contained within a near-surface shell
% of thickness 2*a_NP. This was included in the original estimate of N_surf
% because the earliest measured droplet state need not start from a perfectly
% empty surface layer.
N_in_2a_NP = (a^3-(a-2*a_NP)^3)*c_NP/(a_NP^3*rho_NP);

% Surface-population estimate from the old shrinking-volume picture.
% Exploratory work suggested kappa close to one, so no additional fitted exponent is
% introduced here.
kappa = 1; % potentially, the fraction of NPs which surface from the evaporated volume, used in ODE
N_surf = (1-(r_aux/a).^(3*kappa))*N + N_in_2a_NP;

% Mean nearest-neighbour centre-to-centre distance on the surface. The
% sqrt(3) factor comes from the effective 2D packing approximation used in
% the original notes (surface filling fraction of order 3/4).
n_n_dist = nan(size(N_surf));
valid_N_surf = isfinite(N_surf) & (N_surf > 0) & isfinite(r_aux);
n_n_dist(valid_N_surf) = sqrt(3)*r_aux(valid_N_surf)./sqrt(N_surf(valid_N_surf));

% Surface-to-surface NP separation normalized by the red wavelength. This
% quantity was retained in the original notes as a possible indicator of
% when inter-NP optical coupling/correlation may become important.
NP_surf_dist_red_lambda = (n_n_dist-2*a_NP)/lambda_red;

% Number of NPs associated with the legacy complete first geometrical shell.
N_1st_shell = 3*(r_1st_shell/a_NP)^2;

% Initial mean centre-to-centre NP spacing in the droplet volume, assuming
% an initially homogeneous 3D distribution. The ratio below expresses this
% spacing in NP diameters.
n_n_3D_dist = a*(3/(4*N))^(1/3);
n_n_3D_dist_by_2a_NP = n_n_3D_dist/(2*a_NP);

% Reference radius of a completely dry aggregate if all N particles formed
% a sphere with packing fraction phi=3/4. This is a consistency estimate,
% not an assertion that the experiment actually reaches this dry state.
r_fin = a_NP*(4*N/3)^(1/3);

%% 6. Refractive indices and full-Mie single-NP optical quantities
% This section implements the final full-Mie route used in the manuscript.
% Older Rayleigh approximations, wet/dry interpolation formulas and empirical
% "granule visibility" trial factors are intentionally not retained.

% Calculate_m expects wavelength in nm and temperature in deg C.
% The SiO2 and DPG branches use the temperature-dependent dispersions stored in
% Calculate_m.m.
n_SiO2_red  = Calculate_m(Temperature,lambda_red*1e9,'fSiO2');
n_SiO2_blue = Calculate_m(Temperature,lambda_blue*1e9,'fSiO2');
n_DPG_red   = Calculate_m(Temperature,lambda_red*1e9,'DPG');
n_DPG_blue  = Calculate_m(Temperature,lambda_blue*1e9,'DPG');

% Eq. (13): phase-size parameter rho_lambda for a dry emerged silica NP layer in
% air. The contrast is therefore n_SiO2 - n_air, with n_air approximated as
% one. Physically, rho is the phase delay accumulated across one NP diameter
% relative to the surrounding medium.
rho_red  = 4*pi*a_NP*(n_SiO2_red  - 1)/lambda_red;
rho_blue = 4*pi*a_NP*(n_SiO2_blue - 1)/lambda_blue;

% Mie size parameters for a single NP in air. Q_Mie uses the standard Mie
% convention x=k_out*a and a RELATIVE refractive index m=n_particle/n_out.
% With n_out = n_air approximately equal to one, n_SiO2 itself is used as m.
x_red  = 2*pi*a_NP/lambda_red;
x_blue = 2*pi*a_NP/lambda_blue;

% Full-Mie scattering efficiencies. In the Mätzler-style result vector used
% here, element 2 is Q_sca and other elements are discarded as not needed here.
% These replace the exploratory Rayleigh estimates.
mie_result_red  = Q_Mie(n_SiO2_red,x_red);
mie_result_blue = Q_Mie(n_SiO2_blue,x_blue);
Q_sca_Mie_red  = mie_result_red(2);
Q_sca_Mie_blue = mie_result_blue(2);

% Eqs. (14) and (A.3): optical-visibility/coherence-survival factor evaluated
% at the fixed reference layer number N_shell_ref. It is NOT a time-dependent
% relaxation function; the time dependence enters the separate inverse-time
% factor of the semi-empirical model.
eta_red  = exp(-NP_factor*Q_sca_Mie_red);
eta_blue = exp(-NP_factor*Q_sca_Mie_blue);

%% 7. Single-NP polarization factors P(x_lambda,sigma)
%
% IMPORTANT: the code integrates the single-NP response over the
% full angular grid theta_single_NP, not over the camera FoV.

% GeneratePattern requires r and wavelength in the same units. Here both the
% NP radius and wavelengths are expressed in nm.
a_NP_nm = a_NP*1e9;

% Polarization convention comes directly from GeneratePattern.m:
%   0 = linear polarization transverse to the scattering plane = s;
%   1 = linear polarization in the scattering plane = p.
waves_red.wavelength = lambda_red*1e9;      % nm
waves_red.polarization = 1;                 % p-polarized red channel
waves_red.theta = pi;                       % retained original propagation-angle setting

waves_blue.wavelength = lambda_blue*1e9;    % nm
waves_blue.polarization = 0;                % s-polarized blue channel
waves_blue.theta = pi;                      % retained original propagation-angle setting

% GeneratePattern is written in terms of relative refractive index. Again,
% because the surrounding medium here is air with n approximately equal to
% one, n_SiO2 is numerically the required relative index.
I_NP_red = GeneratePattern(a_NP_nm,n_SiO2_red,theta_single_NP,waves_red);
I_NP_blue = GeneratePattern(a_NP_nm,n_SiO2_blue,theta_single_NP,waves_blue);

% Integrate the calculated single-NP intensities over the retained angular
% grid. Absolute intensity is not used; only the relative blue/red response
% after geometric-mean normalization is needed.
sumI_NP_red = sum(I_NP_red,'all');
sumI_NP_blue = sum(I_NP_blue,'all');

% Eq. (12): geometric-mean normalization. By construction P_blue*P_red = 1.
% This retains the wavelength/polarization contrast while removing an
% arbitrary common intensity scale.
P_norm = sqrt(sumI_NP_blue*sumI_NP_red);
P_red = sumI_NP_red/P_norm;
P_blue = sumI_NP_blue/P_norm;

%% 8. Blue/red Mie normalization over the experimental FoV
%
% The Mie intensity is averaged over both the detector azimuthal range and a
% droplet-radius interval spanning approximately one scattering beat. This
% prevents the inter-channel scale factor from being determined by one
% accidental MDR maximum or minimum.

r_norm_nm = linspace(norm_r_max_nm,norm_r_min_nm,norm_n_r);

% The retained original normalization block used DPG refractive indices for
% this common early-droplet normalization. The time-dependent effective-index
% correction is applied later, in the radius-dependent droplet curves.
% GeneratePattern uses relative refractive index; with air as the external
% medium, n_DPG is numerically used as the relative index.
I_norm_red = GeneratePattern(r_norm_nm,n_DPG_red,theta_FoV,waves_red);
I_norm_blue = GeneratePattern(r_norm_nm,n_DPG_blue,theta_FoV,waves_blue);

% Average simultaneously over radius and azimuthal scattering angle (over
% one scattering beat).
meanI_red = mean(I_norm_red,'all');
meanI_blue = mean(I_norm_blue,'all');

% First obtain the optical Mie ratio, then multiply by the detector quantum-
% efficiency ratio. This restores the physically meaningful relative scale
% that was lost when each experimental trace was normalized independently.
ratio_BLUE_RED_Mie = meanI_blue/meanI_red;
ratio_QE = QE_blue/QE_red;
R_BLUE_RED = ratio_QE*ratio_BLUE_RED_Mie;

%% 9. Radius-dependent droplet-dominated Mie contribution
% Implements the effective-index approximation of Eq. (10) and the Mie
% curves used in the droplet-dominated term of Eq. (9).
%
% Invalid or zero experimental radii are NOT replaced by invented values.
% Instead, the Mie calculation is carried out only at samples having a finite
% positive r_opt, and NaN is retained at invalid positions so that the time
% indexing remains aligned with the experimental trace.

valid_mie = isfinite(r_opt) & (r_opt > 0);

m_eff_red = nan(size(r_opt));
m_eff_blue = nan(size(r_opt));

% Eq. (10): simple volume mixing. The NP volume is constant while the droplet
% shrinks, so the NP volume fraction scales as N*(a_NP/r_opt)^3.
m_eff_red(valid_mie) = N*(a_NP./r_opt(valid_mie)).^3.* ...
    (n_SiO2_red-n_DPG_red) + n_DPG_red;
m_eff_blue(valid_mie) = N*(a_NP./r_opt(valid_mie)).^3.* ...
    (n_SiO2_blue-n_DPG_blue) + n_DPG_blue;

% Convert only the valid optical radii to nm for GeneratePattern. Both radius
% and wavelength must use the same units.
r_opt_nm_valid = r_opt(valid_mie)*1e9;

% Calculate the angularly integrated Mie response for every valid measured
% radius. Here m_eff is again used as the relative index because the droplet
% is surrounded by air with n approximately equal to one.
I_drop_red_2D = GeneratePattern(r_opt_nm_valid,m_eff_red(valid_mie),theta_FoV,waves_red);
I_drop_blue_2D = GeneratePattern(r_opt_nm_valid,m_eff_blue(valid_mie),theta_FoV,waves_blue);

% Keep the original experimental indexing: invalid radius samples remain NaN
% rather than being removed from the arrays.
I_drop_red = nan(size(r_opt));
I_drop_blue = nan(size(r_opt));
I_drop_red(valid_mie) = sum(I_drop_red_2D,2);
I_drop_blue(valid_mie) = sum(I_drop_blue_2D,2);

% The raw Mie curves contain rapid morphology-dependent resonances. LOWESS
% smoothing over approximately one beat retains the slowly varying envelope
% used as the droplet-dominated contribution. Smoothing is performed only on
% finite calculated samples and then mapped back to the original indexing.
% This was originally done in Origin - needs checking
I_drop_red_smooth = nan(size(I_drop_red));
I_drop_blue_smooth = nan(size(I_drop_blue));

valid_drop_red = isfinite(I_drop_red);
valid_drop_blue = isfinite(I_drop_blue);

if any(valid_drop_red)
    smooth_span_red = min(mie_smoothing_points,nnz(valid_drop_red));
    I_drop_red_smooth(valid_drop_red) = ...
        smooth(I_drop_red(valid_drop_red),smooth_span_red,'lowess');
end

if any(valid_drop_blue)
    smooth_span_blue = min(mie_smoothing_points,nnz(valid_drop_blue));
    I_drop_blue_smooth(valid_drop_blue) = ...
        smooth(I_drop_blue(valid_drop_blue),smooth_span_blue,'lowess');
end

%% 10. Compact numerical summary
% These printed quantities are useful for a quick sanity check against the
% values reported in the manuscript/Table A1 and against earlier notebooks.

fprintf('\n--- Reconstruction and optical-factor summary ---\n');
fprintf('N = %.6g NPs\n',N);
fprintf('Initial c_NP = %.6g mg/mL\n',c_NP);
fprintf('a_NP = %.6g nm (radius), 2a_NP = %.6g nm\n',a_NP*1e9,2*a_NP*1e9);
fprintf('P_blue = %.6g, P_red = %.6g\n',P_blue,P_red);
fprintf('rho_blue = %.6g, rho_red = %.6g\n',rho_blue,rho_red);
fprintf('Q_sca_Mie_blue = %.6g, Q_sca_Mie_red = %.6g\n',Q_sca_Mie_blue,Q_sca_Mie_red);
fprintf('eta_blue = %.6g, eta_red = %.6g\n',eta_blue,eta_red);
fprintf('R_BLUE_RED = %.6g (includes detector QE ratio)\n',R_BLUE_RED);
fprintf('Legacy first-shell auxiliary radius = %.6g um\n',r_1st_shell*1e6);
fprintf('Initial 3D NP spacing = %.6g um\n',n_n_3D_dist*1e6);

%% 11. Variables intentionally retained in the workspace
% Main reconstruction used in the manuscript:
%   N, r_m, m_host, beta, alpha, N_shell
%
% Optical factors used in the semi-empirical model:
%   P_blue, P_red, rho_blue, rho_red, eta_blue, eta_red
%   Q_sca_Mie_blue, Q_sca_Mie_red
%
% Experimental blue/red normalization:
%   R_BLUE_RED
%
% Droplet-dominated Mie curves:
%   I_drop_blue, I_drop_red
%   I_drop_blue_smooth, I_drop_red_smooth
%
% Auxiliary legacy diagnostics retained for traceability only:
%   c_NP, c_NP_vol, r_1st_shell, N_surf, n_n_dist,
%   NP_surf_dist_red_lambda, N_1st_shell, n_n_3D_dist,
%   n_n_3D_dist_by_2a_NP, r_fin
