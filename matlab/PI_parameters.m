function cfg = PI_parameters(case_name)
%PI_PARAMETERS Parameters transcribed from Supplementary Notes 5--7.
% Lengths: m; wavevectors: rad/m. RGB column order is R, G, B.
% fabrication_size is NOT the numerical FFT size; target arrays set the latter.
cfg.case_name = case_name;
cfg.f_m = 0.15;
cfg.stop_mean = 0.95;
cfg.dof_fraction = 0.90;
cfg.endpoint_policy = 'sampled';
cfg.propagation = 'paraxial'; % Consistent with reduced-scale similarity.
cfg.seed = [];               % Set explicitly; the manuscript gives no seed.
cfg.z_eval_m = [];           % Supply an independent axial evaluation grid.
cfg.complex_iterations = 0;  % Optional initializer, separate from phase iteration.
cfg.search = struct('enabled',false,'step',0.05,'min_mean',0.90, ...
    'max_trials',[]);        % A finite search budget must be supplied if enabled.
cfg.shift_xy_m = [];         % Fig. 4: eight [x y] image positions, in row order.
cfg.polarization_evaluator = []; % Optional registered, multi-wavelength evaluator.
cfg.common_phase = [];      % Optional replacement for the Jones projection.
cfg.illumination_radius_m = []; % Optional device-plane illumination aperture.
cfg.fabrication_size = [];
cfg.device_width_m = [];
cfg.grating_period_m = [];
cfg.central_disk = false;
switch case_name
    case {'Fig2','Fig3'}
        cfg.lambda_m = 532e-9;
        cfg.p_device_m = 3.74e-6;
        cfg.relay_magnification = 0.5;
        cfg.p_eff_m = 1.87e-6;
        cfg.scale = 4;
        cfg.n_components = 1;
        cfg.max_iter = 300;
        cfg.complex_iterations = []; % Actual stage length is not specified.
        if strcmp(case_name,'Fig2')
            cfg.L_m = 0.70; cfg.b_m = 0.20;
            cfg.z_opt_m = 0:0.10:0.70;
            cfg.region_ids = 1;
            cfg.rings = {[3.0140e4 7.0828e3]};
            cfg.target_extent_m = [0.025 0.025];
        else
            cfg.L_m = 0.55; cfg.b_m = 0.125;
            cfg.z_opt_m = [0:0.10:0.50 0.55];
            cfg.region_ids = [1 2]; % Inner Gabor; outer Girl with a Pearl Earring.
            cfg.rings = {[3.0140e4 9.0419e3; 6.0279e4 4.5209e3]};
            cfg.target_extent_m = []; % Not separately specified in Note 5.
        end
    case {'Fig4','Fig5'}
        cfg.lambda_m = [638 561 488]*1e-9;
        cfg.p_meta_m = 500e-9;
        cfg.p_device_m = 1000e-9; % Effective holographic pixel, not pillar pitch.
        cfg.fabrication_size = [2500 2500];
        cfg.device_width_m = 2.5e-3;
        cfg.scale = 15;          % Both cases use 15 in the latest supplied file.
        cfg.max_iter = 200;
        cfg.central_disk = true;
        if strcmp(case_name,'Fig4')
            cfg.relay_magnification = 0.5;
            cfg.p_eff_m = 500e-9;
            cfg.n_components = 1;
            cfg.L_m = 1.25; cfg.b_m = 0.475;
            cfg.z_opt_m = [0:0.10:1.20 1.25];
            cfg.region_ids = 8:-1:1;
            cfg.target_extent_m = [0.025 0.025];
            cfg.array_extent_m = [0.075 0.075];
            R = [7.0358 14.072;16.986 5.8287;22.137 4.4725;26.258 3.7705; ...
                 29.804 3.3219;32.967 3.0032;35.849 2.7617;38.515 2.5705];
            G = [7.5031 15.006;18.114 6.2158;23.607 4.7696;28.002 4.0209; ...
                 31.784 3.5425;35.156 3.2027;38.230 2.9451;41.073 2.7413];
            B = [8.0448 16.090;19.422 6.6645;25.311 5.1139;30.024 4.3112; ...
                 34.078 3.7982;37.694 3.4339;40.990 3.1578;44.039 2.9392];
        else
            cfg.relay_magnification = 1;
            cfg.p_eff_m = 1000e-9;
            cfg.grating_period_m = 1000e-9; % Eq. S7: distinguish from p_meta.
            cfg.n_components = 2; % Component order throughout: [RCP, LCP].
            cfg.L_m = 0.30; cfg.b_m = 0;
            cfg.z_opt_m = 0:0.05:0.30;
            cfg.region_ids = 7:-1:1;
            cfg.target_extent_m = [0.020 0.020];
            R = [14.362 28.724;34.672 11.898;45.186 9.1294;53.599 7.6964; ...
                 60.837 6.7806;67.293 6.1301;73.176 5.6372];
            G = [15.316 30.631;36.975 12.688;48.187 9.7358;57.159 8.2076; ...
                 64.878 7.2310;71.762 6.5373;78.037 6.0117];
            B = [16.421 32.843;39.645 13.604;51.666 10.439;61.285 8.8001; ...
                 69.562 7.7530;76.943 7.0093;83.670 6.4457];
        end
        cfg.rings = {R*1e3,G*1e3,B*1e3};
    otherwise
        error('Choose Fig2, Fig3, Fig4 or Fig5.');
end
cfg.delta_kz_nominal = 4*pi/cfg.L_m;
cfg.target_rescale = cfg.lambda_m(min(2,numel(cfg.lambda_m)))./cfg.lambda_m;
L=cfg.L_m; b=cfg.b_m;
cfg.zeta_window_m=b+[-L/2 L/2];
cfg.axial_window=@(zeta) double(abs(zeta-b)<=L/2+8*eps(L));
cfg.longitudinal_weight=@(q) window_spectrum(q,L,b);
% These functions expose Eqs. (2)--(4). Discrete synthesis uses the reported
% rectangular supports and shifted design planes, not a second sinc weighting.
end

function W=window_spectrum(q,L,b)
% Unnormalized sinc(u)=sin(u)/u; no Signal Processing Toolbox is needed.
u=q*L/2; value=ones(size(u)); nz=u~=0;
value(nz)=sin(u(nz))./u(nz);
W=L*value.*exp(-1i*q*b);
end
