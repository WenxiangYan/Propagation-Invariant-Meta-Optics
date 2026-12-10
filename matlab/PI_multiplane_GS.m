function out = PI_multiplane_GS(data,cfg)
%PI_MULTIPLANE_GS Scalar / RGB / Jones multi-plane constrained iteration.
% data.E{region,colour}: prescribed complex amplitude, Jones order [RCP,LCP].
% All regions in this call are combined coherently before the stopping score.
% For Fig. 4 call separately per image; for Fig. 5 call with all seven regions.
A=size(data.E,1); C=size(data.E,2); Q=cfg.n_components;
assert(C==numel(cfg.lambda_m) && A==numel(cfg.region_ids));
assert(~isempty(cfg.seed) && isscalar(cfg.seed) && cfg.seed>=0 && ...
    cfg.seed==floor(cfg.seed),'Set cfg.seed explicitly.');
assert(~isempty(cfg.complex_iterations) && cfg.complex_iterations>=0 && ...
    cfg.complex_iterations==floor(cfg.complex_iterations), ...
    'Set complex_iterations explicitly (0 disables the optional initializer).');
assert(cfg.max_iter>=1 && cfg.max_iter==floor(cfg.max_iter));
assert(all(isfinite(cfg.z_opt_m)) && ~isempty(cfg.z_opt_m));
zeta=cfg.z_opt_m-cfg.f_m;
assert(all(zeta>=cfg.zeta_window_m(1)-1e-12 & ...
    zeta<=cfg.zeta_window_m(2)+1e-12),'Design planes must lie in the axial window.');
saved_rng=rng; restore_rng=onCleanup(@()rng(saved_rng)); %#ok<NASGU>
rng(cfg.seed,'twister');
S=cell(A,C); models=cell(1,C); I_target=cell(1,C);
for c=1:C
    shape=[size(data.E{1,c},1) size(data.E{1,c},2)];
    models{c}=PI_prepare_grid(shape,cfg,c);
    assert(isequal(size(data.roi{c}),shape) && islogical(data.roi{c}));
    Etot=complex(zeros([shape Q]));
    for a=1:A
        E=data.E{a,c};
        assert(isequal([size(E,1) size(E,2)],shape) && size(E,3)==Q ...
            && all(isfinite(E(:))) && any(abs(E(:))>0));
        diffuser=exp(2i*pi*rand(shape)); % Shared by the Jones pair.
        S{a,c}=complex(zeros(size(E)));
        for q=1:Q, S{a,c}(:,:,q)=F(E(:,:,q).*diffuser); end
        Etot=Etot+E;
    end
    I_target{c}=sum(abs(Etot).^2,3);
    assert(isfinite(PI_pcc(I_target{c},I_target{c},data.roi{c})), ...
        'Target intensity must vary within the PCC region.');
end
history.stage={}; history.iteration=[]; history.mean_fidelity=[];
history.channel_PCC={};
modes={'phase_only'}; budgets=cfg.max_iter;
if cfg.complex_iterations>0
    modes={'complex','phase_only'}; budgets=[cfg.complex_iterations cfg.max_iter];
end
for stage=1:numel(modes)
    mode=modes{stage}; S=project(S,models,mode);
    for iteration=1:budgets(stage)
        Snext=cell(A,C); curves=zeros(C,numel(cfg.z_opt_m));
        for c=1:C
            g=models{c}; accum=cell(A,1);
            for a=1:A, accum{a}=complex(zeros(size(S{a,c}))); end
            for n=1:numel(cfg.z_opt_m)
                H=exp(1i*g.phase_rate*(cfg.z_opt_m(n)-g.f_m)/g.z_divisor);
                Utotal=complex(zeros(size(S{1,c})));
                for a=1:A
                    U=complex(zeros(size(S{a,c})));
                    for q=1:Q, U(:,:,q)=Fi(S{a,c}(:,:,q).*H); end
                    Utotal=Utotal+U;
                    E=data.E{a,c};
                    if Q==1
                        V=abs(E).*exp(1i*angle(U));
                    else
                        % Least-squares common phase; preserves target Jones ratios.
                        alpha=angle(sum(conj(E).*U,3));
                        if ~isempty(cfg.common_phase), alpha=cfg.common_phase(U,E); end
                        V=bsxfun(@times,E,exp(1i*alpha));
                    end
                    for q=1:Q
                        accum{a}(:,:,q)=accum{a}(:,:,q)+F(V(:,:,q)).*conj(H);
                    end
                end
                % Utotal is the reconstructed field BEFORE amplitude replacement.
                curves(c,n)=PI_pcc(sum(abs(Utotal).^2,3),I_target{c},data.roi{c});
            end
            for a=1:A, Snext{a,c}=accum{a}./numel(cfg.z_opt_m); end
        end
        score=mean(curves(:));
        assert(isfinite(score),'Undefined PCC; check target, ROI and reconstruction.');
        history.stage{end+1,1}=mode;
        history.iteration(end+1,1)=iteration;
        history.mean_fidelity(end+1,1)=score;
        history.channel_PCC{end+1,1}=curves;
        % Retain the evaluated state at termination; never export an unscored update.
        if iteration==budgets(stage) || (strcmp(mode,'phase_only') && score>cfg.stop_mean)
            break;
        end
        S=project(Snext,models,mode);
    end
end
out.spectra=S; out.models=models; out.cfg=cfg;
out.target_intensity=I_target; out.roi=data.roi; out.history=history;
out.mean_fidelity=score; out.design_channel_PCC=curves;
out.design_fidelity=mean(curves,1);
out.representation='ideal constrained angular spectra';
out.eval=[];
if ~isempty(cfg.z_eval_m), out.eval=PI_fidelity_curve(out,cfg.z_eval_m); end
end

function S=project(S,g,mode)
for c=1:size(S,2)
    for a=1:size(S,1)
        W=g{c}.masks(:,:,a);
        if strcmp(mode,'phase_only'), S{a,c}=exp(1i*angle(S{a,c})); end
        S{a,c}=bsxfun(@times,S{a,c},W);
    end
end
end
function S=F(U), S=fftshift(fft2(ifftshift(U))); end
function U=Fi(S), U=fftshift(ifft2(ifftshift(S))); end
