function out = PI_workflows(data,cfg)
%PI_WORKFLOWS Note 5 single/double annulus, Note 6 RGB, Note 7 full vector field.
% Target row order follows cfg.region_ids; columns follow cfg.lambda_m.
% Scalar targets are complex amplitudes (sqrt of desired intensity).
switch cfg.case_name
    case 'Fig2'
        out=PI_refine_bandwidth(data,cfg); out.layout_complete=true;
        return;
    case 'Fig5'
        assert(~cfg.search.enabled,'Note 7 uses fixed spectral supports.');
        out=PI_multiplane_GS(data,cfg); out.layout_complete=true;
        return;
    case {'Fig3','Fig4'}
        if strcmp(cfg.case_name,'Fig4')
            assert(~cfg.search.enabled,'Note 6 uses fixed spectral supports.');
        end
    otherwise
        error('Unknown case_name.');
end
A=numel(cfg.region_ids); C=numel(cfg.lambda_m);
assert(isequal(size(data.E),[A C]));
models=cell(1,C);
for c=1:C
    shape=[size(data.E{1,c},1),size(data.E{1,c},2)];
    models{c}=PI_prepare_grid(shape,cfg,c);
end
parts=cell(A,1); S=cell(A,C); used=cfg;
for a=1:A
    sub=cfg; sub.region_ids=cfg.region_ids(a);
    sub.central_disk=cfg.central_disk && a==1;
    sub.shift_xy_m=[]; sub.z_eval_m=cfg.z_eval_m;
    sub.polarization_evaluator=[];
    for c=1:C
        sub.rings{c}=cfg.rings{c}(a,:);
        if strcmp(cfg.case_name,'Fig4'), sub.mask_edges{c}=models{c}.edges(a,:); end
    end
    if strcmp(cfg.case_name,'Fig3') && cfg.search.enabled
        r=sub.rings{1}(1); lower=0; upper=Inf;
        if a>1, lower=used.rings{1}(a-1,1)+used.rings{1}(a-1,2)/2; end
        if a<A, upper=used.rings{1}(a+1,1)-used.rings{1}(a+1,2)/2; end
        sub.search.max_width=2*min(r-lower,upper-r);
    end
    d.E=data.E(a,:); d.roi=data.roi;
    if isfield(data,'region_roi'), d.roi=data.region_roi(a,:); end
    if strcmp(cfg.case_name,'Fig3')
        parts{a}=PI_refine_bandwidth(d,sub);
    else
        parts{a}=PI_multiplane_GS(d,sub); % Joint RGB score for this one image.
    end
    S(a,:)=parts{a}.spectra;
    for c=1:C, used.rings{c}(a,:)=parts{a}.cfg.rings{c}; end
end
out.parts=parts; out.spectra=S; out.cfg=used; out.roi=data.roi;
out.representation='ideal constrained angular spectra'; out.eval=[];
out.layout_complete=~strcmp(cfg.case_name,'Fig4') || ~isempty(cfg.shift_xy_m);
out.target_intensity=cell(1,C); out.models=cell(1,C);
if strcmp(cfg.case_name,'Fig4') && out.layout_complete
    assert(isequal(size(cfg.shift_xy_m),[A 2]) && all(isfinite(cfg.shift_xy_m(:))));
end
for c=1:C
    shape=[size(data.E{1,c},1),size(data.E{1,c},2)];
    out.models{c}=PI_prepare_grid(shape,used,c); g=out.models{c};
    Etot=complex(zeros(size(data.E{1,c})));
    for a=1:A
        E=data.E{a,c};
        if strcmp(cfg.case_name,'Fig4') && out.layout_complete
            ramp=exp(-1i*(g.KX*cfg.shift_xy_m(a,1)+g.KY*cfg.shift_xy_m(a,2)));
            out.spectra{a,c}=bsxfun(@times,out.spectra{a,c},ramp);
            for q=1:size(E,3)
                E(:,:,q)=fftshift(ifft2(ifftshift( ...
                    fftshift(fft2(ifftshift(E(:,:,q)))).*ramp)));
            end
        end
        Etot=Etot+E;
    end
    out.target_intensity{c}=sum(abs(Etot).^2,3);
end
if ~out.layout_complete
    out.target_intensity={}; % Eight independently centred images are not a layout.
elseif ~isempty(cfg.z_eval_m)
    out.eval=PI_fidelity_curve(out,cfg.z_eval_m);
end
end
