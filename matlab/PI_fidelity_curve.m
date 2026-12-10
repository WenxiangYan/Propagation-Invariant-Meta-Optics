function ev = PI_fidelity_curve(out,z_m)
%PI_FIDELITY_CURVE Independently evaluate the exported, combined spectra.
% Colour PCCs are calculated on each channel's native, registered target grid.
% Optional C_pol callback: f(fields,models,z_m), returning one scalar score.
assert(~isempty(out.target_intensity),'Supply image positions before full-layout scoring.');
z_m=z_m(:).'; assert(numel(z_m)>=2 && all(isfinite(z_m)) && all(diff(z_m)>0));
C=size(out.spectra,2); A=size(out.spectra,1);
total=cell(1,C); fields=cell(1,C); ev.channel_PCC=zeros(C,numel(z_m));
ev.C_pol=[];
if ~isempty(out.cfg.polarization_evaluator), ev.C_pol=nan(size(z_m)); end
for c=1:C
    total{c}=complex(zeros(size(out.spectra{1,c})));
    for a=1:A, total{c}=total{c}+out.spectra{a,c}; end
end
for n=1:numel(z_m)
    for c=1:C
        g=out.models{c}; H=exp(1i*g.phase_rate*(z_m(n)-g.f_m)/g.z_divisor);
        U=complex(zeros(size(total{c})));
        for q=1:size(U,3)
            U(:,:,q)=fftshift(ifft2(ifftshift(total{c}(:,:,q).*H)));
        end
        fields{c}=U;
        ev.channel_PCC(c,n)=PI_pcc(sum(abs(U).^2,3),out.target_intensity{c},out.roi{c});
    end
    if ~isempty(ev.C_pol)
        value=out.cfg.polarization_evaluator(fields,out.models,z_m(n));
        assert(isreal(value) && isscalar(value)); ev.C_pol(n)=value;
    end
end
ev.z_m=z_m; ev.C_colour=mean(ev.channel_PCC,1);
ev.DoF_colour=PI_DoF(z_m,ev.C_colour,out.cfg.dof_fraction,out.cfg.endpoint_policy);
ev.peak_fidelity_pass=ev.DoF_colour.Cmax>=0.90;
if ~isempty(ev.C_pol)
    ev.DoF_pol=PI_DoF(z_m,ev.C_pol,out.cfg.dof_fraction,out.cfg.endpoint_policy);
end
end
