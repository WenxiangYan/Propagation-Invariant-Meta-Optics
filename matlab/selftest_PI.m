function selftest_PI()
%SELFTEST_PI Small mathematical and workflow checks; no experimental data.
% Run from MATLAB after addpath('matlab'). Requires no optional toolbox.
%% PCC and doubled-angle polarization
T=reshape(1:20,4,5); roi=true(size(T));
assert(abs(PI_pcc(T,T+10,roi)-1)<1e-12);
assert(isnan(PI_pcc(ones(4,5),T,roi)));
reference.s3=sin(T/8); reference.psi=T/7;
measured=reference; measured.psi=measured.psi+pi;
metric=PI_polarization_fidelity(measured,reference,roi);
assert(abs(metric.C_pol-1)<1e-12);
psi=T/7; E=cat(3,exp(1i*psi)/sqrt(2),exp(-1i*psi)/sqrt(2));
st=PI_stokes(E);
assert(max(abs(st.S1(:)-cos(2*psi(:))))<1e-12);
assert(max(abs(st.S2(:)-sin(2*psi(:))))<1e-12);
%% Connected DoF, interpolation and scan truncation
d=PI_DoF(0:4,[0.5 0.9 1 0.9 0.5],0.9,'sampled');
assert(d.width_m==2);
d=PI_DoF(0:4,[0.5 0.8 1 0.8 0.5],0.9,'linear');
assert(abs(d.width_m-1)<1e-12);
d=PI_DoF(0:2,[0.95 1 0.95],0.9,'sampled');
assert(isnan(d.width_m) && all(d.boundary_truncated));
%% Exact radial-edge bandwidths from the supplied manuscript values
p=PI_parameters('Fig4');
assert(abs(p.longitudinal_weight(0)-p.L_m)<1e-12);
assert(abs(p.longitudinal_weight(p.delta_kz_nominal/2))<1e-12);
assert(all(p.axial_window(p.zeta_window_m)==1));
for name={'Fig4','Fig5'}
    p=PI_parameters(name{1});
    for c=1:3
        v=p.rings{c}; lo=max(0,v(:,1)-v(:,2)/2); hi=v(:,1)+v(:,2)/2;
        lo(1)=0; k=2*pi/p.lambda_m(c);
        bw=(hi.^2-lo.^2)./(sqrt(k^2-lo.^2)+sqrt(k^2-hi.^2));
        assert(max(abs(bw-p.delta_kz_nominal))<0.02);
    end
end
%% Scalar iteration and paraxial scaling, using a toy optical grid
p=toy('Fig2',1); p.complex_iterations=2;
d=PI_sample_targets(p,[64 64],@target_scalar);
o=PI_workflows(d,p);
assert(abs(mean(o.eval.C_colour)-o.mean_fidelity)<1e-12);
W=o.models{1}.masks; S=o.spectra{1};
assert(max(abs(abs(S(W))-1))<1e-12 && all(S(~W)==0));
g1=o.models{1}; p.scale=1; g2=PI_prepare_grid([64 64],p,1);
assert(max(abs(g1.phase_rate(:)/g1.z_divisor-g2.phase_rate(:)))<1e-10);
%% Fixed-support RGB: individual-image objectives, then coherent placement
p=toy('Fig4',2); p.shift_xy_m=[-0.0007 0;0.0007 0];
d=PI_sample_targets(p,[64 64],@target_scalar);
o=PI_workflows(d,p);
assert(numel(o.parts)==2 && numel(o.eval.C_colour)==3);
for a=1:2
    assert(abs(mean(o.parts{a}.design_fidelity)-o.parts{a}.mean_fidelity)<1e-12);
end
payload=PI_device_interface(o);
assert(~payload.device_encoding_complete && numel(payload.spectra)==3);
%% Vector objective is the complete, coherently combined pattern
p=toy('Fig5',2); d=PI_sample_targets(p,[64 64],@target_vector);
o=PI_workflows(d,p);
assert(abs(mean(o.eval.C_colour)-o.mean_fidelity)<1e-12);
payload=PI_device_interface(o);
assert(size(payload.composite,3)==2 && ~payload.device_encoding_complete);
%% Monochromatic search varies only the width
p=toy('Fig2',1); p.search.enabled=true; p.search.max_trials=2;
p.search.min_mean=1; % Force a widening trial in this test only.
d=PI_sample_targets(p,[64 64],@target_scalar); o=PI_workflows(d,p);
assert(size(o.search_trials,1)==2);
assert(abs(o.search_trials(2,1)/o.search_trials(1,1)-1.05)<1e-12);
assert(o.cfg.rings{1}(1)==p.rings{1}(1));
fprintf('selftest_PI: all checks passed.\n');
end

function p=toy(name,A)
p=PI_parameters(name); p.seed=1; p.complex_iterations=0; p.max_iter=3;
p.z_opt_m=[0 0.15 0.30]; p.z_eval_m=p.z_opt_m;
p.region_ids=1:A; p.central_disk=false;
p.device_width_m=[]; p.fabrication_size=[];
p.p_eff_m=8e-6; p.p_device_m=p.p_eff_m/p.relay_magnification;
for c=1:numel(p.lambda_m)
    dk=2*pi*p.p_eff_m/(p.lambda_m(c)*p.f_m);
    p.rings{c}=[(8+(0:A-1)'*8)*dk,repmat(4*dk,A,1)];
end
end
function E=target_scalar(X,Y,id,c)
E=exp(-((X+0.0003*(id-1)).^2+Y.^2)/(2*(0.0005+0.00005*c)^2));
if id==2, E=E.*(X>0); else, E=E.*(X<=0); end
end
function E=target_vector(X,Y,id,c)
A=target_scalar(X,Y,id,c); psi=atan2(Y,X)/2; chi=0.2*sin(X/0.001);
E=cat(3,A.*cos(pi/4-chi).*exp(1i*psi), ...
    A.*sin(pi/4-chi).*exp(-1i*psi));
end
