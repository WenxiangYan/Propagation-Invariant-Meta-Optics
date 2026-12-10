function out = demo_PI()
%DEMO_PI Small synthetic demonstration; NOT the Fig. 2 experimental target.
% This toy grid/support keeps the example quick. Paper presets remain in
% PI_parameters; actual target files and device response libraries are separate.
cfg=PI_parameters('Fig2');
cfg.seed=7; cfg.complex_iterations=5; cfg.max_iter=12;
cfg.p_eff_m=8e-6; cfg.p_device_m=16e-6; % Toy optical sampling.
cfg.rings={[1.8e4 1.2e4]};
cfg.z_opt_m=[0 0.35 0.70]; cfg.z_eval_m=0:0.05:1;
target=@(X,Y,id,c) sqrt(exp(-((X+0.0008).^2+Y.^2)/(0.00045^2)) ...
    +0.65*exp(-((X-0.0008).^2+(Y-0.0005).^2)/(0.00035^2))); %#ok<NASGU>
data=PI_sample_targets(cfg,[96 96],target);
out=PI_workflows(data,cfg);
fprintf('Synthetic example: final mean design-plane PCC = %.4f\n',out.mean_fidelity);
fprintf('DoF status: %s\n',out.eval.DoF_colour.status);
figure;
subplot(1,2,1); imagesc(data.E{1}.^2); axis image; title('Synthetic target');
subplot(1,2,2); plot(out.eval.z_m,out.eval.C_colour,'o-');
xlabel('z from Fourier lens (m)'); ylabel('Intensity PCC'); grid on;
end
