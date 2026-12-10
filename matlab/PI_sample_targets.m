function data = PI_sample_targets(cfg,array_size,target_function)
%PI_SAMPLE_TARGETS Sample prescribed complex fields in PHYSICAL coordinates.
% target_function(X_m,Y_m,region_id,colour_index) returns a complex amplitude
% map, or cat(3,E_RCP,E_LCP). For scalar intensities return sqrt(I_target).
% The physical-coordinate route automatically accounts for native RGB grid
% spacings. Do not additionally apply lambda_G/lambda_c rescaling to it.
% Already prepared/rescaled arrays may instead be assigned to data.E{a,c}.
assert(isa(target_function,'function_handle'));
A=numel(cfg.region_ids); C=numel(cfg.lambda_m);
data.E=cell(A,C); data.roi=cell(1,C);
for c=1:C
    g=PI_prepare_grid(array_size,cfg,c);
    [X,Y]=meshgrid(g.x_phys,g.y_phys);
    for a=1:A
        E=target_function(X,Y,cfg.region_ids(a),c);
        assert(isequal([size(E,1) size(E,2)],array_size) && ...
            size(E,3)==cfg.n_components && all(isfinite(E(:))));
        data.E{a,c}=double(E);
    end
    data.roi{c}=true(array_size); % Replace with the declared PCC region if needed.
end
end
