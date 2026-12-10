function g = PI_prepare_grid(array_size, cfg, c)
%PI_PREPARE_GRID Physical Fourier grid, reduced coordinates and fixed masks.
% The DFT size comes from the target array, NOT fabrication_size/scale.
% x_phys = scale*x_num; zeta_phys = scale^2*zeta_num.
Ny = array_size(1); Nx = array_size(2);
assert(all([Ny Nx] >= 2) && all([Ny Nx] == floor([Ny Nx])));
assert(cfg.scale > 0 && cfg.f_m > 0 && cfg.p_eff_m > 0);
lambda = cfg.lambda_m(c); k = 2*pi/lambda;
dk = 2*pi*cfg.p_eff_m/(lambda*cfg.f_m);
ix = -floor(Nx/2):ceil(Nx/2)-1;
iy = -floor(Ny/2):ceil(Ny/2)-1;
g.kx_phys = ix*dk; g.ky_phys = iy*dk;
[g.KX,g.KY] = meshgrid(g.kx_phys,g.ky_phys);
KR = hypot(g.KX,g.KY);
g.dx_phys = 2*pi/(Nx*dk); g.dy_phys = 2*pi/(Ny*dk);
g.x_phys = ix*g.dx_phys; g.y_phys = iy*g.dy_phys;
g.x_num = g.x_phys/cfg.scale; g.y_num = g.y_phys/cfg.scale;
g.dk_phys = dk; g.dk_num = cfg.scale*dk;
g.k = k; g.f_m = cfg.f_m; g.scale = cfg.scale;
g.device_x_m = ix*cfg.p_device_m;
g.device_y_m = iy*cfg.p_device_m;
g.propagation = cfg.propagation;
switch cfg.propagation
    case 'paraxial'
        % kz-k, with the common carrier removed; similarity is exact here.
        g.phase_rate = -(cfg.scale*KR).^2/(2*k);
        g.z_divisor = cfg.scale^2;
    case 'exact'
        % Exact physical angular-spectrum propagation; no scaled-k substitution.
        assert(all(KR(:) < k), 'Exact grid includes nonpropagating samples.');
        g.phase_rate = -KR.^2./(k+sqrt(k^2-KR.^2));
        g.z_divisor = 1;
    otherwise
        error('propagation must be paraxial or exact.');
end
pairs = cfg.rings{c};
assert(size(pairs,2)==2 && all(pairs(:,1)>=0) && all(pairs(:,2)>0));
edges = [max(0,pairs(:,1)-pairs(:,2)/2),pairs(:,1)+pairs(:,2)/2];
if cfg.central_disk, edges(1,1)=0; end
% Adjacent printed bounds can differ by <2 rad/m through rounding. Use
% their midpoint and half-open intervals, recording the effective boundaries.
for a=2:size(edges,1)
    gap=edges(a,1)-edges(a-1,2);
    if abs(gap)<=2
        boundary=(edges(a,1)+edges(a-1,2))/2;
        edges(a,1)=boundary; edges(a-1,2)=boundary;
    else
        assert(gap>0,'Annular supports overlap beyond rounding precision.');
    end
end
if isfield(cfg,'mask_edges') && ~isempty(cfg.mask_edges)
    edges=cfg.mask_edges{c}; % Keep the same rounded interfaces in per-image calls.
end
limit=min([max(g.kx_phys),-min(g.kx_phys), ...
    max(g.ky_phys),-min(g.ky_phys),k]);
assert(max(edges(:,2))<=limit, ...
    'FFT grid is too small for the full supports; increase array dimensions.');
if ~isempty(cfg.device_width_m)
    radius=edges(:,2)*lambda*cfg.f_m/(2*pi*cfg.relay_magnification);
    assert(all(radius<=cfg.device_width_m/2),'Support exceeds device aperture.');
end
if ~isempty(cfg.illumination_radius_m)
    radius=edges(:,2)*lambda*cfg.f_m/(2*pi*cfg.relay_magnification);
    assert(all(radius<=cfg.illumination_radius_m),'Support exceeds illumination.');
end
g.masks=false(Ny,Nx,size(edges,1));
for a=1:size(edges,1)
    g.masks(:,:,a)=KR>=edges(a,1) & KR<edges(a,2);
    assert(any(any(g.masks(:,:,a))),'A support has no sampled pixels.');
end
g.raw_pairs=pairs; g.edges=edges;
g.delta_kz=(edges(:,2).^2-edges(:,1).^2)./ ...
    (sqrt(k^2-edges(:,1).^2)+sqrt(k^2-edges(:,2).^2));
end
