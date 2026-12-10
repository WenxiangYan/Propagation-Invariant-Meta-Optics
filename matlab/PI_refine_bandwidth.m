function out = PI_refine_bandwidth(data,cfg)
%PI_REFINE_BANDWIDTH Note 5 only: change width by 5%, keeping centre fixed.
% The printed final supports are used directly unless search.enabled is true.
% A finite search budget is an implementation input, not a manuscript value.
assert(size(data.E,1)==1 && size(data.E,2)==1);
if ~cfg.search.enabled, out=PI_multiplane_GS(data,cfg); return; end
assert(~isempty(cfg.search.max_trials) && cfg.search.max_trials>=1 && ...
    cfg.search.max_trials==floor(cfg.search.max_trials), ...
    'Supply a finite cfg.search.max_trials.');
assert(~strcmp(cfg.case_name,'Fig4') && ~strcmp(cfg.case_name,'Fig5'), ...
    'Notes 6 and 7 use fixed supports.');
shape=[size(data.E{1},1) size(data.E{1},2)];
g=PI_prepare_grid(shape,cfg,1); centre=cfg.rings{1}(1);
limit=min([max(g.kx_phys),max(g.ky_phys),g.k]);
if ~isempty(cfg.illumination_radius_m)
    limit=min(limit,2*pi*cfg.relay_magnification*cfg.illumination_radius_m/ ...
        (cfg.lambda_m*cfg.f_m));
end
max_width=2*min(centre,limit-centre);
if isfield(cfg.search,'max_width'), max_width=min(max_width,cfg.search.max_width); end
width=cfg.rings{1}(2); found=false; best=[]; best_mean=[];
trials=zeros(0,4); status='trial budget reached';
for t=1:cfg.search.max_trials
    candidate=cfg; candidate.rings{1}(2)=width;
    current=PI_multiplane_GS(data,candidate);
    d=NaN;
    if ~isempty(current.eval), d=current.eval.DoF_colour.width_m; end
    trials(end+1,:)=[width,current.mean_fidelity,max(current.design_fidelity),d]; %#ok<AGROW>
    if isempty(best_mean) || current.mean_fidelity>best_mean.mean_fidelity
        best_mean=current;
    end
    if current.mean_fidelity>cfg.search.min_mean
        if isempty(best) || prefer(current,best), best=current; end
        found=true;
        width=width*(1-cfg.search.step);
    elseif found
        status='narrower candidate failed the mean-PCC criterion'; break;
    else
        width=width*(1+cfg.search.step);
    end
    if width>max_width
        status='available support reached'; break;
    end
end
if isempty(best), out=best_mean; else, out=best; end
out.search_trials=trials; % width, mean PCC, design-plane peak PCC, resolved DoF
out.search_criterion_met=found;
out.search_status=status;
out.search_selection='resolved DoF when available; otherwise narrower passing width';
end

function yes=prefer(a,b)
da=NaN; db=NaN;
if ~isempty(a.eval), da=a.eval.DoF_colour.width_m; end
if ~isempty(b.eval), db=b.eval.DoF_colour.width_m; end
if isfinite(da) && isfinite(db)
    yes=da>db || (da==db && a.cfg.rings{1}(2)<b.cfg.rings{1}(2));
elseif isfinite(da)
    yes=true;
elseif isfinite(db)
    yes=false;
else
    yes=a.cfg.rings{1}(2)<b.cfg.rings{1}(2);
end
end
