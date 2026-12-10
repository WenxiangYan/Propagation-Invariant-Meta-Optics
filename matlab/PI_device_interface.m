function payload = PI_device_interface(out,hooks)
%PI_DEVICE_INTERFACE Connect ideal spectra to the actual modulation hardware.
% Optional hooks, each accepting and returning this payload struct:
%   hooks.slm       : carrier, active aperture and measured SLM phase response
%   hooks.supercell : complex-amplitude encoding of the TWO vector kinoforms
%   hooks.nanopillar: actual response-library matching and family interleaving
% No response library, fabrication layout or experimental efficiency is invented.
if nargin<2, hooks=struct; end
assert(out.layout_complete,'Set the Fig. 4 image shifts before device assembly.');
cfg=out.cfg; C=numel(cfg.lambda_m); A=size(out.spectra,1);
payload.cfg=cfg; payload.spectra=cell(1,C);
payload.models=out.models; payload.representation='ideal effective device fields';
for c=1:C
    assert(isequal(out.models{c}.device_x_m,out.models{1}.device_x_m) && ...
        isequal(out.models{c}.device_y_m,out.models{1}.device_y_m), ...
        'Register spectra on the same device-coordinate grid before encoding.');
    S=complex(zeros(size(out.spectra{1,c})));
    for a=1:A, S=S+out.spectra{a,c}; end
    payload.spectra{c}=S;
end
payload.device_encoding_complete=false;
switch cfg.case_name
    case {'Fig2','Fig3'}
        payload.phase=angle(payload.spectra{1});
        payload.support=abs(payload.spectra{1})>0;
        payload.next_step='Apply calibrated SLM encoding and the experimental spatial filter.';
        if isfield(hooks,'slm')
            payload=hooks.slm(payload); payload.device_encoding_complete=true;
        end
    case 'Fig4'
        payload.channel_paths={'RCP->LCP','LCP->RCP','RCP->RCP'};
        payload.next_step='Match the channel responses and interleave the nanopillar families.';
        if isfield(hooks,'nanopillar')
            payload=hooks.nanopillar(payload); payload.device_encoding_complete=true;
        end
    case 'Fig5'
        assert(cfg.grating_period_m>0);
        payload.composite=complex(zeros(size(payload.spectra{1})));
        for c=1:C
            X=repmat(out.models{c}.device_x_m,size(payload.spectra{c},1),1);
            ramp=exp(1i*(2*pi/cfg.lambda_m(c))*X* ...
                (cfg.lambda_m(2)-cfg.lambda_m(c))/cfg.grating_period_m);
            payload.composite=payload.composite+bsxfun(@times,payload.spectra{c},ramp);
        end
        payload.output_components={'RCP','LCP'};
        payload.conversion_paths={'LCP->RCP','RCP->LCP'};
        payload.next_step='Supercell-encode both complex maps, then match the Jones-response library.';
        % Preserve the amplitude ratio of the two maps with ONE shared scale.
        payload.composite_normalizer=max(abs(payload.composite(:)));
        assert(payload.composite_normalizer>0,'The combined kinoforms are zero.');
        payload.composite=payload.composite./payload.composite_normalizer;
        if isfield(hooks,'supercell')
            payload=hooks.supercell(payload);
            if isfield(hooks,'nanopillar')
                payload=hooks.nanopillar(payload); payload.device_encoding_complete=true;
            end
        end
end
end
