function maps = PI_stokes(input)
%PI_STOKES Wavelength-resolved Stokes maps, in the stated manuscript convention.
% Numeric input: complex cat(3,E_RCP,E_LCP).
% Struct input: four registered exposures I0, I90, I45, IQWP45 (Eq. S10).
if isstruct(input)
    S0=input.I0+input.I90; S1=input.I0-input.I90;
    S2=2*input.I45-S0; S3=S0-2*input.IQWP45;
else
    assert(size(input,3)==2,'Jones component order is [RCP,LCP].');
    R=input(:,:,1); L=input(:,:,2); cross=R.*conj(L);
    S0=abs(R).^2+abs(L).^2; S1=2*real(cross);
    S2=2*imag(cross); S3=abs(R).^2-abs(L).^2;
end
maps.S0=S0; maps.S1=S1; maps.S2=S2; maps.S3=S3;
maps.s3=nan(size(S0)); maps.psi=nan(size(S0));
valid=isfinite(S0) & S0>0;
maps.s3(valid)=S3(valid)./S0(valid);
linear=valid & hypot(S1,S2)>0;
maps.psi(linear)=0.5*atan2(S2(linear),S1(linear));
% Noise/intensity thresholds belong to the declared measurement ROI, not here.
end
