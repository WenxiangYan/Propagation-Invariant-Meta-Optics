function f = PI_polarization_fidelity(measured,target,roi_s3,roi_psi)
%PI_POLARIZATION_FIDELITY PCC framework with a pi-periodic azimuth.
% Inputs are registered maps with fields s3 and psi (radians).
% ROIs must be declared consistently; exclude undefined azimuth / dark pixels.
% No fitted global angle or per-plane alignment is applied.
if nargin<4, roi_psi=roi_s3; end
f.C_s3=PI_pcc(measured.s3,target.s3,roi_s3);
f.C_cos=PI_pcc(cos(2*measured.psi),cos(2*target.psi),roi_psi);
f.C_sin=PI_pcc(sin(2*measured.psi),sin(2*target.psi),roi_psi);
f.C_psi=(f.C_cos+f.C_sin)/2;
f.C_pol=(f.C_s3+f.C_psi)/2;
% Constant maps have undefined PCC (NaN), not automatic perfect fidelity.
% RGB weighting/registration precedes this function and is not inferred here.
end
