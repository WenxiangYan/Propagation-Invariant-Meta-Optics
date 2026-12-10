# Propagation-invariant hologram synthesis

Compact MATLAB implementations of the design procedures in Supplementary Notes 5–7. The package contains physical parameter presets, longitudinal-bandwidth constraints, multi-plane phase optimization, fidelity evaluation and device-encoding interfaces.

The supplied example uses a synthetic target. Experimental target images, measured source data and nanopillar response libraries are separate inputs; this package does not regenerate the published figures without them.

## Start

```matlab
addpath('matlab');
selftest_PI;             % Small mathematical/workflow checks
out = demo_PI;           % Synthetic example, deliberately small
```

For an actual design:

```matlab
cfg = PI_parameters('Fig4');  % Fig2, Fig3, Fig4 or Fig5
cfg.seed = 1;                 % Your recorded initialization
% Sample your target on the physical grids:
% data = PI_sample_targets(cfg,[Ny Nx],@my_target_function);
% Alternatively, supply prepared complex amplitudes in data.E{region,colour}
% and logical PCC masks in data.roi{colour}.
% cfg.shift_xy_m = ...;       % Fig4: eight physical [x y] image positions
% cfg.z_eval_m = ...;         % Independent evaluation scan, in metres
% out = PI_workflows(data,cfg);
% payload = PI_device_interface(out); % Ideal fields ready for a device hook
```

Scalar inputs are **amplitudes**, `sqrt(I_target)`. Vector inputs are complex Jones pairs, `cat(3,E_RCP,E_LCP)`. RGB columns are **R, G, B**. Rows follow `cfg.region_ids`: inner to outer, numbered 8→1 for Fig. 4 and 7→1 for Fig. 5. Keep the same diffuser for both components of a Jones pair. If regions need different PCC masks, supply `data.region_roi{region,colour}` for Fig. 3/4.

## Three design procedures

- **Note 5 / Figs. 2–3:** scalar synthesis, optionally initialized by a complex-amplitude stage. Set `cfg.complex_iterations` explicitly; its experimental stage length is not reported. The supplied final annuli are used by default. To explore the ±5% width adjustment, set `cfg.search.enabled=true` and a finite `cfg.search.max_trials`. The centre stays fixed. A passing mean PCC must exceed 0.90; resolved DoF is preferred when a sufficiently wide evaluation scan is supplied. This finite search does not claim a global optimum.
- **Note 6 / Fig. 4:** each image is optimized jointly across RGB with its fixed, wavelength-specific supports. Stop at mean colour PCC >0.95 or 200 evaluated iterations. Image-specific linear phase ramps are applied after optimization if their positions are supplied. All eight contributions combine coherently within a wavelength.
- **Note 7 / Fig. 5:** jointly update the two polarization components of every segment. The stopping score is the axial mean colour PCC of the **complete seven-segment field**, after coherent combination within each wavelength/polarization channel. Supports remain fixed. Stop at >0.95 or 200 evaluated iterations.

## Coordinates and sampling

All lengths are in metres and wavevectors in rad/m. Experimental `z` starts at the Fourier lens; propagation uses `zeta=z-f`. `cfg.axial_window` and `cfg.longitudinal_weight` expose the rectangular window and its sinc Fourier partner. This pair gives the nominal width `4*pi/L`; discrete masks use the reported radial parameters. The sinc weighting is not applied a second time on top of the rectangular-mask approximation.

The physical Fourier spacing is `2*pi*p_eff/(lambda*f)`. The target array sets the FFT dimensions. The 2500×2500 fabrication array is a separate quantity: **do not divide it by the scale factor to obtain an FFT size**. Select a grid that contains the complete radial supports and resolves the target. The code checks support coverage and the stated device aperture.

Reduced coordinates satisfy `x_phys=s*x_num` and `zeta_phys=s^2*zeta_num`. The default paraxial propagator uses this relation consistently, with a common carrier phase removed. The optional `exact` propagator uses the physical wavevectors and physical offsets directly. A smaller numerical array must still resolve the supports; changing `s` alone does not reduce the memory of an unchanged array.

Physical-coordinate target sampling automatically handles RGB size matching. Alternatively, externally prepared arrays may use the stated `lambda_G/lambda_c` rescaling. Apply one route only. Rounded adjacent radial boundaries differing by at most 2 rad/m are reconciled at their midpoint, with half-open masks; effective edges are returned in `out.models{c}.edges`. Printed source values remain unchanged.

## Metrics and device interfaces

PCC is measured **before** target-amplitude replacement. DoF uses the connected interval containing the maximum and above 90% of that maximum. If a scan ends inside this interval, the function reports the observed span and flags unresolved boundaries; it does not report that span as a resolved DoF. Linear endpoint interpolation is optional and is explicitly labelled an estimate.

`PI_polarization_fidelity` uses the mean PCC of `cos(2*psi)` and `sin(2*psi)` for azimuth, then averages this score with the `s3` PCC. It does not fit a global angle. Undefined or constant observables return NaN. Registration, valid-pixel masks and RGB polarization-map aggregation must follow the actual measurement processing; the optional `cfg.polarization_evaluator(fields,models,z)` provides this interface. Native RGB arrays cannot be averaged pixelwise before registration to a common physical grid.

`PI_device_interface` prepares SLM phase/support maps, RGB channel spectra, or the two grating-corrected composite vector kinoforms. Hooks `slm`, `supercell` and `nanopillar` connect these fields to measured device responses and layout generation. A binary annular amplitude support is an **effective filtered spectrum**, not an amplitude mask automatically produced by a phase-only device. Input RGB power ratios and device efficiencies are not inferred from PCC.

## Files and verification

See [the concise parameter tables](docs/Experimental_Configurations.md) and [the Chinese code guide](Algorithmic_Procedures_Guide_CN.md).

No additional MATLAB toolbox is used. `selftest_PI.m` is supplied for execution in MATLAB. MATLAB/Octave was unavailable in the preparation environment, so native execution has **not** been verified there. Independent numerical checks covered the spectral bandwidths, coordinate scaling, Stokes conventions and fidelity formulas; they are not experimental validation.
