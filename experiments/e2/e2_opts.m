function opt = e2_opts(opt)
%E2_OPTS  Declared thresholds shared by geo_v5 and every comparator's decision layer (frozen 2026-10-18).
%  blk        length of the blocks used to measure the local period (s)
%  amp_mask   samples with |z| below amp_mask*rms are excluded from logarithms (zeros)
%  abs_floor  absolute floor of the STABLE gate (relative rms deviation)
%  eps_indet  ellipticity at or above which the modulation type is declared indeterminate
%  psi_T/psi_N orientation thresholds (deg): >= psi_T phase type, <= psi_N amplitude type
%  f_res      displacement rotation rate above which the class is RESONANCE (Hz)
%  tau_ms     range of the symmetry spectrum (ms)
%  f_range    admissible block frequencies for a valid clock (Hz)
%  clock_tol  admissible relative dispersion of block periods
%  f_band     monitoring band (Hz): causal FIR low-pass applied before everything (v5.1); Inf disables it
%  rho_lock_min  voltage-locked current fraction below which synchronism is declared lost (v5.1)
if nargin < 1 || isempty(opt), opt = struct(); end
d = struct('blk', 0.25, 'amp_mask', 0.05, 'abs_floor', 0.015, 'eps_indet', 0.7, 'psi_T', 60, 'psi_N', 30, ...
           'f_res', 100, 'tau_ms', [25 120], 'f_range', [35 65], 'clock_tol', 0.05, 'f_band', 1500, 'rho_lock_min', 0.1);
fn = fieldnames(d);
for k = 1:numel(fn), if ~isfield(opt, fn{k}), opt.(fn{k}) = d.(fn{k}); end, end
end
