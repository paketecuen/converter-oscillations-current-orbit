function check_e8_rhop()
% Why does the per-phase power vector flag LOSS (rho_p < 0.1) on the desynchronized steady states that every other
% reading calls RESONANCE? Compare, window by window: the current's locked fraction (paper), the voltage clock validity,
% the voltage's own distortion, and the coherence of the plane part of p at twice the voltage clock and at nominal 100 Hz.
here = fileparts(mfilename('fullpath')); addpath(here); opt = e2_opts(); fs = 1e4; Cab = sqrt(2/3)*[1 -1/2 -1/2; 0 sqrt(3)/2 -sqrt(3)/2];
wd = fullfile(getenv('HOME'), 'Documents', 'MATLAB', 'vsc_lib_work');
list = {'cont_wn200', 6.0, 'LOSS(desync steady state)'; 'wV_0400', 2.0, 'LOSS(desync steady state)'; 'e4x_Qmode_wP_200', 2.0, 'LOSS(limiter)'; 'e4x_wV_0300', 1.0, 'MOD (growing)'; 'showcase30', 10.0, 'MOD (PLL torus)'; 'cont_wn360', 6.0, 'STABLE'};
fprintf('%-18s %-26s | %-8s %-7s | %-38s %6s | %6s %6s %6s %6s %6s | %s\n', 'record', 'truth', 'rho_lock', 'def_u/i', 'voltage clock', 'Tv dsp', 'rho_p', 'coh100', 'frac_i1', 'frac_u1', 'slips', 'pvec class');
for k = 1:size(list, 1)
  S = load(fullfile(wd, ['e3c_' list{k, 1} '.mat'])); t = S.t(:); IG = S.IG; VM = S.VM; ab = (Cab*IG.').'; z = ab(:, 1) + 1i*ab(:, 2); abv = (Cab*VM.').'; w = abv(:, 1) + 1i*abv(:, 2);
  m = t >= list{k, 2} & t < list{k, 2} + 1.5; zz = z(m); ww = w(m); tt = t(m);
  c = geo_v5(zz, ww, tt, opt); p = geo_pvec(zz, ww, tt, opt);
  [Tv, Tb, validv, reason] = e2_localperiod(ww, tt, opt.blk, opt.f_range, opt.clock_tol);
  % plane part of p and its coherence at nominal 100 Hz (no clock)
  P3 = (Cab.'*[real(zz) imag(zz)].').' .* (Cab.'*[real(ww) imag(ww)].').'; zK = (Cab*P3.').'; zK = zK(:, 1) + 1i*zK(:, 2);
  coh100 = abs(mean(zK.*exp(1i*2*pi*100*tt)))/rms(abs(zK));
  frac_i1 = abs(mean(zz.*exp(-1i*2*pi*50*tt)))/rms(abs(zz)); frac_u1 = abs(mean(ww.*exp(-1i*2*pi*50*tt)))/rms(abs(ww));
  fprintf('%-18s %-26s | %8.3f %7.2f | %-38s %6.3f | %6.3f %6.3f %6.3f %6.3f %6d | %s\n', list{k, 1}, list{k, 3}, c.rho_lock, p.defect_u/max(p.defect_i, eps), sprintf('%s valid=%d', reason, validv), max(abs(Tb - median(Tb)))/median(Tb), p.rho_p, coh100, frac_i1, frac_u1, p.slips, p.class);
end
end
