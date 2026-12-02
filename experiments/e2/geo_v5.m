function c = geo_v5(z, w, t, opt)
%GEO_V5  Frozen geometric pipeline (E1, 2026-10-18): causal cycle-to-cycle rotor of the Clarke vector.
%  c = geo_v5(z, w, t, opt)
%    z : complex Clarke current (power-invariant), N x 1
%    w : complex Clarke voltage, N x 1, or [] (current-only mode)
%    t : uniform time vector, N x 1
%    opt : options (see e2_opts); every threshold is declared there and frozen with the file hash.
%  Nothing is filtered to a fundamental-band reconstruction. The only clock is the local period measured
%  from the winding of the raw angle in blocks of opt.blk seconds (with a validity flag).
%  Constructs:
%    previous-cycle rotor   S(t) = z(t) z(t-T)^-1,  log S = ln(rho ratio) [N] + I*(phase advance) [T]
%    cyclic difference      D(t) = z(t) - z(t-T)    (exact null on T-periodic content)
%    exact polar chord      N^2 = (|a|-|b|)^2, T^2 = 2(|a||b| - Re a conj(b)),  finite at zeros
%    loop ellipse           polarization P, orientation psi (0 = amplitude, 90 = phase), ellipticity eps
%    displacement rate      fD = energy-median frequency of D in the moving tangent frame
%    symmetry spectrum      r(tau), theta*(tau) over opt.tau_ms (multiples of T excluded)
%    two-stage probe        symmetry spectrum of D (only when the class is a modulation)
%    v-i spinor             conj(w) z, slip count, voltage-referenced rotor branch
%  Decision rule (declared): see c.rule. Latency reported as window length + T + FIR group delay.
%  v5.1 (2026-10-18, after E5 on switched plants, before any held-out run): (1) declared MONITORING BAND: a causal
%  linear-phase FIR low-pass at opt.f_band (Hamming, order ~8 fs/f_band) is applied to z and w before everything else;
%  its group delay is removed by shifting and added to the latency (the FIR warm-up is discarded). A linear time-invariant filter commutes with the
%  T-shift, so the exact cancellation of T-periodic content is untouched; what it removes is non-periodic switching ripple
%  (asynchronous PWM at 2 kHz read 1.5 % defect at 10 kS/s with a 4.5 kHz anti-alias). (2) a slip of the v-i angle counts
%  as loss of synchronism only when the displacement rotation rate is below f_res: a resonance whose current exceeds the
%  fundamental winds the v-i angle at kHz rate and is a resonance, not a loss of synchronism (GFM_CC detailed N5k/N8k).
%  (3) the displacement rotation rate fD is measured in the clock frame (D demodulated by the integrated local frequency),
%  not in the tangent frame, which is nonlinear and demodulates a large resonance to DC.
opt = e2_opts(opt);
z = z(:); t = t(:); if nargin < 2, w = []; end; if ~isempty(w), w = w(:); end
dt = median(diff(t));
c = struct('version', 'geo_v5.1 (2026-10-18: monitoring band 1.5 kHz, slips of the mean-power angle, fD in the clock frame)', ...
  'rule', 'slips(mean-power angle)>=1 or rho_lock<rho_lock_min -> LOSS-OF-SYNC; clock invalid -> INVALID-CLOCK; defect<=max(3*floor,abs_floor) -> STABLE; fD>f_res -> RESONANCE; eps>=eps_indet -> MOD-INDET; psi>=psi_T -> MOD-T; psi<=psi_N -> MOD-N; else MOD-MIXED');
c.opt = opt;
% --- v5.1: declared monitoring band (causal FIR, group delay removed and counted) ---
c.sigma_raw = e2_topdecile_sigma(z, dt);                % white-noise level of the sampled band, from the unfiltered record
c.fir_delay = 0; c.band_fraction = 1;
if isfinite(opt.f_band) && opt.f_band < 0.5/dt
  N = 2*round(6/(opt.f_band*dt)); N = max(N, 10); b = fir1(N, opt.f_band*2*dt); gd = N/2;   % Hamming FIR, transition ~3.3 fs/N
  % causal FIR; the output is re-aligned by the group delay and the warm-up (first N outputs) is discarded, so the record
  % shrinks by N samples (gd at each end) and no transient enters the rotor
  zf = filter(b, 1, z); z = zf(N+1:end); t = t(gd+1:end-gd);
  if ~isempty(w), wf = filter(b, 1, w); w = wf(N+1:end); end
  c.fir_delay = gd*dt; c.band_fraction = opt.f_band/(0.5/dt);
end
keep = true(size(z));
rz = rms(abs(z));
% --- clock: local period from the winding of the raw angle ---
[Tloc, Tb, valid, reason] = e2_localperiod(z, t, opt.blk, opt.f_range, opt.clock_tol);
c.T = median(Tloc); c.Tblocks = Tb(:).'; c.clock_valid = valid; c.clock_reason = reason;
% --- causal rotor and difference ---
zp = interp1(t, z, t - Tloc, 'spline', NaN); zp(~keep) = NaN;
okc = ~isnan(zp) & keep;
ok = okc & abs(z) > opt.amp_mask*rz & abs(zp) > opt.amp_mask*rz;
c.frac_masked = 1 - nnz(ok)/max(nnz(okc), 1);
S = z./zp; lnR = log(abs(S)); dph = angle(S); lnR(~ok) = NaN; dph(~ok) = NaN;
[c.P, c.psi, c.eps] = e2_polar2(lnR, dph);
a = z(okc); b = zp(okc);
EN = (abs(a) - abs(b)).^2; ET = max(0, 2*(abs(a).*abs(b) - real(a.*conj(b))));
c.P_chord = (mean(ET) - mean(EN))/(mean(ET) + mean(EN) + eps);
c.psi_chord = atand(sqrt(mean(ET)/max(mean(EN), eps)));
D = z - zp; c.defect = rms(abs(D(okc)))/rz;
% --- noise floor: top decile of the sampled band ---
c.sigma = c.sigma_raw*sqrt(c.band_fraction); c.floor = c.sigma*sqrt(2)/rz;   % noise inside the monitoring band
% --- displacement rotation rate in the CLOCK frame (v5.1): D demodulated by the integrated local frequency. The earlier
% tangent-frame version (D times the conjugate unit tangent) is nonlinear: when a resonance current is comparable to the
% fundamental the tangent itself rotates at the resonance frequency and demodulates it to DC (N5k read as modulation).
phi = 2*pi*cumtrapz(t, 1./Tloc);
dd = D.*exp(-1i*phi); m = okc; dd = dd(m); dd = dd - mean(dd); c.fD = e2_medfreq(dd, dt);
% --- symmetry spectrum ---
rr = e2_retspec(z, t, opt.tau_ms); mask = true(size(rr.taus));
for k = 1:6, mask = mask & abs(rr.taus - k*c.T) > 0.1*c.T; end
rm = rr.r; rm(~mask) = Inf; [c.r, i] = min(rm); c.tau = 1e3*rr.taus(i); c.th = rr.th(i); c.rmax = max(rr.r);
% --- v-i branch ---
c.slips = 0; c.drift = NaN; c.Pvi = NaN; c.psivi = NaN; c.epsvi = NaN; c.defvi = NaN; c.floorvi = NaN; c.fDvi = NaN; c.classvi = 'n/a';
if ~isempty(w)
  rw = rms(abs(w)); Svi = conj(w).*z;
  okv = abs(w) > opt.amp_mask*rw & abs(z) > opt.amp_mask*rz;
  [Tv, ~, validv] = e2_localperiod(w, t, opt.blk, opt.f_range, opt.clock_tol);
  % v5.1: slips are counted on the angle of the ONE-PERIOD MEAN of the complex power conj(w) z (the standard averaged
  % P + jQ over the measured voltage period), not on the instantaneous v-i angle: in a loss of synchronism the mean power
  % rotates through the quadrants; in a resonance whose current exceeds the fundamental the instantaneous angle winds at
  % kHz rate while the mean power stays put (GFM_CC detailed N5k/N8k).
  Ic = cumtrapz(t, Svi); Sbar = (Ic - interp1(t, Ic, t - Tv, 'linear', NaN))./Tv; okb = ~isnan(Sbar) & abs(Sbar) > opt.amp_mask^2*rw*rz;
  if nnz(okb) > 10, ps = unwrap(angle(Sbar(okb))); cf = polyfit(t(okb) - t(1), ps, 1); c.drift = cf(1)/(2*pi); c.slips = round(abs(ps(end) - ps(1))/(2*pi)); else, c.drift = NaN; c.slips = 0; end
  psi_inst = unwrap(angle(Svi(okv))); c.slips_inst = round(abs(psi_inst(end) - psi_inst(1))/(2*pi));
  % v5.1: voltage-locked current fraction. Synchronism means a current component locked to the voltage clock exists:
  % rho_lock = |mean(z e^{-i phi_v})| / rms(z). A catastrophic loss of synchronism (current running at several times the
  % grid frequency) has no locked component (rho -> 0) while the mean power angle no longer winds coherently; a resonance
  % whose current exceeds the fundamental keeps its locked fundamental (rho ~ 1/|I|). Declared threshold opt.rho_lock_min.
  phi_v = 2*pi*cumtrapz(t, 1./Tv); c.rho_lock = abs(mean(z.*exp(-1i*phi_v)))/rz;
  c.lost = c.slips >= 1 || c.rho_lock < opt.rho_lock_min;
  Sp = interp1(t, Svi, t - Tv, 'spline', NaN); okk = ~isnan(Sp) & okv & abs(Sp) > opt.amp_mask^2*rw*rz;
  Q = Svi./Sp; lnM = log(abs(Q)); dps = angle(Q); lnM(~okk) = NaN; dps(~okk) = NaN;
  [c.Pvi, c.psivi, c.epsvi] = e2_polar2(lnM, dps);
  Dv = Svi(okk) - Sp(okk); rS = rms(abs(Svi(okv))); c.defvi = rms(abs(Dv))/rS;
  c.floorvi = e2_topdecile_sigma(Svi, dt)*sqrt(c.band_fraction)*sqrt(2)/rS; c.fDvi = e2_medfreq(Dv - mean(Dv), dt);   % v-i spinor is already frame-free (angle difference); no demodulation
  c.classvi = e2_decide(double(c.lost), c.defvi, c.floorvi, c.fDvi, c.psivi, c.epsvi, validv, opt);
end
if ~isfield(c, 'lost'), c.lost = false; c.rho_lock = NaN; end
c.class = e2_decide(double(c.lost), c.defect, c.floor, c.fD, c.psi, c.eps, valid, opt);
% --- two-stage probe (symmetry spectrum of D) ---
c.tau2 = NaN; c.th2 = NaN; c.r2 = NaN;
if startsWith(c.class, 'MOD')
  Dz = D; Dz(~okc) = 0; rr2 = e2_retspec(Dz, t, opt.tau_ms); rm2 = rr2.r; rm2(~mask) = Inf;
  [c.r2, i2] = min(rm2); c.tau2 = 1e3*rr2.taus(i2); c.th2 = rr2.th(i2);
end
c.latency = (t(end) - t(1)) + c.T + c.fir_delay;
end
