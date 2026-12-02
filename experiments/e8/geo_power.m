function c = geo_power(z, w, t, opt, mode)
%GEO_POWER  E8 (2026-10-18): the current vector read in the frame of the voltage (PowerFree reading), with the SAME
%  instrument as the current orbit and built only from the frozen helpers of geo_v5.1 (none of them modified).
%  PowerFree decomposes the current on the voltage, i = i_par + i_perp, with the active current i_par = (i.u) u^-1
%  (projection) and the non-active current i_perp = (i ^ u) u^-1 (rejection); the only power that exists is the scalar
%  p(t) = u.i. The orbit read here is the current vector written in the frame of the unit voltage vector u_hat, i.e. the
%  pair of signed coefficients (i.u_hat, coefficient of i ^ u_hat): a vector orbit in current units with no fundamental
%  turn (stable = fixed point; harmonics = T-periodic loops that the one-period chord cancels; modulation = segment or
%  arc; resonance = loop about the operating point at f_r - f_1; loss of synchronism = winding about the origin).
%  Complex shorthand for the plane (K <-> j): z = i1 + j i2, w = u1 + j u2, so conj(w) z / |w| has real part i.u_hat and
%  imaginary part the coefficient of i ^ u_hat. Two scaled variants are kept for the sensitivity to |u|: the product
%  u i = conj(w) z (mode 'M', the geometric power, whose scalar part is p) and the quotient u^-1 i = conj(w) z / |w|^2
%  (mode 'Y'). mode: 'V' (default) current in the voltage frame; 'M' product; 'Y' quotient.
%  Instrument: declared monitoring band (causal FIR, group delay removed, warm-up discarded), block-wise clock measured on
%  the PCC VOLTAGE (carrier fallback), one-period chord and turn spinor of the orbit, covariance ellipse of (ln length
%  ratio, angle advance), displacement rate of the chord without demodulation (the orbit is frame-free), and the shared
%  decision layer e2_decide with the declared thresholds. The clock of the current is never used here.
%  Frame-freeness: a rotation common to u and i (frequency offset, ramp, phase jump) leaves the orbit unchanged; the clock
%  only serves the cancellation of T-periodic content (harmonics of u and i produce T-periodic loops).
%  Loss of synchronism is intrinsic to this orbit: the one-period mean of the orbit winds about the origin (slips >= 1),
%  or the coherence |mean| / mean|.| drops below opt.rho_lock_min (no component of the current locked to the voltage; in
%  mode 'V' this is the locked fraction of the paper read in the voltage frame).
%  Outputs mirror geo_v5 (class, defect, floor, P, psi, eps, fD, slips, lost, T, clock_valid, latency) plus
%    psi_an, eps_an, na_over_a  orientation of the chord cloud in the (active, non-active) frame (0 = the active component
%                              oscillates, 90 = the non-active component oscillates) and the rms ratio non-active/active
%    rho                       coherence |mean m| / mean |m| of the orbit
%    P_u, psi_u, eps_u, defect_u   the voltage's own one-period reading with the same clock (how modulated u is)
%    P_i, psi_i, eps_i, defect_i   the current's own one-period reading with the same (voltage) clock
%    ident_err                 relative error of the composition identity with the same clock:
%                              S_V = conj(S_u) S_i / |S_u|, S_M = conj(S_u) S_i, S_Y = S_i / S_u
%    tau2, th2, r2             symmetry spectrum of the chord (modulation period), as the two-stage probe of geo_v5
if nargin < 5 || isempty(mode), mode = 'V'; end
opt = e2_opts(opt); z = z(:); w = w(:); t = t(:); dt = median(diff(t));
c = struct('version', 'geo_power E8 (2026-10-18): the instrument of geo_v5.1 applied to the current in the voltage frame (PowerFree), voltage clock', 'mode', upper(mode), 'opt', opt);
mraw = orbit(z, w, mode, opt);
c.sigma_raw = e2_topdecile_sigma(mraw, dt);                       % white-noise level of the sampled band of the orbit itself
c.fir_delay = 0; c.band_fraction = 1;
if isfinite(opt.f_band) && opt.f_band < 0.5/dt
  N = 2*round(6/(opt.f_band*dt)); N = max(N, 10); b = fir1(N, opt.f_band*2*dt); gd = N/2;
  zf = filter(b, 1, z); z = zf(N+1:end); wf = filter(b, 1, w); w = wf(N+1:end); t = t(gd+1:end-gd);
  c.fir_delay = gd*dt; c.band_fraction = opt.f_band/(0.5/dt);
end
m = orbit(z, w, mode, opt); rm = rms(abs(m)); rz = rms(abs(z)); rw = rms(abs(w));
% --- clock: the PCC voltage ---
[Tv, Tb, valid, reason] = e2_localperiod(w, t, opt.blk, opt.f_range, opt.clock_tol);
c.T = median(Tv); c.Tblocks = Tb(:).'; c.clock_valid = valid; c.clock_reason = reason;
% --- one-period chord and turn spinor of the orbit ---
mp = interp1(t, m, t - Tv, 'spline', NaN); okc = ~isnan(mp);
ok = okc & abs(m) > opt.amp_mask*rm & abs(mp) > opt.amp_mask*rm; c.frac_masked = 1 - nnz(ok)/max(nnz(okc), 1);
S = m./mp; lnR = log(abs(S)); dph = angle(S); lnR(~ok) = NaN; dph(~ok) = NaN;
[c.P, c.psi, c.eps] = e2_polar2(lnR, dph);
a = m(okc); bb = mp(okc);
EN = (abs(a) - abs(bb)).^2; ET = max(0, 2*(abs(a).*abs(bb) - real(a.*conj(bb))));
c.P_chord = (mean(ET) - mean(EN))/(mean(ET) + mean(EN) + eps);
D = m - mp; c.defect = rms(abs(D(okc)))/rm;
c.sigma = c.sigma_raw*sqrt(c.band_fraction); c.floor = c.sigma*sqrt(2)/rm;
dd = D(okc) - mean(D(okc)); c.fD = e2_medfreq(dd, dt);           % frame-free: no demodulation
if isempty(c.fD), c.fD = NaN; end                                 % a chord without energy (exactly periodic orbit) has no median frequency
% orientation of the chord cloud in the (active, non-active) frame of the voltage
x = detrend(real(D(okc))); y = detrend(imag(D(okc)));
if numel(x) >= 8
  C2 = cov(x, y); [V, Dg] = eig(C2); [lam, ix] = sort(diag(Dg), 'descend'); v1 = V(:, ix(1));
  c.psi_an = abs(atan2d(v1(2), v1(1))); if c.psi_an > 90, c.psi_an = 180 - c.psi_an; end
  c.eps_an = sqrt(max(lam(2), 0)/max(lam(1), eps)); c.na_over_a = rms(y)/max(rms(x), eps);
else
  c.psi_an = NaN; c.eps_an = NaN; c.na_over_a = NaN;
end
% --- loss of synchronism, intrinsic to the orbit: winding of the one-period mean about the origin, or no coherence ---
Ic = cumtrapz(t, m); Mbar = (Ic - interp1(t, Ic, t - Tv, 'linear', NaN))./Tv; okb = ~isnan(Mbar) & abs(Mbar) > opt.amp_mask*rm;
if nnz(okb) > 10
  ps = unwrap(angle(Mbar(okb))); cf = polyfit(t(okb) - t(1), ps, 1); c.drift = cf(1)/(2*pi); c.slips = round(abs(ps(end) - ps(1))/(2*pi));
else
  c.drift = NaN; c.slips = 0;
end
c.rho = abs(mean(m))/max(mean(abs(m)), eps);
c.lost = c.slips >= 1 || c.rho < opt.rho_lock_min;
c.class = e2_decide(double(c.lost), c.defect, c.floor, c.fD, c.psi, c.eps, valid, opt);
% --- the voltage's and the current's own readings with the same clock, and the composition identity ---
wp = interp1(t, w, t - Tv, 'spline', NaN); zp = interp1(t, z, t - Tv, 'spline', NaN);
oku = okc & abs(w) > opt.amp_mask*rw & abs(wp) > opt.amp_mask*rw;
Su = w./wp; lnu = log(abs(Su)); dpu = angle(Su); lnu(~oku) = NaN; dpu(~oku) = NaN; [c.P_u, c.psi_u, c.eps_u] = e2_polar2(lnu, dpu);
c.defect_u = rms(abs(w(okc) - wp(okc)))/rw;
oki = okc & abs(z) > opt.amp_mask*rz & abs(zp) > opt.amp_mask*rz;
Si = z./zp; lni = log(abs(Si)); dpi = angle(Si); lni(~oki) = NaN; dpi(~oki) = NaN; [c.P_i, c.psi_i, c.eps_i] = e2_polar2(lni, dpi);
c.defect_i = rms(abs(z(okc) - zp(okc)))/rz;
switch upper(mode)
  case 'V', pred = conj(Su).*Si./abs(Su);
  case 'M', pred = conj(Su).*Si;
  otherwise, pred = Si./Su;
end
sel = ok & oku & oki; c.ident_err = max(abs(S(sel) - pred(sel))./max(abs(S(sel)), eps)); if isempty(c.ident_err), c.ident_err = NaN; end
% --- symmetry spectrum of the chord (modulation period) ---
c.tau2 = NaN; c.th2 = NaN; c.r2 = NaN;
if startsWith(c.class, 'MOD') || startsWith(c.class, 'RES')
  Dz = D; Dz(~okc) = 0; rr2 = e2_retspec(Dz, t, opt.tau_ms); mask = true(size(rr2.taus));
  for k = 1:6, mask = mask & abs(rr2.taus - k*c.T) > 0.1*c.T; end
  rm2 = rr2.r; rm2(~mask) = Inf; [c.r2, i2] = min(rm2); c.tau2 = 1e3*rr2.taus(i2); c.th2 = rr2.th(i2);
end
c.latency = (t(end) - t(1)) + c.T + c.fir_delay;
end

function m = orbit(z, w, mode, opt)
rw = rms(abs(w));
switch upper(mode)
  case 'V', m = conj(w).*z./max(abs(w), opt.amp_mask*rw);         % current in the voltage frame: (i.u_hat, i ^ u_hat)
  case 'M', m = conj(w).*z;                                        % product u i (geometric power; scalar part p)
  case 'Y', m = conj(w).*z./max(abs(w).^2, (opt.amp_mask*rw)^2);  % quotient u^-1 i
  otherwise, error('geo_power: mode must be ''V'', ''M'' or ''Y''');
end
end
