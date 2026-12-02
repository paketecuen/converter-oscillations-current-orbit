function c = geo_pvec(z, w, t, opt)
%GEO_PVEC  E8 (2026-10-18): the orbit of the three-phase vector of per-phase instantaneous powers, read with the same
%  instrument as the current orbit (frozen helpers of geo_v5.1, none modified).
%  The object (Paco's): p = p_R s1 + p_S s2 + p_T s3 with p_k = u_k i_k, a curve of R^3 in the phase basis, built sample
%  by sample from phase voltages and currents with no transformation and no power theory. Its component along
%  n = s1 + s2 + s3 is the total instantaneous power p(t) = u.i (the only scalar of PowerFree); its component in the
%  Kirchhoff plane rotates at 2 w1 (negative sense) with radius proportional to |u||i| and angle phi_u + phi_i, so for a
%  balanced sinusoidal operation the orbit is a circle at 2 f1 in a plane parallel to K, offset along n by p/sqrt(3).
%  Harmonics make the orbit T-periodic (the one-period chord cancels them); an amplitude modulation of the current breathes
%  the circle and moves it along n in step; a phase modulation turns the circle (sum of the phases) and, at unity power
%  factor, leaves the n component still to first order; a resonance at f_r adds non-periodic loops at f_r -/+ f1; a loss
%  of synchronism swings the n component through zero and drifts the angle of the circle.
%  Inputs are the plane coordinates z = i1 + j i2, w = u1 + j u2 (the three-wire currents and the plane-projected voltages
%  of the paper); the phase quantities are recovered with the transpose of the orthonormal plane basis (zero sequence
%  free), so that u.i = Re(conj(w) z) exactly.
%  Instrument: declared monitoring band on the three products; clock measured on the orbit's own 2 f1 rotation (block-wise
%  local period in the plane part, admissible range doubled, period doubled; fallback: the voltage clock); one-period
%  chord of the whole R^3 vector (defect = rms|p(t) - p(t-T)| / rms|p|); turn spinor of the plane part (principal angle,
%  two turns per T), covariance ellipse (P, psi, eps); displacement rate of the plane chord demodulated by the 2 f1 clock;
%  share_n = fraction of the chord energy along n (the total-power channel); loss of synchronism when the one-period mean
%  of the total power crosses zero with a swing larger than the rms of the plane part (pole slipping), or when no component
%  of the plane part is locked to the 2 f1 clock (rho_p < opt.rho_lock_min); shared decision layer e2_decide.
%  ident_err checks, with the same clock, that the plane-part turn spinor equals S_u S_i (sum of the angle advances,
%  product of the length ratios), i.e. the per-phase power vector composes the two spinors WITHOUT the reverse.
opt = e2_opts(opt); z = z(:); w = w(:); t = t(:); dt = median(diff(t));
Cab = sqrt(2/3)*[1 -1/2 -1/2; 0 sqrt(3)/2 -sqrt(3)/2];
c = struct('version', 'geo_pvec E8 (2026-10-18): per-phase instantaneous power vector p = (u_R i_R, u_S i_S, u_T i_T), same instrument as geo_v5.1', 'opt', opt);
pv = @(zz, ww) (Cab.'*[real(zz) imag(zz)].').' .* (Cab.'*[real(ww) imag(ww)].').';   % N x 3 per-phase powers from plane coordinates
P3 = pv(z, w); zK0 = (Cab*P3.').'; zK0 = zK0(:, 1) + 1i*zK0(:, 2); pn0 = sum(P3, 2)/sqrt(3);
c.sigma_raw = sqrt(e2_topdecile_sigma(zK0, dt)^2 + e2_topdecile_sigma(pn0, dt)^2);   % white-noise level of the sampled band of the orbit
c.fir_delay = 0; c.band_fraction = 1;
if isfinite(opt.f_band) && opt.f_band < 0.5/dt
  N = 2*round(6/(opt.f_band*dt)); N = max(N, 10); b = fir1(N, opt.f_band*2*dt); gd = N/2;
  zf = filter(b, 1, z); z = zf(N+1:end); wf = filter(b, 1, w); w = wf(N+1:end); t = t(gd+1:end-gd);
  c.fir_delay = gd*dt; c.band_fraction = opt.f_band/(0.5/dt);
end
P3 = pv(z, w); zK = (Cab*P3.').'; zK = zK(:, 1) + 1i*zK(:, 2); pn = sum(P3, 2)/sqrt(3); ptot = sqrt(3)*pn;
rp = sqrt(mean(abs(zK).^2) + mean(pn.^2)); rK = rms(abs(zK));
c.p_mean = mean(ptot); c.r_plane = rK;
% --- clock: the orbit's own 2 f1 rotation (plane part), fallback: the voltage clock ---
[T2, Tb2, valid, reason] = e2_localperiod(zK, t, opt.blk, 2*opt.f_range, opt.clock_tol);
if valid
  Tloc = 2*T2; c.T = median(Tloc); c.Tblocks = 2*Tb2(:).'; c.clock_reason = ['own 2f1: ' reason];
else
  [Tloc, Tb, valid, reason] = e2_localperiod(w, t, opt.blk, opt.f_range, opt.clock_tol); c.T = median(Tloc); c.Tblocks = Tb(:).'; c.clock_reason = ['voltage fallback: ' reason];
end
c.clock_valid = valid;
sgn = sign(mean(imag(conj(zK).*gradient(zK, dt)))); if sgn == 0, sgn = -1; end   % sense of the 2 f1 rotation (negative for abc sequence)
% --- one-period chord of the whole vector, turn spinor of the plane part ---
zKp = interp1(t, zK, t - Tloc, 'spline', NaN); pnp = interp1(t, pn, t - Tloc, 'spline', NaN); okc = ~isnan(zKp) & ~isnan(pnp);
DK = zK - zKp; Dn = pn - pnp;
c.defect = sqrt(mean(abs(DK(okc)).^2) + mean(Dn(okc).^2))/rp;
c.defect_plane = rms(abs(DK(okc)))/rp; c.defect_n = rms(Dn(okc))/rp;
c.share_n = mean(Dn(okc).^2)/max(mean(abs(DK(okc)).^2) + mean(Dn(okc).^2), eps);
ok = okc & abs(zK) > opt.amp_mask*rK & abs(zKp) > opt.amp_mask*rK; c.frac_masked = 1 - nnz(ok)/max(nnz(okc), 1);
S = zK./zKp; lnR = log(abs(S)); dph = angle(S); lnR(~ok) = NaN; dph(~ok) = NaN;
[c.P, c.psi, c.eps] = e2_polar2(lnR, dph);
c.sigma = c.sigma_raw*sqrt(c.band_fraction); c.floor = c.sigma*sqrt(2)/rp;
% --- displacement rate of the plane chord in the orbit's own clock frame ---
phi = 2*pi*cumtrapz(t, 1./(Tloc/2)); dd = DK.*exp(-1i*sgn*phi); dd = dd(okc); dd = dd - mean(dd); c.fD = e2_medfreq(dd, dt);
if isempty(c.fD), c.fD = NaN; end
% --- loss of synchronism: the plane part, referred to twice the voltage clock, winds about the origin (one-period mean,
%     as the mean-power angle of the paper: its angle is phi_u + phi_i - 2 phi_clock, i.e. the current's angle relative to
%     the voltage to first order), or no component of the plane part is locked to that clock ---
[Tv, ~, validv] = e2_localperiod(w, t, opt.blk, opt.f_range, opt.clock_tol); if ~validv, Tv = Tloc; end
phiv = 2*(2*pi*cumtrapz(t, 1./Tv)); dem = zK.*exp(-1i*sgn*phiv);
Icd = cumtrapz(t, dem); Dbar = (Icd - interp1(t, Icd, t - Tloc, 'linear', NaN))./Tloc; okb = ~isnan(Dbar) & abs(Dbar) > opt.amp_mask*rK;
if nnz(okb) > 10
  ps = unwrap(angle(Dbar(okb))); c.slips = round(abs(ps(end) - ps(1))/(2*pi)); cf = polyfit(t(okb) - t(1), ps, 1); c.drift = cf(1)/(2*pi);
else
  c.slips = 0; c.drift = NaN;
end
c.rho_p = abs(mean(dem))/max(rK, eps);
% total-power indicators (reported, not part of the flag): swing and zero crossing of the one-period mean of p(t)
Ic = cumtrapz(t, ptot); Pbar = (Ic - interp1(t, Ic, t - Tloc, 'linear', NaN))./Tloc; okP = ~isnan(Pbar);
c.Pbar_min = min(Pbar(okP)); c.Pbar_max = max(Pbar(okP)); c.Pbar_swing = c.Pbar_max - c.Pbar_min; c.crosses = double(c.Pbar_min < 0 && c.Pbar_max > 0);
c.lost = c.slips >= 1 || c.rho_p < opt.rho_lock_min;
c.class = e2_decide(double(c.lost), c.defect, c.floor, c.fD, c.psi, c.eps, valid, opt);
% --- composition identity with the same clock: the plane part of p is conj(w z)/sqrt(6), so its turn spinor is the
%     REVERSE of S_u S_i (sum of the angle advances with the opposite sense, product of the length ratios) ---
rz = rms(abs(z)); rw = rms(abs(w)); zp = interp1(t, z, t - Tloc, 'spline', NaN); wp = interp1(t, w, t - Tloc, 'spline', NaN);
oki = okc & abs(z) > opt.amp_mask*rz & abs(zp) > opt.amp_mask*rz & abs(w) > opt.amp_mask*rw & abs(wp) > opt.amp_mask*rw;
Su = w./wp; Si = z./zp; pred = conj(Su.*Si); sel = ok & oki;
c.ident_err = max(abs(S(sel) - pred(sel))./max(abs(S(sel)), eps)); if isempty(c.ident_err), c.ident_err = NaN; end
lni = log(abs(Si)); dpi = angle(Si); lni(~oki) = NaN; dpi(~oki) = NaN; [c.P_i, c.psi_i, c.eps_i] = e2_polar2(lni, dpi); c.defect_i = rms(abs(z(okc) - zp(okc)))/rz;
lnu = log(abs(Su)); dpu = angle(Su); lnu(~oki) = NaN; dpu(~oki) = NaN; [c.P_u, c.psi_u, c.eps_u] = e2_polar2(lnu, dpu); c.defect_u = rms(abs(w(okc) - wp(okc)))/rw;
% --- symmetry spectrum of the chord (modulation period) ---
c.tau2 = NaN; c.th2 = NaN; c.r2 = NaN;
if startsWith(c.class, 'MOD') || startsWith(c.class, 'RES')
  Dz = DK; Dz(~okc) = 0; rr2 = e2_retspec(Dz, t, opt.tau_ms); mask = true(size(rr2.taus));
  for k = 1:12, mask = mask & abs(rr2.taus - k*c.T/2) > 0.05*c.T; end
  rm2 = rr2.r; rm2(~mask) = Inf; [c.r2, i2] = min(rm2); c.tau2 = 1e3*rr2.taus(i2); c.th2 = rr2.th(i2);
end
c.latency = (t(end) - t(1)) + c.T + c.fir_delay;
end
