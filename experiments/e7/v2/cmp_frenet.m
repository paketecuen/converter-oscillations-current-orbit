function c = cmp_frenet(z, t, T1, opt)
%CMP_FRENET  E7 comparator (v2): the moving-frame (hodograph) reading of the orbit.
%  The orbit i(t) (coordinates z = i1 + K i2) has velocity v = di/dt (the hodograph), speed s = |v| and tangent angle
%  alpha = arg v; the tangent turns at the rate omega_F = d alpha/dt, which is the scaled curvature k1 = s*kappa.
%  For the ideal centered circle s = rho*omega1 and omega_F = omega1.
%    (a) instantaneous: (d ln s/dt, omega_F), detrended, scaled by T/(2 pi) -> covariance ellipse -> shared rule
%    (b) one-turn: the turn spinor of the HODOGRAPH v(t-T)^-1 v(t) = |v(t)|/|v(t-T)| e^{(alpha(t)-alpha(t-T)) K},
%        read exactly as the position spinor (principal angle), defect = chord of the hodograph / rms|v|.
%  v2 changes: same monitoring band AND the same block-wise clock T_loc(t) as geo_v5 (computed
%  on the filtered orbit); noise propagated through the actual FIR + central-difference kernels (no independence
%  assumption after the filter); orientation psi from the covariance major axis in both branches; the one-turn
%  quantities taken from the interpolated velocity vectors themselves. No resonance channel (fD = NaN), as for eta.
opt = e2_opts(opt); z = z(:); t = t(:); dt = median(diff(t));
sig = e2_topdecile_sigma(z, dt);                          % white-noise level of the raw sampled band
nb = 1; b = 1;
if isfinite(opt.f_band) && opt.f_band < 0.5/dt
  N = 2*round(6/(opt.f_band*dt)); N = max(N, 10); b = fir1(N, opt.f_band*2*dt); gd = N/2;
  zf = filter(b, 1, z); z = zf(N+1:end); t = t(gd+1:end-gd); nb = norm(b);
end
% noise through filter + kernels: position sigma*||b||; velocity sigma*||g1||; acceleration sigma*||g2||
g1 = (circshift(b(:), -1) - circshift(b(:), 1))/(2*dt); g1([1 end]) = 0; g2 = (circshift(b(:), -1) - 2*b(:) + circshift(b(:), 1))/dt^2; g2([1 end]) = 0;
if numel(b) == 1, g1 = 1/(sqrt(2)*dt); g2 = sqrt(6)/dt^2; end
sig_pos = sig*nb; sig_v = sig*norm(g1); sig_a = sig*norm(g2);
c.noise_gain_v = norm(g1)/max(nb, eps);                   % derivative-noise gain relative to the filtered orbit (1/s)
% the same block-wise clock as the frozen pipeline, computed on the filtered orbit
[Tl, ~, valid] = e2_localperiod(z, t, opt.blk, opt.f_range, opt.clock_tol); if ~valid, Tl = T1*ones(size(t)); end
v = (circshift(z, -1) - circshift(z, 1))/(2*dt); v([1 end]) = NaN;
s = abs(v); rv = rms(s(~isnan(s))); okv = s > opt.amp_mask*rv & ~isnan(v);
alpha = unwrap(angle(v));
% ---- (a) instantaneous reading ----
dlns = (circshift(log(s), -1) - circshift(log(s), 1))/(2*dt); omF = (circshift(alpha, -1) - circshift(alpha, 1))/(2*dt);
ok1 = okv & ~isnan(dlns) & ~isnan(omF); ok1([1 2 end-1 end]) = false;
a = detrend(dlns(ok1))*T1/(2*pi); p = detrend(omF(ok1))*T1/(2*pi);
[c.P_raw, c.psi_raw, c.eps_raw] = e2_polar2(a, p);
c.defect_raw = sqrt(mean(a.^2) + mean(p.^2)); c.floor_raw = sqrt(2)*sig_a/rv*T1/(2*pi);
c.class_raw = e2_decide(0, c.defect_raw, c.floor_raw, NaN, c.psi_raw, c.eps_raw, true, opt);
% ---- (b) one-turn reading on the hodograph (same clock trace as the position spinor) ----
vp = interp1(t, v, t - Tl, 'spline', NaN); sp = abs(vp);
ok2 = okv & ~isnan(vp) & sp > opt.amp_mask*rv;
H = v./vp; lnR = log(abs(H)); dph = angle(H); lnR(~ok2) = NaN; dph(~ok2) = NaN;
[c.P_int, c.psi_int, c.eps_int] = e2_polar2(lnR, dph);
D = v(ok2) - vp(ok2); c.defect_int = rms(abs(D))/rv; c.floor_int = sqrt(2)*sig_v/rv;
c.class_int = e2_decide(0, c.defect_int, c.floor_int, NaN, c.psi_int, c.eps_int, true, opt);
c.floor_pos = sqrt(2)*sig_pos/rms(abs(z));                % the position-spinor floor under the same propagation, for reference
c.method = 'hodograph reading v2: instantaneous (d ln s/dt, omega_F) and one-turn spinor of the velocity; same band and clock as geo_v5';
end
