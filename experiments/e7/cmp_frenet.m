function c = cmp_frenet(z, t, T1, opt)
%CMP_FRENET  E7 comparator: the DIFFERENTIAL-GEOMETRIC reading of the orbit (moving frame of the curve), in two forms.
%  The orbit i(t) (coordinates z = i1 + K i2) has velocity v = di/dt (the hodograph), speed s = |v| and tangent angle
%  alpha = arg v; the Frenet frame of the plane curve turns at rate omega_F = d alpha/dt = k1 * s (scaled curvature).
%  For the ideal balanced orbit s and omega_F are constant (= rho*omega1 and omega1).
%    (a) raw / instantaneous: (d ln s/dt, omega_F), detrended, scaled by T/(2 pi)  -> loop statistics -> shared rule
%    (b) one-turn: (ln s(t)/s(t-T), alpha(t) - alpha(t-T) - 2 pi), i.e. the turn spinor of the HODOGRAPH v(t-T)^-1 v(t),
%        with defect = rms|v(t) - v(t-T)| / rms|v| (chord of the hodograph) and its noise floor.
%  Both use the same monitoring band as the frozen pipeline (causal FIR 1.5 kHz, group delay removed) and the same clock T1.
%  Derivatives by central differences. The hodograph amplifies the k-th harmonic by k relative to the fundamental, and
%  white noise by ~1/(omega1 dt): both effects are what this comparator measures against the position-vector spinor.
opt = e2_opts(opt); z = z(:); t = t(:); dt = median(diff(t));
sig = e2_topdecile_sigma(z, dt); bandfrac = 1;
if isfinite(opt.f_band) && opt.f_band < 0.5/dt
  N = 2*round(6/(opt.f_band*dt)); N = max(N, 10); b = fir1(N, opt.f_band*2*dt); gd = N/2;
  zf = filter(b, 1, z); z = zf(N+1:end); t = t(gd+1:end-gd); bandfrac = opt.f_band/(0.5/dt);
end
v = (circshift(z, -1) - circshift(z, 1))/(2*dt); v([1 end]) = NaN;
s = abs(v); rv = rms(s(~isnan(s))); okv = s > opt.amp_mask*rv & ~isnan(v);
alpha = unwrap(angle(v));
sigv = sig*sqrt(bandfrac)/(sqrt(2)*dt);           % noise of a central difference: sigma*sqrt(2)/(2 dt)
% ---- (a) instantaneous reading ----
dlns = (circshift(log(s), -1) - circshift(log(s), 1))/(2*dt); omF = (circshift(alpha, -1) - circshift(alpha, 1))/(2*dt);
ok1 = okv & ~isnan(dlns) & ~isnan(omF); ok1([1 2 end-1 end]) = false;
a = detrend(dlns(ok1))*T1/(2*pi); p = detrend(omF(ok1))*T1/(2*pi);
EN = mean(a.^2); ET = mean(p.^2);
c.P_raw = (ET - EN)/(ET + EN + eps); c.psi_raw = atand(sqrt(ET/max(EN, eps)));
C = cov(a, p); lam = sort(eig(C), 'descend'); c.eps_raw = sqrt(max(lam(2), 0)/max(lam(1), eps));
c.defect_raw = sqrt(EN + ET); c.floor_raw = sigv/(sqrt(2)*dt*rv)*T1/(2*pi);
c.class_raw = e2_decide(0, c.defect_raw, c.floor_raw, NaN, c.psi_raw, c.eps_raw, true, opt);
% ---- (b) one-turn reading on the hodograph ----
vp = interp1(t, v, t - T1, 'spline', NaN); ap = interp1(t, alpha, t - T1, 'spline', NaN); sp = abs(vp);
ok2 = okv & ~isnan(vp) & sp > opt.amp_mask*rv;
lnR = log(s./sp); dph = alpha - ap; dph = angle(exp(1i*dph));   % advance of the tangent beyond a full turn
lnR(~ok2) = NaN; dph(~ok2) = NaN;
[c.P_int, c.psi_int, c.eps_int] = e2_polar2(lnR, dph);
D = v(ok2) - vp(ok2); c.defect_int = rms(abs(D))/rv; c.floor_int = sigv*sqrt(2)/rv;
c.class_int = e2_decide(0, c.defect_int, c.floor_int, NaN, c.psi_int, c.eps_int, true, opt);
c.gain_noise = sigv/(sig*sqrt(bandfrac));            % noise amplification of the hodograph relative to the orbit
c.method = 'Frenet (hodograph) reading: raw (d ln s/dt, omega_F) and one-turn (turn spinor of the velocity)';
end
