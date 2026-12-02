function c = cmp_eta(z, t, T1, opt)
%CMP_ETA  Comparator 5: complex frequency eta = d/dt ln z (Milano et al. 2022), read (a) raw, i.e. from the derivative of
%  the unfiltered Clarke vector, and (b) integrated over one measured period, Lambda(t) = int_{t-T}^{t} eta, which by
%  Theorem 1 equals log S_T (the geometric rotor). The maximum discrepancy between Lambda and log S_T (modulo 2*pi in the
%  phase) is reported as the numerical check of the identity. Independent code; shared decision layer.
opt = e2_opts(opt); z = z(:); t = t(:); dt = median(diff(t)); rz = rms(abs(z));
zd = (circshift(z, -1) - circshift(z, 1))/(2*dt); zd([1 end]) = NaN;
eta = zd./z; ok = abs(z) > opt.amp_mask*rz & ~isnan(zd); eta(~ok) = NaN;
sig = e2_topdecile_sigma(z, dt);
% (a) raw reading: dimensionless per radian of the fundamental
a = detrend(real(eta(ok)))*T1/(2*pi); p = detrend(imag(eta(ok)))*T1/(2*pi);
EN = mean(a.^2); ET = mean(p.^2);
c.P_raw = (ET - EN)/(ET + EN + eps); c.psi_raw = atand(sqrt(ET/max(EN, eps)));
C = cov(a, p); lam = sort(eig(C), 'descend'); c.eps_raw = sqrt(max(lam(2), 0)/max(lam(1), eps));
c.defect_raw = sqrt(EN + ET); c.floor_raw = sig/(sqrt(2)*dt*rz)*T1/(2*pi);
c.class_raw = e2_decide(0, c.defect_raw, c.floor_raw, NaN, c.psi_raw, c.eps_raw, true, opt);
% (b) one-period integral (Theorem 1)
er = fillmissing(real(eta), 'linear'); ei = fillmissing(imag(eta), 'linear');
I = cumtrapz(t, er) + 1i*cumtrapz(t, ei);
Lam = I - interp1(t, I, t - T1, 'linear', NaN);
zp = interp1(t, z, t - T1, 'spline', NaN); Sg = z./zp; logS = log(abs(Sg)) + 1i*angle(Sg);
m = ~isnan(Lam) & ~isnan(logS) & ok & abs(zp) > opt.amp_mask*rz;
dphase = angle(exp(1i*(imag(Lam(m)) - imag(logS(m)))));
c.thm1_err = max(abs(real(Lam(m)) - real(logS(m)) + 1i*dphase));
lnR = real(Lam); dph = angle(exp(1i*imag(Lam))); lnR(~m) = NaN; dph(~m) = NaN;
[c.P_int, c.psi_int, c.eps_int] = e2_polar2(lnR, dph);
c.defect_int = rms(abs(z(m) - zp(m)))/rz; c.floor_int = sig*sqrt(2)/rz;
c.class_int = e2_decide(0, c.defect_int, c.floor_int, NaN, c.psi_int, c.eps_int, true, opt);
c.method = 'complex frequency eta = d/dt ln z: raw (derivative) and integrated over one period (= log S_T)';
end
