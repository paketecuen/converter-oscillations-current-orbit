function c = cmp_gdsc(z, t, T1, opt)
%CMP_GDSC  Comparator 4: generalised delayed-signal-cancellation chain (Neves et al. 2010) extracting the fundamental
%  positive-sequence component with delays T/2, T/4, T/8, T/16, T/32 and rotations 2*pi*f1*tau (frequency-adaptive:
%  one period estimate per record, the same clock budget as the geometric pipeline). The extracted component is then
%  read as a phasor (magnitude/angle statistics; angle detrended to second order to remove frequency offset and ROCOF)
%  with the shared decision layer. Independent code. The record is cropped explicitly at every stage (no NaN padding).
opt = e2_opts(opt); z = z(:); t = t(:); dt = median(diff(t)); f1 = 1/T1;
x = z; tt = t; taus = T1./[2 4 8 16 32];
for tau = taus
  keep = tt - tau >= tt(1);
  xd = interp1(tt, x, tt(keep) - tau, 'spline');
  x = 0.5*(x(keep) + exp(1i*2*pi*f1*tau).*xd); tt = tt(keep);
end
X = x.*exp(-1i*2*pi*f1*(tt - t(1)));
mag = abs(X); m0 = mean(mag); ang = unwrap(angle(X));
am = detrend(mag)/m0; pm = detrend(ang, 2);
EN = mean(am.^2); ET = mean(pm.^2);
c.P = (ET - EN)/(ET + EN + eps); c.psi = atand(sqrt(ET/max(EN, eps)));
C = cov(am, pm); lam = sort(eig(C), 'descend'); c.eps = sqrt(max(lam(2), 0)/max(lam(1), eps));
c.defect = sqrt(EN + ET);
sig = e2_topdecile_sigma(z, dt); c.floor = sig/sqrt(2^numel(taus))/m0;
c.fD = e2_medfreq(am + 1i*pm, dt);
c.class = e2_decide(0, c.defect, c.floor, c.fD, c.psi, c.eps, true, opt);
c.method = 'GDSC chain T/2..T/32 (Neves 2010), adaptive period, phasor statistics';
end
