function c = cmp_pmu(z, t, f0, opt)
%CMP_PMU  Comparator 1: P-class synchrophasor (IEC/IEEE 60255-118-1 reference filter: triangular window of two
%  nominal cycles) at a FIXED nominal clock f0, followed by the magnitude/angle statistics used in PMU-based
%  oscillation typing (Osipov & Chow 2022 style). Independent code; shared decision layer (e2_decide).
opt = e2_opts(opt); z = z(:); t = t(:); dt = median(diff(t));
Ns = round(1/(f0*dt)); N = 2*Ns; k = (-N/2:N/2).'; wgt = 1 - 2/(N + 2)*abs(k); wgt = wgt/sum(wgt);
y = z.*exp(-1i*2*pi*f0*(t - t(1)));
X = conv(y, wgt, 'valid'); tX = t(N/2 + 1:N/2 + numel(X));
mag = abs(X); m0 = mean(mag); ang = unwrap(angle(X));
pf = polyfit(tX - tX(1), ang, 1); c.f_est = f0 + pf(1)/(2*pi);
am = detrend(mag)/m0; pm = detrend(ang, 2);
EN = mean(am.^2); ET = mean(pm.^2);
c.P = (ET - EN)/(ET + EN + eps); c.psi = atand(sqrt(ET/max(EN, eps)));
C = cov(am, pm); lam = sort(eig(C), 'descend'); c.eps = sqrt(max(lam(2), 0)/max(lam(1), eps));
c.defect = sqrt(EN + ET);
sig = e2_topdecile_sigma(z, dt); c.floor = sig*norm(wgt)/m0;
c.fD = e2_medfreq(am + 1i*pm, dt);
c.class = e2_decide(0, c.defect, c.floor, c.fD, c.psi, c.eps, true, opt);
c.method = 'PMU P-class (60255-118-1 reference filter), fixed nominal clock';
end
