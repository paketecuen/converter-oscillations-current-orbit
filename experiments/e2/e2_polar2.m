function [P, psi, ep] = e2_polar2(lnR, dph)
%E2_POLAR2  Polarization of the loop (x = ln amplitude ratio, y = phase advance), both linearly detrended.
%  P = (E_T - E_N)/(E_T + E_N) in [-1, 1] (+1 phase, -1 amplitude); psi = orientation of the major axis (deg, 0 = amplitude,
%  90 = phase); ep = ellipticity (ratio of standard deviations along minor and major axes; 1 = circular = type undefined).
m = ~isnan(lnR) & ~isnan(dph); x = detrend(lnR(m)); y = detrend(dph(m));
if numel(x) < 8, P = NaN; psi = NaN; ep = NaN; return; end
EN = mean(x.^2); ET = mean(y.^2); P = (ET - EN)/(ET + EN + eps);
C = cov(x, y); [V, Dg] = eig(C); [lam, ix] = sort(diag(Dg), 'descend'); v1 = V(:, ix(1));
psi = abs(atan2d(v1(2), v1(1))); if psi > 90, psi = 180 - psi; end
ep = sqrt(max(lam(2), 0)/max(lam(1), eps));
end
