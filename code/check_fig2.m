function check_fig2()
%CHECK_FIG2  Numbers quoted in the text for Fig. 2(b): symmetry spectrum of the showcase window, clean / with stationary
%  distortion added / two-stage probe (spectrum of D_T z), for the 1.5 s window of Fig. 2 and for the whole 10-30 s span.
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, '..', 'experiments', 'e2'));
wd = fullfile(here, '..', 'records');
Cab = sqrt(2/3)*[1 -1/2 -1/2; 0 sqrt(3)/2 -sqrt(3)/2];
S = load(fullfile(wd, 'e3c_showcase30.mat')); t = S.t(:); ab = (Cab*S.IG.').'; z = ab(:, 1) + 1i*ab(:, 2); abv = (Cab*S.VM.').'; w = abv(:, 1) + 1i*abv(:, 2);
for span = {[10 11.5], [10 20]}
  m = t >= span{1}(1) & t < span{1}(2); zt = z(m); wt = w(m); tt = t(m);
  th0 = unwrap(angle(wt)); pf = polyfit(tt - tt(1), th0, 1); thm = pf(1)*(tt - tt(1)) + pf(2);
  zd = zt + rms(abs(zt))*(0.05*exp(-1i*5*thm) + 0.03*exp(1i*7*thm) + 0.02*exp(-1i*thm));
  fprintf('\n== window %g-%g s ==\n', span{1});
  rep('clean z', e2_retspec(zt, tt, [25 120]));
  rep('distorted z', e2_retspec(zd, tt, [25 120]));
  Tl = e2_localperiod(zd, tt, 0.25, [35 65], 0.05); zp = interp1(tt, zd, tt - Tl, 'spline', NaN); D = zd - zp; D(isnan(D)) = 0;
  rep('D_T z (two-stage)', e2_retspec(D, tt, [25 120]));
  Tl = e2_localperiod(zt, tt, 0.25, [35 65], 0.05); zp = interp1(tt, zt, tt - Tl, 'spline', NaN); D = zt - zp; D(isnan(D)) = 0;
  rep('D_T z of clean', e2_retspec(D, tt, [25 120]));
  c = geo_v5(zt, wt, tt, e2_opts()); fprintf('geo_v5 clean: %s psi %.1f eps %.2f tau %.1f th %+.0f r %.3f tau2 %.1f th2 %+.0f r2 %.3f\n', c.class, c.psi, c.eps, c.tau, c.th, c.r, c.tau2, c.th2, c.r2);
  c = geo_v5(zd, wt, tt, e2_opts()); fprintf('geo_v5 distorted: %s psi %.1f eps %.2f tau %.1f th %+.0f r %.3f tau2 %.1f th2 %+.0f r2 %.3f defect %.3f\n', c.class, c.psi, c.eps, c.tau, c.th, c.r, c.tau2, c.th2, c.r2, c.defect);
end
end
function rep(name, rr)
sel = rr.taus > 0.03 & rr.taus < 0.07; [rm, ii] = min(rr.r(sel)); tq = rr.taus(sel); th = rr.th(sel);
fprintf('%-20s min in 30-70 ms: tau %.1f ms, theta %+.0f deg, r = %.4f\n', name, 1e3*tq(ii), th(ii), rm);
end
