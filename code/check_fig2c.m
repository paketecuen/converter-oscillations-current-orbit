function check_fig2c()
%CHECK_FIG2C  Two-stage probe on the CROPPED difference (first period, where z(t-T) is undefined, dropped instead of zeroed).
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, '..', 'experiments', 'e2'));
wd = fullfile(here, '..', 'records');
Cab = sqrt(2/3)*[1 -1/2 -1/2; 0 sqrt(3)/2 -sqrt(3)/2];
S = load(fullfile(wd, 'e3c_showcase30.mat')); t = S.t(:); ab = (Cab*S.IG.').'; z = ab(:, 1) + 1i*ab(:, 2); abv = (Cab*S.VM.').'; w = abv(:, 1) + 1i*abv(:, 2);
for span = {[10 11.5], [10 20]}
  m = t >= span{1}(1) & t < span{1}(2); zt = z(m); wt = w(m); tt = t(m);
  th0 = unwrap(angle(wt)); pf = polyfit(tt - tt(1), th0, 1); thm = pf(1)*(tt - tt(1)) + pf(2);
  zd = zt + rms(abs(zt))*(0.05*exp(-1i*5*thm) + 0.03*exp(1i*7*thm) + 0.02*exp(-1i*thm));
  fprintf('\n== window %g-%g s ==\n', span{1});
  for kk = 1:2
    if kk == 1, x = zt; nm = 'clean'; else, x = zd; nm = 'distorted'; end
    rep([nm ' raw z'], e2_retspec(x, tt, [25 120]));
    Tl = e2_localperiod(x, tt, 0.25, [35 65], 0.05);
    Tc = median(Tl)*ones(size(tt)); zp = interp1(tt, x, tt - Tc, 'spline', NaN); ok = ~isnan(zp); D = x(ok) - zp(ok); rep([nm ' D_T crop (const T)'], e2_retspec(D, tt(ok), [25 120]));
    zp = interp1(tt, x, tt - Tl, 'spline', NaN); ok = ~isnan(zp); D = x(ok) - zp(ok); rep([nm ' D_T crop (block T)'], e2_retspec(D, tt(ok), [25 120]));
  end
end
end
function rep(name, rr)
sel = rr.taus > 0.03 & rr.taus < 0.07; [rm, ii] = min(rr.r(sel)); tq = rr.taus(sel); th = rr.th(sel);
fprintf('%-28s min in 30-70 ms: tau %.1f ms, theta %+.0f deg, r = %.4f\n', name, 1e3*tq(ii), th(ii), rm);
end
