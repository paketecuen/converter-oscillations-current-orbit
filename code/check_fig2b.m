function check_fig2b()
%CHECK_FIG2B  Two-stage probe with a CONSTANT period (median of the block-wise clock) versus the block-wise clock,
%  clean and with stationary distortion, on the showcase record (1.5 s and 10 s windows).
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
    [Tl, Tb] = e2_localperiod(x, tt, 0.25, [35 65], 0.05); fprintf('%s: block periods %.4f..%.4f ms (median %.4f), 1/T median = %.3f Hz\n', nm, 1e3*min(Tb), 1e3*max(Tb), 1e3*median(Tl), 1/median(Tl));
    Tc = median(Tl)*ones(size(tt)); zp = interp1(tt, x, tt - Tc, 'spline', NaN); D = x - zp; D(isnan(D)) = 0; rep([nm ' D_T (const T)'], e2_retspec(D, tt, [25 120]));
    zp = interp1(tt, x, tt - Tl, 'spline', NaN); D = x - zp; D(isnan(D)) = 0; rep([nm ' D_T (block T)'], e2_retspec(D, tt, [25 120]));
    % voltage-period clock
    Tv = e2_localperiod(wt, tt, 0.25, [35 65], 0.05); Tvc = median(Tv)*ones(size(tt)); zp = interp1(tt, x, tt - Tvc, 'spline', NaN); D = x - zp; D(isnan(D)) = 0; rep([nm ' D_T (const Tv)'], e2_retspec(D, tt, [25 120]));
  end
end
end
function rep(name, rr)
sel = rr.taus > 0.03 & rr.taus < 0.07; [rm, ii] = min(rr.r(sel)); tq = rr.taus(sel); th = rr.th(sel);
fprintf('%-26s min in 30-70 ms: tau %.1f ms, theta %+.0f deg, r = %.4f\n', name, 1e3*tq(ii), th(ii), rm);
end
