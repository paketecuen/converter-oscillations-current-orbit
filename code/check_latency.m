function check_latency()
%CHECK_LATENCY  Latency and early detection of the frozen monitor on the growing voltage-loop oscillation
%  (GFL_test, Lg 0.5 mH, wn_PLL 240, w_V 250 rad/s; e3c_e4x_wV_0250.mat) and on the showcase weak-grid record.
%  (1) constants: period T, FIR group delay; (2) sliding 0.5 s windows, hop 0.1 s: first window not STABLE and the
%  standard deviation of P inside it; the time at which std P reaches 1 % and 10 %; (3) per-period rms of the chord on
%  the whole record (same band and block-wise clock as geo_v5) and a linear fit of its logarithm during the growth phase
%  -> growth exponent sigma (1/s) and doubling time; (4) the same exponent from the one-period length ratio of the chord.
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, '..', 'experiments', 'e2')); opt = e2_opts(); fs = 1e4;
wd = fullfile(here, '..', 'records'); Cab = sqrt(2/3)*[1 -1/2 -1/2; 0 sqrt(3)/2 -sqrt(3)/2];
N = 2*round(6/(opt.f_band/fs)); fprintf('(1) FIR order %d, group delay %.1f ms; one period 20 ms -> chord available %.1f ms after a sample\n', N, N/2/fs*1e3, 20 + N/2/fs*1e3);
S = load(fullfile(wd, 'e3c_e4x_wV_0250.mat')); t = S.t(:); IG = S.IG; VM = S.VM; P = S.PP(:); if size(IG, 2) ~= 3, IG = IG.'; end; if size(VM, 2) ~= 3, VM = VM.'; end
ab = (Cab*IG.').'; z = ab(:, 1) + 1i*ab(:, 2); abv = (Cab*VM.').'; w = abv(:, 1) + 1i*abv(:, 2);
fprintf('(2) sliding 0.5 s windows, hop 0.1 s (record %.1f s, P mean %.3f pu)\n', t(end), mean(P(t > 0.5 & t < 1)));
first = NaN; rows = [];
for ws = 0.6:0.1:t(end) - 0.6
  m = t >= ws & t < ws + 0.5; c = geo_v5(z(m), w(m), t(m), opt); sP = std(P(m)); rows(end+1, :) = [ws, c.defect, max(3*c.floor, opt.abs_floor), sP, double(~strcmp(c.class, 'STABLE'))]; %#ok<AGROW>
  if isnan(first) && ~strcmp(c.class, 'STABLE'), first = ws; fprintf('   first non-STABLE window starts at %.1f s (ends %.1f s): class %s, defect %.4f vs gate %.4f, std P in window %.4f pu (%.2f %% of P), psi %.1f eps %.2f\n', ws, ws + 0.5, c.class, c.defect, max(3*c.floor, opt.abs_floor), sP, 100*sP/mean(P(m)), c.psi, c.eps); end
end
i1 = find(rows(:, 4) >= 0.01, 1); i10 = find(rows(:, 4) >= 0.10, 1);
if ~isempty(i1), fprintf('   std P reaches 1 %% of rated in the window starting at %.1f s; 10 %% at %.1f s\n', rows(i1, 1), rows(i10, 1)); end
fprintf('   window start / defect / gate / stdP / alarm:\n'); disp(rows(1:min(end, 40), :));
% (3) per-period chord on the whole record, same band and clock
b = fir1(N, opt.f_band*2/fs); zf = filter(b, 1, z); zf = zf(N+1:end); tf = t(N/2+1:end-N/2);
[Tl, ~, valid] = e2_localperiod(zf, tf, opt.blk, opt.f_range, opt.clock_tol); if ~valid, fprintf('   clock invalid on the whole record\n'); end
zp = interp1(tf, zf, tf - Tl, 'spline', NaN); D = zf - zp; ok = ~isnan(D); rz = rms(abs(zf));
edges = tf(1):0.02:tf(end); tb = edges(1:end-1) + 0.01; dr = nan(size(tb));
for k = 1:numel(tb), m = ok & tf >= edges(k) & tf < edges(k+1); if nnz(m) > 100, dr(k) = rms(abs(D(m)))/rz; end, end
sat = max(dr); g = find(dr > 0.02 & dr < 0.5*sat & tb > 0.5); g = g(tb(g) < tb(g(1)) + 3);   % growth phase: above the gate, below half the saturated level
pf = polyfit(tb(g), log(dr(g)), 1); sig = pf(1);
fprintf('(3) per-period chord defect: saturates at %.3f; growth fit over %.2f-%.2f s (%d periods): sigma = %.2f 1/s, doubling time %.2f s, per-period ratio e^{sigma T} = %.3f\n', sat, tb(g(1)), tb(g(end)), numel(g), sig, log(2)/sig, exp(sig*0.02));
res = log(dr(g)) - polyval(pf, tb(g)); fprintf('   fit rms residual %.3f (log units); defect at fit start %.3f, at fit end %.3f\n', rms(res), dr(g(1)), dr(g(end)));
% (4) one-period length ratio of the chord itself during the growth phase
Dp = interp1(tf, D, tf - Tl, 'spline', NaN); m = ok & ~isnan(Dp) & tf >= tb(g(1)) & tf <= tb(g(end)) & abs(Dp) > 0.05*rms(abs(D(ok)));
lr = log(abs(D(m)./Dp(m))); fprintf('(4) median one-period length ratio of the chord over the growth phase: %.3f -> sigma = %.2f 1/s (mean %.3f -> %.2f 1/s)\n', exp(median(lr)), median(lr)/0.02, exp(mean(lr)), mean(lr)/0.02);
% showcase weak grid: sustained -> ratio ~ 1
G = load(fullfile(wd, 'e3c_showcase30.mat')); t2 = G.t(:); IG = G.IG; ab = (Cab*IG.').'; z2 = ab(:, 1) + 1i*ab(:, 2);
m2 = t2 >= 10 & t2 < 11.5; zf2 = filter(b, 1, z2(m2)); zf2 = zf2(N+1:end); tf2 = t2(m2); tf2 = tf2(N/2+1:end-N/2);
[Tl2, ~, ~] = e2_localperiod(zf2, tf2, opt.blk, opt.f_range, opt.clock_tol); zp2 = interp1(tf2, zf2, tf2 - Tl2, 'spline', NaN); D2 = zf2 - zp2;
Dp2 = interp1(tf2, D2, tf2 - Tl2, 'spline', NaN); mm = ~isnan(D2) & ~isnan(Dp2) & abs(Dp2) > 0.05*rms(abs(D2(~isnan(D2))));
fprintf('    sustained weak-grid record (10-11.5 s): median one-period length ratio of the chord %.4f (sigma %.3f 1/s)\n', exp(median(log(abs(D2(mm)./Dp2(mm))))), median(log(abs(D2(mm)./Dp2(mm))))/0.02);
end
