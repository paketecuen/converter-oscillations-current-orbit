function score_e6(csvfile, outdir)
%SCORE_E6  Pre-registered scoring of the held-out campaign (synthesis 21, section 2, two-tier gate).
%  Truth per window = the record's knob class (MOD accepts MOD-T, MOD-MIXED and MOD-N; the GFL oscillations are
%  phase-dominant mixed by E3/E4). Loss-of-synchronism latch (declared in FREEZE v5.1): once a method reports
%  LOSS-OF-SYNC in a record (same variant, same window length), its later windows count as LOSS-OF-SYNC.
%  Calibration split = every third record (sorted tags); test split = the rest. On the calibration split every method
%  gets its own STABLE gate at a matched false-alarm rate (5 % of STABLE windows, all variants), applied through the
%  shared decision layer with the method's own psi/eps/fD; the frozen rule is also reported as is.
%  Metrics on the test split: per-class recall, balanced accuracy, abstention rate, per-regime accuracy, paired
%  difference geo - best comparator with a record-level bootstrap CI, Tier-1 and Tier-2 verdicts.
if nargin < 2, outdir = fileparts(csvfile); end
here = fileparts(mfilename('fullpath')); addpath(fullfile(here, '..', 'e2')); opt = e2_opts();
T = readtable(csvfile, 'TextType', 'char');
T = T(~strcmp(T.class, 'n/a'), :);
% --- record truth from the verified manifest (robust parse; overrides the runner's column) ---
wd = fullfile(getenv('HOME'), 'Documents', 'MATLAB', 'vsc_lib_work'); truthmap = containers.Map('KeyType', 'char', 'ValueType', 'char');
fid = fopen(fullfile(wd, 'E6_manifest_verified.csv'), 'r'); fgetl(fid);
fdevmap = containers.Map('KeyType', 'char', 'ValueType', 'double');
while true, ln = fgetl(fid); if ~ischar(ln), break; end; c = strsplit(ln, ','); if numel(c) >= 10, truthmap(c{1}) = c{end-6}; fdevmap(c{1}) = str2double(c{end-2}); end, end; fclose(fid);
T.rec_fdev = nan(height(T), 1);
for i = 1:height(T), if isKey(truthmap, T.tag{i}), T.truth{i} = truthmap(T.tag{i}); T.rec_fdev(i) = fdevmap(T.tag{i}); end, end
T = T(~strcmp(T.truth, 'REVIEW'), :);
% --- window-level truth refinement from the plant's own P and f inside the window (declared) ---
%   STABLE/MOD/RESONANCE records: windows whose P is still ringing (STABLE) or not yet oscillating (MOD/RESONANCE) are
%   TRANSIENT and excluded; LOSS-OF-SYNC records: quiet pre-event windows are STABLE (they test the latch timing).
T.truth_rec = T.truth;
tr = strcmp(T.truth, 'STABLE') & T.P_std > 0.01; T.truth(tr) = {'TRANSIENT'};
tr = (strcmp(T.truth, 'MOD') | strcmp(T.truth, 'RESONANCE')) & T.P_std < 0.01; T.truth(tr) = {'TRANSIENT'};
tr = strcmp(T.truth, 'LOSS-OF-SYNC') & T.P_std < 0.01 & T.f_dev < 0.02; T.truth(tr) = {'STABLE'};
tr = strcmp(T.truth, 'LOSS-OF-SYNC') & startsWith(T.tag, 'gfml_E_') & (T.t0_rel + T.win_s <= 2.5); T.truth(tr) = {'STABLE'};   % E6b event records: the event is applied at 2.5 s by design; windows that end before it are pre-event
tr = strcmp(T.truth, 'LOSS-OF-SYNC') & T.rec_fdev > 0.5 & T.P_std > 0.02 & T.f_dev < 0.5 & T.P_std < 1; T.truth(tr) = {'MOD'};   % bounded oscillation BEFORE a catastrophic collapse (record ends with a frequency runaway); pole-slipping records keep LOSS
fprintf('window truth: %d STABLE, %d MOD, %d RESONANCE, %d LOSS-OF-SYNC, %d TRANSIENT (excluded) rows\n', nnz(strcmp(T.truth,'STABLE')), nnz(strcmp(T.truth,'MOD')), nnz(strcmp(T.truth,'RESONANCE')), nnz(strcmp(T.truth,'LOSS-OF-SYNC')), nnz(strcmp(T.truth,'TRANSIENT')));
T = T(~strcmp(T.truth, 'TRANSIENT'), :);
% --- latch ---
[grp, ~, gi] = unique(strcat(T.tag, '|', T.variant, '|', T.method, '|', num2str(T.win_s)), 'stable'); %#ok<ASGLU>
T.class_l = T.class;
for g = 1:max(gi)
  idx = find(gi == g); [~, o] = sort(T.t0_rel(idx)); idx = idx(o);
  k = find(strcmp(T.class(idx), 'LOSS-OF-SYNC'), 1);
  if ~isempty(k), T.class_l(idx(k:end)) = {'LOSS-OF-SYNC'}; end
end
% --- splits ---
tags = unique(T.tag); cal = tags(1:3:end); T.split = repmat({'test'}, height(T), 1); T.split(ismember(T.tag, cal)) = {'cal'};
methods = unique(T.method); classes = {'STABLE', 'MOD', 'RESONANCE', 'LOSS-OF-SYNC'};
fprintf('\n==== E6 scoring: %d records (%d calibration, %d test), %d rows ====\n', numel(tags), numel(cal), numel(tags) - numel(cal), height(T));
fprintf('calibration records: %s\n', strjoin(cal', ', '));
% --- per-method calibrated STABLE gate (5 %% false alarm on calibration STABLE windows) ---
T.class_c = T.class_l;
fprintf('\n%-11s %10s %10s\n', 'method', 'frozen abs', 'cal gate');
for m = methods'
  sel = strcmp(T.method, m{1}) & strcmp(T.split, 'cal') & strcmp(T.truth, 'STABLE') & isfinite(T.stat);
  if nnz(sel) < 10, gate = opt.abs_floor; else, gate = quantile(T.stat(sel), 0.95); end
  fprintf('%-11s %10.4f %10.4f\n', m{1}, opt.abs_floor, gate);
  rows = find(strcmp(T.method, m{1}));
  for i = rows'
    if strcmp(T.class_l{i}, 'LOSS-OF-SYNC') || ~isfinite(T.stat(i)), continue; end
    if strcmp(m{1}, 'm_pencil') && strcmp(T.class{i}, 'RESONANCE'), continue; end   % the pencil's resonance rule is not a gate on stat
    fD = T.fD(i); if strcmp(m{1}, 'tf_ls') && strcmp(T.class{i}, 'RESONANCE'), continue; end
    T.class_c{i} = e2_decide(0, T.stat(i), 0, fD, T.psi(i), T.eps(i), true, setfield(opt, 'abs_floor', gate)); %#ok<SFLD>
  end
end
% --- scoring ---
hit = @(cl, tr) (strcmp(tr, 'MOD') && any(strcmp(cl, {'MOD-T', 'MOD-MIXED', 'MOD-N'}))) || strcmp(cl, tr);
abst = @(cl) any(strcmp(cl, {'MOD-INDET', 'INVALID-CLOCK', 'INVALID'}));
res = struct();
for mode = {'class_l', 'class_c'}
  fprintf('\n==== test split, %s (%s) ====\n', mode{1}, tern(strcmp(mode{1}, 'class_l'), 'frozen rule + latch', 'per-method gate at 5 % false alarm + latch'));
  fprintf('%-11s %5s %5s %5s %5s | %6s | %5s | %s\n', 'method', 'STB', 'MOD', 'RES', 'LOS', 'balAcc', 'abst', 'per regime: clean noise distortion dist+freq gain');
  for m = methods'
    sel = strcmp(T.method, m{1}) & strcmp(T.split, 'test'); rec = zeros(1, 4); n = zeros(1, 4); na = 0;
    reg = {'clean', 'noise', 'distortion', 'distortion+frequency', 'gain'}; rh = zeros(1, 5); rn = zeros(1, 5);
    for i = find(sel)'
      cl = T.(mode{1}){i}; tr = T.truth{i}; c = find(strcmp(classes, tr)); if isempty(c), continue; end
      if abst(cl), na = na + 1; continue; end
      n(c) = n(c) + 1; h = hit(cl, tr); rec(c) = rec(c) + h;
      r = find(strcmp(reg, T.regime{i})); rn(r) = rn(r) + 1; rh(r) = rh(r) + h;
    end
    r4 = rec./max(n, 1); present = n > 0; ba = mean(r4(present));
    res.(mode{1}).(m{1}) = struct('recall', r4, 'n', n, 'balacc', ba, 'abst', na/max(nnz(sel), 1), 'regime', rh./max(rn, 1));
    fprintf('%-11s %5.2f %5.2f %5.2f %5.2f | %6.3f | %5.2f | %s\n', m{1}, r4, ba, na/max(nnz(sel), 1), sprintf('%5.2f ', rh./max(rn, 1)));
  end
end
% --- paired comparison geo vs each comparator (calibrated classes), record-level bootstrap ---
fprintf('\n==== paired difference (correct geo - correct comparator) per window, calibrated classes, test split; 95 %% CI by record bootstrap ====\n');
G = T(strcmp(T.method, 'geo_v5') & strcmp(T.split, 'test'), :);
key = @(X) arrayfun(@(i) sprintf('%s|%s|%.1f|%.2f', X.tag{i}, X.variant{i}, X.win_s(i), X.t0_rel(i)), (1:height(X))', 'UniformOutput', false);
kG = key(G); hG = arrayfun(@(i) double(hit(G.class_c{i}, G.truth{i})), 1:height(G))';
fprintf('%-11s %7s %7s %18s | %s\n', 'comparator', 'n', 'diff', '95% CI', 'per regime diff: clean noise distortion dist+freq gain');
for m = methods'
  if any(strcmp(m{1}, {'geo_v5', 'geo_v5_vi'})), continue; end
  C = T(strcmp(T.method, m{1}) & strcmp(T.split, 'test'), :); kC = key(C); [tf, loc] = ismember(kG, kC); if ~any(tf), continue; end
  hC = arrayfun(@(i) double(hit(C.class_c{i}, C.truth{i})), loc(tf)); hC = hC(:); d = hG(tf) - hC; d = d(:); tags_d = G.tag(tf); regs = G.regime(tf);
  [u, ~, ri] = unique(tags_d); nb = 2000; bs = zeros(nb, 1); rng(1);
  for b = 1:nb, pick = randi(numel(u), numel(u), 1); cnt = accumarray(pick, 1, [numel(u) 1]); wts = cnt(ri); bs(b) = sum(wts.*d)/max(sum(wts), 1); end   % record-level bootstrap (records drawn with replacement)
  ci = quantile(bs, [0.025 0.975]);
  reg = {'clean', 'noise', 'distortion', 'distortion+frequency', 'gain'}; rd = zeros(1, 5); rci = zeros(5, 2);
  for r = 1:5
    sr = strcmp(regs, reg{r}); rd(r) = mean(d(sr)); dr = d(sr); [ur, ~, rir] = unique(tags_d(sr)); bsr = zeros(nb, 1);
    for b = 1:nb, pick = randi(numel(ur), numel(ur), 1); cnt = accumarray(pick, 1, [numel(ur) 1]); wts = cnt(rir); bsr(b) = sum(wts.*dr)/max(sum(wts), 1); end
    rci(r, :) = quantile(bsr, [0.025 0.975]);
  end
  fprintf('%-11s %7d %+7.3f [%+6.3f, %+6.3f] | %s\n', m{1}, numel(d), mean(d), ci(1), ci(2), sprintf('%+6.3f ', rd));
  fprintf('%-11s per-regime 95%% CI: %s\n', '', sprintf('[%+.3f,%+.3f] ', rci.'));
end
% --- gate verdicts ---
fprintf('\n==== gate (declared in synthesis 21 section 2) ====\n');
bg = res.class_c.geo_v5.balacc; best = -Inf; bm = '';
for m = methods', if any(strcmp(m{1}, {'geo_v5', 'geo_v5_vi'})), continue; end, b = res.class_c.(m{1}).balacc; if b > best, best = b; bm = m{1}; end, end
fprintf('balanced accuracy (calibrated, test): geo_v5 %.3f ; strongest comparator %s %.3f ; difference %+.1f pp\n', bg, bm, best, 100*(bg - best));
fprintf('Tier 2 (>= 20 pp at matched false alarm): %s\n', tern(bg - best >= 0.20, 'PASS', 'not reached'));
fprintf('Tier 1 (material advantage in a pre-declared regime with CI excluding 0, no regime clearly lost): see the paired table above, regimes distortion+frequency and noise.\n');
writetable(T, fullfile(outdir, 'E6_scored.csv'));
end
function s = tern(c, a, b), if c, s = a; else, s = b; end, end
