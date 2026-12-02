function run_E8(outdir)
%RUN_E8  Battery E8 (2026-10-18): the orbit of the three-phase vector of per-phase instantaneous powers
%  p = (u_R i_R, u_S i_S, u_T i_T) (Paco's object; geo_pvec.m) and, as companions, the current vector in the frame of the
%  voltage (PowerFree projection/rejection: active and non-active components; geo_power 'V') with its two |u|-scaled
%  variants (product u i 'pow', quotient u^-1 i 'adm'), all read with the same instrument as the current orbit (frozen
%  helpers of geo_v5.1), against the frozen current reading: its current branch alone ('cur_only', no voltage at all), the
%  monitor of the paper ('geo_v5', current orbit + voltage-referenced synchronism indicators), its voltage-referenced branch
%  ('geo_v5_vi') and the unfiltered p-q comparator of E2 ('pq_raw').
%  Parts:
%    A   stiff grid synthetics (the E7 development cases with a clean or distorted voltage, ramps and offsets, short
%        windows, noise, two-tone, resonances, power factor, synthetic slips): the same truth for every orbit
%    B   weak grid synthetics (voltage = stiff source - Z_g i): how the voltage spinor moves the type read on each orbit
%    B2  grid-imposed modulation with three idealized converter behaviours (holds i, holds u^-1 i, holds u i): which
%        orbit stays invariant
%    C   VSC_Lib records with known mechanism (PLL continuation and hysteresis, voltage-loop oscillation, PLL oracle, LCL
%        resonances, GFM_L collapse and pole slipping, switched plants): classes and orientations per window
%  Writes E8_A.csv, E8_B.csv, E8_C.csv and prints the scores. Part D (held-out campaign) is run_E8_heldout.m.
if nargin < 1, outdir = pwd; end
here = fileparts(mfilename('fullpath')); addpath(here);
wd = fullfile(getenv('HOME'), 'Documents', 'MATLAB', 'vsc_lib_work');
fs = 1e4; Cab = sqrt(2/3)*[1 -1/2 -1/2; 0 sqrt(3)/2 -sqrt(3)/2]; opt = e2_opts();
methods = {'cur_only', 'geo_v5', 'geo_v5_vi', 'pvec', 'vfc', 'pow', 'adm', 'pq_raw'};
t0 = tic; fprintf('\n==== E8: per-phase power vector and voltage-frame current — %s ====\n', datestr(now));
% ================= Part A: stiff grid =================
rows = {}; G = struct('type', 'stiff', 'scr', Inf, 'pf', 0, 'conv', '', 'vdist', true);
for kind = {'none', 'AM', 'PM'}, for fm = [10 21 35], for depth = [0.05 0.1 0.28]
  if strcmp(kind{1}, 'none') && ~(fm == 10 && depth == 0.05), continue; end
  [z, w, t] = e8_synth(fs, 3, 50, 0, kind{1}, depth, fm, true, 50, 1, G);
  rows = [rows; readall(sprintf('T1 %s fm=%g d=%.2f', kind{1}, fm, depth), truthof(kind{1}), z, w, t, opt)]; %#ok<AGROW>
end, end, end
fprintf('  [%5.0f s] A/T1 done\n', toc(t0));
for kind = {'none', 'AM', 'PM'}, for ramp = [0 0.5 1.0 3.0]
  [z, w, t] = e8_synth(fs, 3, 49.5, ramp, kind{1}, 0.28, 21, true, 50, 2, G);
  rows = [rows; readall(sprintf('T2 %s 49.5Hz ramp=%.1f', kind{1}, ramp), truthof(kind{1}), z, w, t, opt)]; %#ok<AGROW>
end, end
for f1 = [48 52]
  [z, w, t] = e8_synth(fs, 3, f1, 0, 'none', 0, 21, true, 50, 2, G);
  rows = [rows; readall(sprintf('T2 none f1=%gHz', f1), 'STABLE', z, w, t, opt)]; %#ok<AGROW>
end
for ramp = [0 1.0 3.0], for seed = 1:3
  [z, w, t] = e8_synth(fs, 3, 49.5, ramp, 'none', 0, 21, true, 50, 20 + seed, G);
  m = t >= 1 & t < 1.5; rows = [rows; readall(sprintf('T2c none ramp=%.1f 0.5s #%d', ramp, seed), 'STABLE', z(m), w(m), t(m), opt)]; %#ok<AGROW>
end, end
fprintf('  [%5.0f s] A/T2 done\n', toc(t0));
for snr = [60 50 40], for kind = {'AM', 'PM'}
  [z, w, t] = e8_synth(fs, 3, 50, 0, kind{1}, 0.1, 21, true, snr, 4, G);
  rows = [rows; readall(sprintf('T6 %s d=0.1 SNR=%d', kind{1}, snr), truthof(kind{1}), z, w, t, opt)]; %#ok<AGROW>
end, end
for kind = {'AM', 'PM'}
  [z, w, t] = e8_synth(fs, 3, 50, 0, kind{1}, 0.1, 21, false, 80, 9, G); rows = [rows; readall(sprintf('T8 %s d=0.1 clean 80dB', kind{1}), truthof(kind{1}), z, w, t, opt)]; %#ok<AGROW>
  [z, w, t] = e8_synth(fs, 3, 50, 0, kind{1}, 0.1, 21, true, 80, 9, G);  rows = [rows; readall(sprintf('T8 %s d=0.1 dist 80dB', kind{1}), truthof(kind{1}), z, w, t, opt)]; %#ok<AGROW>
end
for s = [0.05 0.3 1.0]
  t = (0:1/fs:3).'; cp = s*1.44*exp(1i*65.5*pi/180); cm = s*0.75*exp(1i*(131 - 65.5)*pi/180);
  z = exp(1i*2*pi*50*t).*(1 + cp*exp(1i*2*pi*21*t) + cm*exp(-1i*2*pi*21*t)); rng(7); z = z + 1e-3*(randn(size(t)) + 1i*randn(size(t)))/sqrt(2);
  w = exp(1i*2*pi*50*t) + 1e-3*(randn(size(t)) + 1i*randn(size(t)))/sqrt(2);
  rows = [rows; readall(sprintf('T3 two-tone s=%.2f', s), 'MOD-T|MOD-MIXED', z, w, t, opt)]; %#ok<AGROW>
end
[z, w, t] = e8_synth(fs, 3, 50, 0, 'AM', 1.3, 21, false, 50, 3, G); rows = [rows; readall('T3 AM index 1.3', 'MOD-N|MOD-INDET', z, w, t, opt)];
t = (0:1/fs:3).'; rng(5); nz = 1e-3*(randn(size(t)) + 1i*randn(size(t)))/sqrt(2); w = exp(1i*2*pi*50*t) + 1e-3*(randn(size(t)) + 1i*randn(size(t)))/sqrt(2);
rows = [rows; readall('T7 1000Hz locked 3%', 'PERIODIC(declared blind spot)', exp(1i*2*pi*50*t) + 0.03*exp(1i*2*pi*1000*t) + nz, w, t, opt)];
rows = [rows; readall('T7 1000Hz growing 2/s', 'RESONANCE', exp(1i*2*pi*50*t) + 0.03*exp(2*(t - 1.5)).*exp(1i*2*pi*1000*t) + nz, w, t, opt)];
rows = [rows; readall('T7 1007Hz stationary 3%', 'RESONANCE', exp(1i*2*pi*50*t) + 0.03*exp(1i*2*pi*1007*t) + nz, w, t, opt)];
rows = [rows; readall('T7 443Hz stationary 10%', 'RESONANCE', exp(1i*2*pi*50*t) + 0.10*exp(1i*2*pi*443*t) + nz, w, t, opt)];
rows = [rows; readall('T7 1007Hz growing 2/s', 'RESONANCE', exp(1i*2*pi*50*t) + 0.03*exp(2*(t - 1.5)).*exp(1i*2*pi*1007*t) + nz, w, t, opt)];
G9 = G; G9.pf = 60;
for kind = {'AM', 'PM'}
  [z, w, t] = e8_synth(fs, 3, 50, 0, kind{1}, 0.1, 21, true, 50, 11, G9);
  rows = [rows; readall(sprintf('T9 %s d=0.1 pf60', kind{1}), truthof(kind{1}), z, w, t, opt)]; %#ok<AGROW>
end
for df = [1.0 0.5 0.2]
  t = (0:1/fs:3).'; rng(13); nz = 1e-3*(randn(size(t)) + 1i*randn(size(t)))/sqrt(2); nw = 1e-3*(randn(size(t)) + 1i*randn(size(t)))/sqrt(2);
  th = 2*pi*50*t; thi = th + 2*pi*df*t; z = exp(1i*thi) + 0.05*exp(-1i*5*thi) + 0.03*exp(1i*7*thi) + nz; w = exp(1i*th) + 0.015*exp(-1i*5*th) + 0.01*exp(1i*7*th) + nw;
  if df >= 0.5, tr = 'LOSS-OF-SYNC'; else, tr = 'LOSS-OF-SYNC|MOD-T|MOD-INDET(slip below the window resolution)'; end
  rows = [rows; readall(sprintf('T10 slip df=%.1fHz', df), tr, z, w, t, opt)]; %#ok<AGROW>
end
fprintf('  [%5.0f s] A done\n', toc(t0));
TA = totable(rows); writetable(TA, fullfile(outdir, 'E8_A.csv'));
printtable(TA, 'A: stiff grid synthetics');
fprintf('\n==== A scores: correct / non-abstained (abstentions) over the scored cases (periodic blind spot and T2c excluded) ====\n');
for mth = methods
  sel = strcmp(TA.method, mth{1}) & ~startsWith(TA.truth, 'PERIODIC') & ~startsWith(TA.case, 'T2c');
  [h, n, a] = score(TA, sel); fprintf('%-10s all: %3d/%-3d (abst %d)', mth{1}, h, n, a);
  sel2 = sel & ~startsWith(TA.case, 'T10'); [h2, n2, a2] = score(TA, sel2); fprintf(' | without the synthetic slips: %3d/%-3d (abst %d)', h2, n2, a2);
  sel3 = strcmp(TA.method, mth{1}) & startsWith(TA.case, 'T2c'); [h3, n3, a3] = score(TA, sel3); fprintf(' | 0.5 s stable ramp windows: %d/%d (abst %d)\n', h3, n3, a3);
end
fprintf('\n==== A floors on the stable distorted synthetic (T1 none) and the 80 dB clean/dist pair (immunity 1-|P|) ====\n');
for mth = methods
  i = find(strcmp(TA.method, mth{1}) & startsWith(TA.case, 'T1 none'), 1);
  fprintf('%-10s T1 none: defect %.4f floor %.4f class %-12s', mth{1}, TA.defect(i), TA.floor(i), TA.class{i});
  for cs = {'T8 AM d=0.1 clean 80dB', 'T8 AM d=0.1 dist 80dB', 'T8 PM d=0.1 clean 80dB', 'T8 PM d=0.1 dist 80dB'}
    j = find(strcmp(TA.method, mth{1}) & strcmp(TA.case, cs{1}), 1); fprintf(' | %s P=%+.3f psi=%4.1f', strrep(cs{1}, ' d=0.1', ''), TA.P(j), TA.psi(j));
  end
  fprintf('\n');
end
fprintf('\n==== A: the per-phase power vector on the pure cases: share of the chord along n (total power) and the composition identity ====\n');
for cs = {'T1 AM fm=21 d=0.10', 'T1 PM fm=21 d=0.10', 'T9 AM d=0.1 pf60', 'T9 PM d=0.1 pf60', 'T7 1007Hz stationary 3%', 'T10 slip df=1.0Hz', 'T2c none ramp=1.0 0.5s #1'}
  i = find(strcmp(TA.method, 'pvec') & strcmp(TA.case, cs{1}), 1); if isempty(i), continue; end
  fprintf('%-28s class %-12s P=%+.3f psi=%5.1f eps=%.2f defect=%.4f share_n=%.2f rho_p=%.2f swing=%.2f | %s\n', cs{1}, TA.class{i}, TA.P(i), TA.psi(i), TA.eps(i), TA.defect(i), TA.share_n(i), TA.rho(i), TA.na_over_a(i), TA.note{i});
end
% ================= Part B: weak grid =================
rows = {};
for scr = [10 3 1.5], for kind = {'AM', 'PM'}, for fm = [10 21 35]
  Gw = struct('type', 'weak', 'scr', scr, 'pf', 0, 'conv', '', 'vdist', true);
  [z, w, t] = e8_synth(fs, 3, 50, 0, kind{1}, 0.1, fm, true, 50, 31, Gw);
  rows = [rows; readall(sprintf('B %s fm=%g SCR=%g', kind{1}, fm, scr), truthof(kind{1}), z, w, t, opt)]; %#ok<AGROW>
end, end, end
for scr = [3 1.5]
  Gw = struct('type', 'weak', 'scr', scr, 'pf', 0, 'conv', '', 'vdist', true);
  [z, w, t] = e8_synth(fs, 3, 50, 0, 'none', 0, 21, true, 50, 31, Gw); rows = [rows; readall(sprintf('B none SCR=%g', scr), 'STABLE', z, w, t, opt)]; %#ok<AGROW>
end
for kind = {'AM', 'PM'}, for conv = {'current', 'admittance', 'power'}
  Gi = struct('type', 'imposed', 'scr', Inf, 'pf', 30, 'conv', conv{1}, 'vdist', true);
  [z, w, t] = e8_synth(fs, 3, 50, 0, kind{1}, 0.1, 21, true, 50, 41, Gi);
  rows = [rows; readall(sprintf('B2 grid-%s conv=%s', kind{1}, conv{1}), 'see note', z, w, t, opt)]; %#ok<AGROW>
end, end
TB = totable(rows); writetable(TB, fullfile(outdir, 'E8_B.csv'));
printtable(TB, 'B: weak grid and grid-imposed modulation');
fprintf('\n==== B: type read on each orbit (psi, deg; 0 = radial / amplitude, 90 = angular / phase), share of the p-vector chord along n, and the voltage''s own modulation ====\n');
fprintf('%-24s | %6s %6s %6s %6s %6s | %7s | %6s %6s %7s | %-10s %-10s %-10s %-10s %-10s | %s\n', 'case', 'psi_i', 'psi_p', 'psi_V', 'psi_M', 'psi_Y', 'share_n', 'psi_u', 'def_u', 'def_u/i', 'class_i', 'class_p', 'class_V', 'class_M', 'class_Y', 'first order for AM: tan(psi_V) = X_g');
cases = unique(TB.case, 'stable');
for k = 1:numel(cases)
  ii = @(mth) find(strcmp(TB.case, cases{k}) & strcmp(TB.method, mth), 1);
  ig = ii('geo_v5'); ip = ii('pvec'); iv = ii('vfc'); im = ii('pow'); iy = ii('adm');
  pred = ''; tok = regexp(cases{k}, 'SCR=([\d.]+)', 'tokens'); if ~isempty(tok) && contains(cases{k}, 'AM'), X = 1/str2double(tok{1}{1}); pred = sprintf('atan(%.2f) = %.1f deg', X, atand(X)); end
  fprintf('%-24s | %6.1f %6.1f %6.1f %6.1f %6.1f | %7.2f | %6.1f %6.4f %7.2f | %-10s %-10s %-10s %-10s %-10s | %s\n', cases{k}, TB.psi(ig), TB.psi(ip), TB.psi(iv), TB.psi(im), TB.psi(iy), TB.share_n(ip), TB.psi_u(iv), TB.defect_u(iv), TB.defect_u(iv)/max(TB.defect_i(iv), eps), TB.class{ig}, TB.class{ip}, TB.class{iv}, TB.class{im}, TB.class{iy}, pred);
end
fprintf('  [%5.0f s] B done\n', toc(t0));
% ================= Part C: records with known mechanism =================
rows = {};
E = load(fullfile(wd, 'e1b_cases.mat')); R = E.R;
C3 = load(fullfile(wd, 'capture03.mat'));
G2 = load(fullfile(wd, 'gfl_sustained_v2.mat'));
recs = {};
for nm = {'stable', 'N5k', 'N8k'}
  k = find(strcmp({R.name}, nm{1}), 1); tr = 'RESONANCE'; if strcmp(nm{1}, 'stable'), tr = 'STABLE'; end
  recs(end+1, :) = {sprintf('%s(GFM_CC avg)', nm{1}), tr, R(k).tI(:), R(k).IG, R(k).tV(:), R(k).VG, 'LCL current loop'}; %#ok<AGROW>
end
recs(end+1, :) = {'torus_v2(GFL 10 s)', 'MOD', G2.t_IG(:), G2.IG, G2.t_VM(:), G2.VM, 'PLL (oracle-verified)'};
for k = 1:numel(C3.runs)
  Rk = C3.runs(k).R;
  if any(strcmp(Rk.tag, {'A_SCR1.00', 'A_SCR0.60', 'A_SCR0.50', 'B_th0.9'}))
    tr = 'LOSS-OF-SYNC'; if any(strcmp(Rk.tag, {'A_SCR1.00', 'B_th0.9'})), tr = 'STABLE'; end
    recs(end+1, :) = {sprintf('%s(GFM_L)', Rk.tag), tr, Rk.t(:), Rk.Ig, Rk.t(:), Rk.Vg, 'GFM_L power step / phase jump'}; %#ok<AGROW>
  end
end
e3list = {'showcase30', 'MOD', 'PLL 21 Hz'; 'cont_wn220', 'MOD', 'PLL'; 'cont_wn300', 'MOD', 'PLL'; 'cont_wn320', 'MOD', 'PLL'; 'cont_wn340', 'STABLE|MOD-T', 'PLL, small transient'; 'cont_wn360', 'STABLE', 'PLL stable'; ...
          'cont_wn200', 'LOSS-OF-SYNC', 'PLL collapse'; 'hyst_at340', 'MOD', 'PLL limit cycle coexisting'; 'hyst_at360', 'MOD', 'PLL limit cycle coexisting'; ...
          'e4x_wV_0250', 'MOD', 'voltage loop 28 Hz (via PLL)'; 'e4x_wV_0300', 'MOD', 'voltage loop 27 Hz (via PLL)'; 'wV_0400', 'LOSS-OF-SYNC', 'voltage loop collapse'; ...
          'wP_200', 'STABLE', 'power loop'; 'e4x_Qmode_wP_200', 'LOSS-OF-SYNC', 'Q mode, limiter'; 'e4x_wni_60', 'STABLE', 'slow current loop'; ...
          'oracle_wn240', 'STABLE', 'ideal PLL angle'; 'oracle_wV300', 'STABLE', 'ideal PLL angle'};
for k = 1:size(e3list, 1)
  fn = fullfile(wd, ['e3c_' e3list{k, 1} '.mat']); if ~exist(fn, 'file'), fprintf('  missing %s\n', fn); continue; end
  S = load(fn); recs(end+1, :) = {sprintf('%s(GFL)', e3list{k, 1}), e3list{k, 2}, S.t(:), S.IG, S.t(:), S.VM, e3list{k, 3}}; %#ok<AGROW>
end
e5list = {'gfl_swd_sync_showcase', 'MOD', 'VM', 'PLL, switched bridge'; 'gfmcc_N5k_sync', 'RESONANCE', 'VG', 'LCL, switched'; 'gfmcc_stable_sync', 'STABLE', 'VG', 'switched, stable'};
for k = 1:size(e5list, 1)
  fn = fullfile(wd, ['e5c_' e5list{k, 1} '.mat']); if ~exist(fn, 'file'), fprintf('  missing %s\n', fn); continue; end
  S = load(fn); recs(end+1, :) = {sprintf('%s(sw)', e5list{k, 1}), e5list{k, 2}, S.t(:), S.IG, S.t(:), S.(e5list{k, 3}), e5list{k, 4}}; %#ok<AGROW>
end
for tg = {'gfml_E_A_SCR0.55', 'gfml_E_B_th0.9', 'gfl_osc_L05_wn240_wV270'}
  fn = fullfile(wd, ['e6c_' tg{1} '.mat']); if ~exist(fn, 'file'), continue; end
  S = load(fn); tr = 'LOSS-OF-SYNC(after 2.5 s)'; if contains(tg{1}, 'th0.9'), tr = 'STABLE'; elseif contains(tg{1}, 'osc'), tr = 'MOD'; end
  recs(end+1, :) = {sprintf('%s(held-out)', tg{1}), tr, S.t(:), S.IG, S.t(:), S.VM, 'GFM_L pole slipping / phase jump / GFL voltage loop'}; %#ok<AGROW>
end
for r = 1:size(recs, 1)
  tI = recs{r, 3}; IG = recs{r, 4}; tV = recs{r, 5}; VG = recs{r, 6};
  if size(IG, 2) ~= 3 && size(IG, 1) == 3, IG = IG.'; end; if size(VG, 2) ~= 3 && size(VG, 1) == 3, VG = VG.'; end
  tu = (max(tI(1), tV(1)):1/fs:min(tI(end), tV(end))).'; IGu = interp1(tI, IG, tu, 'linear'); VGu = interp1(tV, VG, tu, 'linear');
  ab = (Cab*IGu.').'; z = ab(:, 1) + 1i*ab(:, 2); abv = (Cab*VGu.').'; w = abv(:, 1) + 1i*abv(:, 2);
  W = 1.5; starts = tu(1) + 1:1.0:tu(end) - W; if numel(starts) > 4, starts = starts(round(linspace(1, numel(starts), 4))); end
  for ws = starts
    m = tu >= ws & tu < ws + W;
    rr = readall(sprintf('%s t=%.1f', recs{r, 1}, ws), recs{r, 2}, z(m), w(m), tu(m), opt);
    for i = 1:size(rr, 1), rr{i, end} = [recs{r, 7} '; ' rr{i, end}]; end
    rows = [rows; rr]; %#ok<AGROW>
  end
  fprintf('  [%5.0f s] C %s\n', toc(t0), recs{r, 1});
end
TC = totable(rows); writetable(TC, fullfile(outdir, 'E8_C.csv'));
printtable(TC, 'C: VSC_Lib records with known mechanism');
fprintf('\n==== C: per window, classes of the eight readings; orientation of the p-vector and of the current in the voltage frame ====\n');
fprintf('%-34s %-14s | %-10s %-10s %-10s %-10s %-10s %-10s %-10s %-8s | %5s %5s %5s %5s %5s %5s %5s %5s %6s | %s\n', 'window', 'truth', 'cur_only', 'geo_v5', 'geo_v5_vi', 'pvec', 'vfc', 'pow', 'adm', 'pq_raw', 'psi_i', 'psi_p', 'shr_n', 'rho_p', 'psi_V', 'psian', 'na/a', 'rho_V', 'defu/i', 'mechanism');
cases = unique(TC.case, 'stable');
for k = 1:numel(cases)
  ii = @(mth) find(strcmp(TC.case, cases{k}) & strcmp(TC.method, mth), 1);
  ip = ii('pvec'); iv = ii('vfc'); ig = ii('geo_v5');
  fprintf('%-34s %-14s | %-10s %-10s %-10s %-10s %-10s %-10s %-10s %-8s | %5.1f %5.1f %5.2f %5.2f %5.1f %5.1f %5.2f %5.2f %6.2f | %s\n', cases{k}, TC.truth{ii('cur_only')}(1:min(14, end)), TC.class{ii('cur_only')}, TC.class{ig}, TC.class{ii('geo_v5_vi')}, TC.class{ip}, TC.class{iv}, TC.class{ii('pow')}, TC.class{ii('adm')}, TC.class{ii('pq_raw')}, ...
    TC.psi(ig), TC.psi(ip), TC.share_n(ip), TC.rho(ip), TC.psi(iv), TC.psi_an(iv), TC.na_over_a(iv), TC.rho(iv), TC.defect_u(iv)/max(TC.defect_i(iv), eps), strtok(TC.note{iv}, ';'));
end
fprintf('\n==== C scores: correct / non-abstained (abstentions), per reading; truth per record (LOSS records: every window counted, no latch) ====\n');
for mth = methods
  sel = strcmp(TC.method, mth{1}); [h, n, a] = score(TC, sel); fprintf('%-10s all: %3d/%-3d (abst %d)', mth{1}, h, n, a);
  sel2 = sel & ~contains(TC.truth, 'LOSS'); [h2, n2, a2] = score(TC, sel2); fprintf(' | without LOSS records: %3d/%-3d (abst %d)\n', h2, n2, a2);
end
fprintf('\n==== end E8 (%.0f s) ====\n', toc(t0));
end

% ---------------------------------------------------------------------------------------------------------------------
function rows = readall(name, truth, z, w, t, opt)
rows = {};
c = geo_v5(z, w, t, opt);
if isempty(c.fD), c.fD = NaN; end; if isempty(c.fDvi), c.fDvi = NaN; end
cl_cur = e2_decide(0, c.defect, c.floor, c.fD, c.psi, c.eps, c.clock_valid, opt);
rows(end+1, :) = {name, truth, 'cur_only', cl_cur, c.P, c.psi, c.eps, c.defect, c.floor, c.fD, 0, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, c.tau2, sprintf('clock %s', c.clock_reason)};
rows(end+1, :) = {name, truth, 'geo_v5', c.class, c.P, c.psi, c.eps, c.defect, c.floor, c.fD, c.slips, NaN, NaN, c.rho_lock, NaN, NaN, NaN, NaN, NaN, c.tau2, sprintf('lost=%d', c.lost)};
rows(end+1, :) = {name, truth, 'geo_v5_vi', c.classvi, c.Pvi, c.psivi, c.epsvi, c.defvi, c.floorvi, c.fDvi, c.slips, NaN, NaN, c.rho_lock, NaN, NaN, NaN, NaN, NaN, NaN, ''};
p = geo_pvec(z, w, t, opt);
rows(end+1, :) = {name, truth, 'pvec', p.class, p.P, p.psi, p.eps, p.defect, p.floor, p.fD, p.slips, NaN, p.Pbar_swing, p.rho_p, p.psi_u, p.defect_u, p.psi_i, p.defect_i, p.share_n, p.tau2, sprintf('ident %.1e; swing %.2f (plane rms %.2f, Pmean %.2f); clock %s', p.ident_err, p.Pbar_swing, p.r_plane, p.p_mean, p.clock_reason)};
for md = {'V', 'M', 'Y'}
  g = geo_power(z, w, t, opt, md{1});
  switch md{1}, case 'V', nm = 'vfc'; case 'M', nm = 'pow'; otherwise, nm = 'adm'; end
  rows(end+1, :) = {name, truth, nm, g.class, g.P, g.psi, g.eps, g.defect, g.floor, g.fD, g.slips, g.psi_an, g.na_over_a, g.rho, g.psi_u, g.defect_u, g.psi_i, g.defect_i, NaN, g.tau2, sprintf('ident %.1e; clock %s', g.ident_err, g.clock_reason)}; %#ok<AGROW>
end
q = cmp_pq(z, w, t, opt);
rows(end+1, :) = {name, truth, 'pq_raw', q.class, NaN, NaN, NaN, q.defect, q.floor, q.fD, 0, NaN, q.q_over_p, NaN, NaN, NaN, NaN, NaN, NaN, NaN, ''};
end

function T = totable(rows)
T = cell2table(rows, 'VariableNames', {'case', 'truth', 'method', 'class', 'P', 'psi', 'eps', 'defect', 'floor', 'fD', 'slips', 'psi_an', 'na_over_a', 'rho', 'psi_u', 'defect_u', 'psi_i', 'defect_i', 'share_n', 'tau2', 'note'});
end

function printtable(T, title)
fprintf('\n==== %s ====\n%-30s %-20s | %-10s %-13s %6s %5s %4s %8s %8s %7s %3s | %5s %5s %5s %5s | %s\n', title, 'case', 'truth', 'method', 'class', 'P', 'psi', 'eps', 'defect', 'floor', 'fD', 'sl', 'psian', 'na/a', 'rho', 'shr_n', 'note');
for i = 1:height(T)
  fprintf('%-30s %-20s | %-10s %-13s %+6.2f %5.1f %4.2f %8.4f %8.4f %7.1f %3d | %5.1f %5.2f %5.2f %5.2f | %s\n', T.case{i}, T.truth{i}(1:min(20, end)), T.method{i}, T.class{i}, T.P(i), T.psi(i), T.eps(i), T.defect(i), T.floor(i), T.fD(i), T.slips(i), T.psi_an(i), T.na_over_a(i), T.rho(i), T.share_n(i), T.note{i});
end
end

function [hit, n, abst] = score(T, sel)
hit = 0; n = 0; abst = 0;
for i = find(sel).'
  cl = T.class{i}; if strcmp(cl, 'n/a') || strcmp(T.truth{i}, 'see note'), continue; end
  alts = strsplit(regexprep(T.truth{i}, '\(.*\)', ''), '|');
  if any(strcmp(cl, {'INVALID-CLOCK', 'MOD-INDET', 'INVALID'})) && ~any(strcmp(cl, alts)), abst = abst + 1; continue; end
  ok = any(strcmp(cl, alts)) || (any(strcmp('MOD', alts)) && startsWith(cl, 'MOD') && ~strcmp(cl, 'MOD-INDET')) || (any(strcmp('MOD', alts)) && any(strcmp(cl, {'MOD-P', 'MOD-Q', 'MOD-PQ'}))) ...
       || (any(startsWith(alts, 'MOD-')) && any(strcmp(cl, {'MOD-P', 'MOD-Q', 'MOD-PQ'})));   % the p-q comparator has its own subtype taxonomy: any MOD counts for a MOD truth
  n = n + 1; hit = hit + ok;
end
end

function tr = truthof(kind)
switch kind, case 'none', tr = 'STABLE'; case 'AM', tr = 'MOD-N'; case 'PM', tr = 'MOD-T'; end
end
