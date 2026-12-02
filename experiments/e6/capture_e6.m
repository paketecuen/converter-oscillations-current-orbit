function capture_e6()
%CAPTURE_E6  Held-out campaign: NEW operating points on the three third-party plants (never used in development):
%  GFL_test (averaged, new cells and P0 values, voltage-loop cells), GFM_CC (averaged and Detailed, new wn_CC, async carrier
%  2070 Hz), GFM_L_Filter (new SCR values and phase jumps). The truth label is assigned HERE from the knob class and verified
%  by flags computed from the simulation's own P, f and |Ig| (last 2 s), before any pipeline sees the record. Saves
%  e6c_<plant>_<tag>.mat (10 kS/s acquisition after FIR anti-alias) and appends to E6_manifest.csv. Models never saved.
wd = fullfile(getenv('HOME'), 'Documents', 'MATLAB', 'vsc_lib_work');
man = fullfile(wd, 'E6_manifest.csv');
if ~exist(man, 'file'), fid = fopen(man, 'w'); fprintf(fid, 'tag,plant,truth_knob,Lg_mH,wn_PLL,w_V,P0,wn_CC,bridge,fpwm,SCR,event,StopTime,P_mean,P_std,f_dev,Ig_max,flag\n'); fclose(fid); end
T0 = tic;
try, gfl(wd, man, T0); catch ME, fprintf('GFL block failed: %s\n', getReport(ME, 'basic', 'hyperlinks', 'off')); end
try, gfmcc(wd, man, T0); catch ME, fprintf('GFM_CC block failed: %s\n', getReport(ME, 'basic', 'hyperlinks', 'off')); end
try, gfml(wd, man, T0); catch ME, fprintf('GFM_L block failed: %s\n', getReport(ME, 'basic', 'hyperlinks', 'off')); end
fprintf('E6 CAPTURE DONE in %.0f s\n', toc(T0));
end

function S = acq(out, vars, names)
% resample every logged signal on the first signal's time grid, then FIR-decimate to 10 kS/s
S = struct(); t = out.(vars{1}).Time(:); fs0 = 1/median(diff(t)); fs = 1e4;
for k = 1:numel(vars)
  ts = out.(vars{k}); tk = ts.Time(:); d = squeeze(ts.Data); if size(d, 1) ~= numel(tk), d = d.'; end
  [tk, iu] = unique(tk); d = d(iu, :);
  if abs(fs0 - round(fs0)) < 1e-6 && numel(tk) == numel(t) && all(abs(tk - t) < 1e-9)
    du = d;
  else
    tu = (t(1):1/1e5:t(end)).'; du = interp1(tk, d, tu, 'linear'); t = tu; fs0 = 1e5;   % variable-step logs -> 100 kS/s
  end
  q = round(fs0/fs); S.(names{k}) = resample(du, 1, q);
end
S.t = t(1) + (0:size(S.(names{1}), 1) - 1).'/fs; S.fs = fs; S.fs_solver = fs0;
end

function [flag, Pm, Ps, fdev, Igm] = verify(S, truth, P0)
m = S.t > S.t(end) - 2; P = S.PP(m); F = S.FF(m); Igm = max(max(abs(S.IG(m, :)))); Pm = mean(P); Ps = std(P); fdev = max(abs(F - 1));
switch truth
  case 'STABLE',       ok = Ps < 0.01 && fdev < 0.02;
  case 'MOD',          ok = Ps > 0.02 && fdev < 0.5 && Igm < 3;
  case 'RESONANCE',    ok = Ps > 0.02 && fdev < 0.5;
  case 'LOSS-OF-SYNC', ok = fdev > 0.5 || (Pm < 0.5*P0 && Igm > 2);
  otherwise, ok = true;
end
if ok, flag = 'verified'; else, flag = 'CHECK'; end
end

function logrow(man, tag, plant, truth, Lg, wn, wV, P0, wnCC, bridge, fpwm, SCR, event, stopT, Pm, Ps, fdev, Igm, flag, T0)
fid = fopen(man, 'a'); fprintf(fid, '%s,%s,%s,%g,%g,%g,%g,%g,%s,%g,%g,%s,%g,%.4f,%.4f,%.4f,%.3f,%s\n', tag, plant, truth, Lg, wn, wV, P0, wnCC, bridge, fpwm, SCR, event, stopT, Pm, Ps, fdev, Igm, flag); fclose(fid);
fprintf('[%6.0f s] %-28s %-13s P=%.3f std=%.4f fdev=%.3f Igmax=%.2f  %s\n', toc(T0), tag, truth, Pm, Ps, fdev, Igm, flag);
end

% ======================= GFL_test =======================
function gfl(wd, man, T0)
assignin('base', 'fn', 50); assignin('base', 'Sn', 1e6); assignin('base', 'Pn', 1e6); assignin('base', 'Udcn', 1500); assignin('base', 'Ts', 20e-6);
repo = fullfile(getenv('HOME'), 'Documents', 'MATLAB', 'VSC_Lib', 'R2021a'); addpath(genpath(fullfile(repo, 'Library')));
exdir = fullfile(repo, 'Examples', '2-Level', 'GFL', 'L-filter'); addpath(exdir); cd(exdir);
mdl = 'GFL_test'; if bdIsLoaded(mdl), bdclose(mdl); end; load_system(fullfile(exdir, [mdl '.slx']));
vsc = find_system(mdl, 'SearchDepth', 1, 'MaskType', 'VSC'); vsc = vsc{1};
br = find_system(mdl, 'LookUnderMasks', 'all', 'MaskType', 'Three-Phase Series RLC Branch'); br = br{1};
bs0 = find_system(mdl, 'SearchDepth', 1, 'BlockType', 'BusSelector'); bs0 = bs0{1};
src = get_param(get_param(get_param(bs0, 'PortHandles').Inport(1), 'Line'), 'SrcPortHandle');
sigs = {'Vm.abc_pu', 'Ig.abc_pu', 'P', 'Q', 'f'}; vars = {'VM', 'IG', 'PP', 'QQ', 'FF'};
mybs = add_block('simulink/Signal Routing/Bus Selector', [mdl '/E6BS'], 'OutputSignals', strjoin(sigs, ','));
mp = get_param(mybs, 'PortHandles'); add_line(mdl, src, mp.Inport(1), 'autorouting', 'on');
for j = 1:numel(vars), tw = add_block('simulink/Sinks/To Workspace', [mdl '/e6tw_' vars{j}], 'VariableName', vars{j}, 'SaveFormat', 'Timeseries', 'SampleTime', '-1'); add_line(mdl, mp.Outport(j), get_param(tw, 'PortHandles').Inport(1), 'autorouting', 'on'); end
set_param(mdl, 'ReturnWorkspaceOutputs', 'on');
%          tag                truth           Lg(mH)  wn    wV   P0   stop
cells = {'stab_L05_wn300_P05', 'STABLE',        0.5,  300,  50, 0.5, 5;
         'stab_L06_wn240_P08', 'STABLE',        0.6,  240,  50, 0.8, 5;
         'stab_L07_wn360_P02', 'STABLE',        0.7,  360,  50, 0.2, 5;
         'stab_L04_wn180_P05', 'STABLE',        0.4,  180,  50, 0.5, 5;
         'stab_L05_wn240_wV150','STABLE',       0.5,  240, 150, 0.2, 5;
         'osc_L09_wn360_P02',  'MOD',           0.9,  360,  50, 0.2, 8;
         'osc_L085_wn280_P02', 'MOD',           0.85, 280,  50, 0.2, 8;
         'osc_L075_wn230_P02', 'MOD',           0.75, 230,  50, 0.2, 8;
         'osc_L08_wn260_P05',  'MOD',           0.8,  260,  50, 0.5, 8;
         'osc_L05_wn240_wV270','MOD',           0.5,  240, 270, 0.2, 8;
         'osc_L05_wn240_wV290_P05','MOD',       0.5,  240, 290, 0.5, 8;
         'col_L09_wn240_P02',  'LOSS-OF-SYNC',  0.9,  240,  50, 0.2, 6;
         'col_L10_wn300_P02',  'LOSS-OF-SYNC',  1.0,  300,  50, 0.2, 6;
         'col_L05_wn240_wV380','LOSS-OF-SYNC',  0.5,  240, 380, 0.2, 6;
         'col_L08_wn200_P05',  'LOSS-OF-SYNC',  0.8,  200,  50, 0.5, 6};
for k = 1:size(cells, 1)
  tag = cells{k, 1}; truth = cells{k, 2}; Lg = cells{k, 3}*1e-3; wn = cells{k, 4}; wV = cells{k, 5}; P0 = cells{k, 6}; stopT = cells{k, 7};
  set_param(br, 'Inductance', num2str(Lg)); set_param(vsc, 'wn_PLL', num2str(wn)); set_param(vsc, 'w_V', num2str(wV)); set_param(vsc, 'P0', num2str(P0)); set_param(mdl, 'StopTime', num2str(stopT));
  try
    out = sim(mdl); S = acq(out, vars, vars);
    [flag, Pm, Ps, fdev, Igm] = verify(S, truth, P0);
    S.info = struct('tag', ['gfl_' tag], 'plant', 'GFL_test averaged, Ts 20 us', 'truth_knob', truth, 'Lg', Lg, 'wn_PLL', wn, 'w_V', wV, 'P0', P0, 'StopTime', stopT, 'flag', flag, 'Imax_pu', 5);
    save(fullfile(wd, ['e6c_gfl_' tag '.mat']), '-struct', 'S', '-v7.3');
    logrow(man, ['gfl_' tag], 'GFL_test', truth, Lg*1e3, wn, wV, P0, NaN, 'average', NaN, NaN, 'init', stopT, Pm, Ps, fdev, Igm, flag, T0);
  catch ME, fprintf('[%6.0f s] gfl %s FAILED: %s\n', toc(T0), tag, getReport(ME, 'basic', 'hyperlinks', 'off')); end
end
bdclose(mdl);
end

% ======================= GFM_CC =======================
function gfmcc(wd, man, T0)
assignin('base', 'fn', 50); assignin('base', 'Sn', 1e6); assignin('base', 'Pn', 1e6); assignin('base', 'Udcn', 1500); assignin('base', 'Ts', 20e-6);
repo = fullfile(getenv('HOME'), 'Documents', 'MATLAB', 'VSC_Lib', 'R2021a'); addpath(genpath(fullfile(repo, 'Library')));
exdir = fullfile(repo, 'Examples', '2-Level', 'GFM', 'LCL-filter'); addpath(exdir); cd(exdir);
mdl = 'GFM_CC'; if bdIsLoaded(mdl), bdclose(mdl); end; load_system(fullfile(exdir, [mdl '.slx'])); set_param(mdl, 'InitFcn', '');
vsc = find_system(mdl, 'SearchDepth', 1, 'MaskType', 'VSC'); vsc = vsc{1};
bs0 = find_system(mdl, 'SearchDepth', 1, 'BlockType', 'BusSelector'); bs0 = bs0{1};
src = get_param(get_param(get_param(bs0, 'PortHandles').Inport(1), 'Line'), 'SrcPortHandle');
sigs = {'Vg.abc_pu', 'Ig.abc_pu', 'P', 'Q', 'f'}; vars = {'VG', 'IG', 'PP', 'QQ', 'FF'}; names = {'VM', 'IG', 'PP', 'QQ', 'FF'};
mybs = add_block('simulink/Signal Routing/Bus Selector', [mdl '/E6BS'], 'OutputSignals', strjoin(sigs, ','));
mp = get_param(mybs, 'PortHandles'); add_line(mdl, src, mp.Inport(1), 'autorouting', 'on');
for j = 1:numel(vars), tw = add_block('simulink/Sinks/To Workspace', [mdl '/e6tw_' vars{j}], 'VariableName', vars{j}, 'SaveFormat', 'Timeseries', 'SampleTime', '-1'); add_line(mdl, mp.Outport(j), get_param(tw, 'PortHandles').Inport(1), 'autorouting', 'on'); end
set_param(mdl, 'StopTime', '4', 'ReturnWorkspaceOutputs', 'on');
%          tag              truth        wn_CC  bridge     fpwm
cases = {'avg_wn3000',     'STABLE',     3000, 'Average (no switches)', 2000;
         'avg_wn4000',     'STABLE',     4000, 'Average (no switches)', 2000;
         'avg_wn6500',     'RESONANCE',  6500, 'Average (no switches)', 2000;
         'avg_wn9000',     'RESONANCE',  9000, 'Average (no switches)', 2000;
         'det_wn4000_sync','STABLE',     4000, 'Detailed (switches included)', 2000;
         'det_wn3000_async','STABLE',    3000, 'Detailed (switches included)', 2070;
         'det_wn6500_sync','RESONANCE',  6500, 'Detailed (switches included)', 2000;
         'det_wn9000_async','RESONANCE', 9000, 'Detailed (switches included)', 2070};
for k = 1:size(cases, 1)
  tag = cases{k, 1}; truth = cases{k, 2}; wnCC = cases{k, 3}; bridge = cases{k, 4}; fpwm = cases{k, 5};
  set_param(vsc, 'wn_CC', num2str(wnCC), 'bridge_type', bridge, 'fpwm', num2str(fpwm));
  try
    out = sim(mdl); S = acq(out, vars, names);
    [flag, Pm, Ps, fdev, Igm] = verify(S, truth, 0.5);
    S.info = struct('tag', ['gfmcc_' tag], 'plant', ['GFM_CC ' bridge], 'truth_knob', truth, 'wn_CC', wnCC, 'bridge', bridge, 'fpwm', fpwm, 'StopTime', 4, 'flag', flag);
    save(fullfile(wd, ['e6c_gfmcc_' tag '.mat']), '-struct', 'S', '-v7.3');
    logrow(man, ['gfmcc_' tag], 'GFM_CC', truth, NaN, NaN, NaN, 0.5, wnCC, strtok(bridge), fpwm, NaN, 'init', 4, Pm, Ps, fdev, Igm, flag, T0);
  catch ME, fprintf('[%6.0f s] gfmcc %s FAILED: %s\n', toc(T0), tag, getReport(ME, 'basic', 'hyperlinks', 'off')); end
end
bdclose(mdl);
end

% ======================= GFM_L_Filter =======================
function gfml(wd, man, T0)
repo = fullfile(getenv('HOME'), 'Documents', 'MATLAB', 'VSC_Lib', 'R2021a'); addpath(genpath(fullfile(repo, 'Library')));
exdir = fullfile(repo, 'Examples', '2-Level', 'GFM', 'L-Filter'); addpath(exdir); cd(exdir);
mdl = 'GFM_L_Filter'; if bdIsLoaded(mdl), bdclose(mdl); end; load_system(fullfile(exdir, [mdl '.slx']));
Ug = evalin('base', 'Ug'); Sb = evalin('base', 'GRD00_Sb'); wb = evalin('base', 'wb'); Zb = Ug^2/Sb; Ibpk = Sb/(sqrt(3)*Ug)*sqrt(2);
set_param(mdl, 'InitFcn', '');
add_block('simulink/Signal Routing/From', [mdl '/e6f'], 'GotoTag', 'm_VSC01');
add_block('simulink/Signal Routing/Bus Selector', [mdl '/e6bs'], 'OutputSignals', 'Vg.abc,Ig.abc,P,Q,f');
add_line(mdl, 'e6f/1', 'e6bs/1', 'autorouting', 'on');
nm = {'VG', 'IG', 'PP', 'QQ', 'FF'};
for k = 1:5, add_block('simulink/Sinks/To Workspace', [mdl '/e6tw' nm{k}], 'VariableName', nm{k}, 'SaveFormat', 'Timeseries', 'SampleTime', '-1'); add_line(mdl, sprintf('e6bs/%d', k), sprintf('e6tw%s/1', nm{k}), 'autorouting', 'on'); end
brk = find_system(mdl, 'LookUnderMasks', 'all', 'MaskType', 'Three-Phase Breaker'); set_param(brk{1}, 'SwitchTimes', '100');
br = find_system(mdl, 'LookUnderMasks', 'all', 'MaskType', 'Three-Phase Series RLC Branch'); brn = br{1};
set_param(mdl, 'ReturnWorkspaceOutputs', 'on');
setSCR = @(s) set_param(brn, 'Inductance', num2str((1/s)*Zb/wb), 'Resistance', num2str((1/s/10)*Zb));
names = {'VM', 'IG', 'PP', 'QQ', 'FF'};
% Part A: power step 0 -> 0.4 at 1 s, new SCR values
set_param([mdl '/D_Theta'], 'Time', '100', 'After', '0'); set_param([mdl '/D_Pset'], 'Time', '1', 'Before', '0', 'After', '0.4');
A = {'A_SCR0.55', 'LOSS-OF-SYNC', 0.55; 'A_SCR0.70', 'STABLE', 0.70; 'A_SCR0.80', 'STABLE', 0.80; 'A_SCR2.00', 'STABLE', 2.00};
for k = 1:size(A, 1)
  setSCR(A{k, 3}); set_param(mdl, 'StopTime', '5');
  try
    out = sim(mdl); S = acq(out, nm, names); S.IG = S.IG/Ibpk; S.VG = S.VM; S.VM = S.VM/(Ug*sqrt(2)/sqrt(3)); S = rmfield(S, 'VG');
    [flag, Pm, Ps, fdev, Igm] = verify(S, A{k, 2}, 0.4);
    S.info = struct('tag', ['gfml_' A{k, 1}], 'plant', 'GFM_L_Filter averaged', 'truth_knob', A{k, 2}, 'SCR', A{k, 3}, 'event', 'P step 0->0.4 at 1 s', 'StopTime', 5, 'flag', flag, 'Ibpk', Ibpk);
    save(fullfile(wd, ['e6c_gfml_' A{k, 1} '.mat']), '-struct', 'S', '-v7.3');
    logrow(man, ['gfml_' A{k, 1}], 'GFM_L', A{k, 2}, NaN, NaN, NaN, 0.4, NaN, 'average', NaN, A{k, 3}, 'Pstep@1s', 5, Pm, Ps, fdev, Igm, flag, T0);
  catch ME, fprintf('[%6.0f s] gfml %s FAILED: %s\n', toc(T0), A{k, 1}, getReport(ME, 'basic', 'hyperlinks', 'off')); end
end
% Part B: phase jumps at SCR 1.5, P = 0.2 (returns after perturbation = event-rich negative controls, or loss of sync)
setSCR(1.5); set_param([mdl '/D_Pset'], 'Time', '0', 'Before', '0.2', 'After', '0.2');
B = {'B_th0.7', 'STABLE', 0.7; 'B_th1.1', 'STABLE', 1.1; 'B_th1.5', 'LOSS-OF-SYNC', 1.5};
for k = 1:size(B, 1)
  set_param([mdl '/D_Theta'], 'Time', '1', 'Before', '0', 'After', num2str(B{k, 3})); set_param(mdl, 'StopTime', '4');
  try
    out = sim(mdl); S = acq(out, nm, names); S.IG = S.IG/Ibpk; S.VM = S.VM/(Ug*sqrt(2)/sqrt(3));
    [flag, Pm, Ps, fdev, Igm] = verify(S, B{k, 2}, 0.2);
    S.info = struct('tag', ['gfml_' B{k, 1}], 'plant', 'GFM_L_Filter averaged', 'truth_knob', B{k, 2}, 'SCR', 1.5, 'event', sprintf('phase jump %.1f rad at 1 s', B{k, 3}), 'StopTime', 4, 'flag', flag, 'Ibpk', Ibpk);
    save(fullfile(wd, ['e6c_gfml_' B{k, 1} '.mat']), '-struct', 'S', '-v7.3');
    logrow(man, ['gfml_' B{k, 1}], 'GFM_L', B{k, 2}, NaN, NaN, NaN, 0.2, NaN, 'average', NaN, 1.5, sprintf('jump%.1f@1s', B{k, 3}), 4, Pm, Ps, fdev, Igm, flag, T0);
  catch ME, fprintf('[%6.0f s] gfml %s FAILED: %s\n', toc(T0), B{k, 1}, getReport(ME, 'basic', 'hyperlinks', 'off')); end
end
bdclose(mdl);
end
