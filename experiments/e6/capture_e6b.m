function capture_e6b()
%CAPTURE_E6B  Held-out EVENT records on GFM_L_Filter with a pre-event steady state (declared E6 design rule): power step
%  0 -> 0.4 at 2.5 s for SCR 0.50/0.55/0.60 (pole slipping) and 0.70/1.00/1.50 (recovery), and phase jumps at 2.5 s of
%  0.5/0.9/1.3/1.6 rad at SCR 1.2. Records of 6 s so that windows before the event exist. Tags gfml_E_*.
wd = fullfile(getenv('HOME'), 'Documents', 'MATLAB', 'vsc_lib_work'); man = fullfile(wd, 'E6_manifest.csv'); T0 = tic;
gfml(wd, man, T0); fprintf('E6B CAPTURE DONE in %.0f s\n', toc(T0));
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
set_param([mdl '/D_Theta'], 'Time', '100', 'After', '0'); set_param([mdl '/D_Pset'], 'Time', '2.5', 'Before', '0', 'After', '0.4');
A = {'E_A_SCR0.50', 'LOSS-OF-SYNC', 0.50; 'E_A_SCR0.55', 'LOSS-OF-SYNC', 0.55; 'E_A_SCR0.60', 'LOSS-OF-SYNC', 0.60; 'E_A_SCR0.70', 'STABLE', 0.70; 'E_A_SCR1.00', 'STABLE', 1.00; 'E_A_SCR1.50', 'STABLE', 1.50};
for k = 1:size(A, 1)
  setSCR(A{k, 3}); set_param(mdl, 'StopTime', '6');
  try
    out = sim(mdl); S = acq(out, nm, names); S.IG = S.IG/Ibpk; S.VG = S.VM; S.VM = S.VM/(Ug*sqrt(2)/sqrt(3)); S = rmfield(S, 'VG');
    [flag, Pm, Ps, fdev, Igm] = verify(S, A{k, 2}, 0.4);
    S.info = struct('tag', ['gfml_' A{k, 1}], 'plant', 'GFM_L_Filter averaged', 'truth_knob', A{k, 2}, 'SCR', A{k, 3}, 'event', 'P step 0->0.4 at 2.5 s', 'StopTime', 6, 'flag', flag, 'Ibpk', Ibpk);
    save(fullfile(wd, ['e6c_gfml_' A{k, 1} '.mat']), '-struct', 'S', '-v7.3');
    logrow(man, ['gfml_' A{k, 1}], 'GFM_L', A{k, 2}, NaN, NaN, NaN, 0.4, NaN, 'average', NaN, A{k, 3}, 'Pstep@2.5s', 6, Pm, Ps, fdev, Igm, flag, T0);
  catch ME, fprintf('[%6.0f s] gfml %s FAILED: %s\n', toc(T0), A{k, 1}, getReport(ME, 'basic', 'hyperlinks', 'off')); end
end
% Part B: phase jumps at SCR 1.5, P = 0.2 (returns after perturbation = event-rich negative controls, or loss of sync)
setSCR(1.2); set_param([mdl '/D_Pset'], 'Time', '0', 'Before', '0.2', 'After', '0.2');
B = {'E_B_th0.5', 'STABLE', 0.5; 'E_B_th0.9', 'STABLE', 0.9; 'E_B_th1.3', 'STABLE', 1.3; 'E_B_th1.6', 'LOSS-OF-SYNC', 1.6};
for k = 1:size(B, 1)
  set_param([mdl '/D_Theta'], 'Time', '2.5', 'Before', '0', 'After', num2str(B{k, 3})); set_param(mdl, 'StopTime', '6');
  try
    out = sim(mdl); S = acq(out, nm, names); S.IG = S.IG/Ibpk; S.VM = S.VM/(Ug*sqrt(2)/sqrt(3));
    [flag, Pm, Ps, fdev, Igm] = verify(S, B{k, 2}, 0.2);
    S.info = struct('tag', ['gfml_' B{k, 1}], 'plant', 'GFM_L_Filter averaged', 'truth_knob', B{k, 2}, 'SCR', 1.2, 'event', sprintf('phase jump %.1f rad at 2.5 s', B{k, 3}), 'StopTime', 6, 'flag', flag, 'Ibpk', Ibpk);
    save(fullfile(wd, ['e6c_gfml_' B{k, 1} '.mat']), '-struct', 'S', '-v7.3');
    logrow(man, ['gfml_' B{k, 1}], 'GFM_L', B{k, 2}, NaN, NaN, NaN, 0.2, NaN, 'average', NaN, 1.2, sprintf('jump%.1f@2.5s', B{k, 3}), 6, Pm, Ps, fdev, Igm, flag, T0);
  catch ME, fprintf('[%6.0f s] gfml %s FAILED: %s\n', toc(T0), B{k, 1}, getReport(ME, 'basic', 'hyperlinks', 'off')); end
end
bdclose(mdl);
end
