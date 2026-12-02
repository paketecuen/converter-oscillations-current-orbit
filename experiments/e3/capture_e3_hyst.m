function capture_e3_hyst(do_hyst, do_probes)
if nargin < 1, do_hyst = true; end; if nargin < 2, do_probes = true; end
%CAPTURE_E3_HYST  E3 hysteresis test (hard vs soft onset of the weak-grid oscillation) and extra E4 probes.
%  The continuation showed a hard onset between wn_PLL = 320 (P std 0.149) and 340 (decaying). Test for bistability:
%  run wn 320 for 10 s, save the model operating point (on the limit cycle), then restart at wn 330/340/350/360 FROM THAT
%  STATE for 10 s. If the oscillation persists where the equilibrium is stable, the cycle and the equilibrium coexist
%  (subcritical Hopf or fold of cycles); if it decays, the onset is steep but continuous.
%  Extra E4 probes at the stable cell (Lg 0.5 mH, wn 240): w_V up to 5000 rad/s, slow current loop wn_i, and the
%  reactive-power control mode, looking for an amplitude-type oscillation. Saves e3c_hyst_<tag>.mat / e3c_e4x_<tag>.mat.
assignin('base', 'fn', 50); assignin('base', 'Sn', 1e6); assignin('base', 'Pn', 1e6); assignin('base', 'Udcn', 1500); assignin('base', 'Ts', 20e-6);
repo = fullfile(getenv('HOME'), 'Documents', 'MATLAB', 'VSC_Lib', 'R2021a'); addpath(genpath(fullfile(repo, 'Library')));
exdir = fullfile(repo, 'Examples', '2-Level', 'GFL', 'L-filter'); addpath(exdir); cd(exdir);
wd = fullfile(getenv('HOME'), 'Documents', 'MATLAB', 'vsc_lib_work');
mdl = 'GFL_test'; if bdIsLoaded(mdl), bdclose(mdl); end; load_system(fullfile(exdir, [mdl '.slx']));
vsc = find_system(mdl, 'SearchDepth', 1, 'MaskType', 'VSC'); vsc = vsc{1};
br = find_system(mdl, 'LookUnderMasks', 'all', 'MaskType', 'Three-Phase Series RLC Branch'); br = br{1};
bs0 = find_system(mdl, 'SearchDepth', 1, 'BlockType', 'BusSelector'); bs0 = bs0{1};
src = get_param(get_param(get_param(bs0, 'PortHandles').Inport(1), 'Line'), 'SrcPortHandle');
sigs = {'Vm.abc_pu', 'Ig.abc_pu', 'P', 'Q', 'f'}; vars = {'VM', 'IG', 'PP', 'QQ', 'FF'};
mybs = add_block('simulink/Signal Routing/Bus Selector', [mdl '/E3BS'], 'OutputSignals', strjoin(sigs, ','));
mp = get_param(mybs, 'PortHandles'); add_line(mdl, src, mp.Inport(1), 'autorouting', 'on');
for j = 1:numel(vars)
  tw = add_block('simulink/Sinks/To Workspace', [mdl '/e3tw_' vars{j}], 'VariableName', vars{j}, 'SaveFormat', 'Timeseries', 'SampleTime', '-1');
  add_line(mdl, mp.Outport(j), get_param(tw, 'PortHandles').Inport(1), 'autorouting', 'on');
end
set_param(mdl, 'ReturnWorkspaceOutputs', 'on');
T0 = tic;
% ---------- hysteresis ----------
if do_hyst, try
  set_param(mdl, 'SaveFinalState', 'on', 'FinalStateName', 'xFinal', 'SaveOperatingPoint', 'on', 'LoadInitialState', 'off');
  set_param(br, 'Inductance', '0.8e-3'); set_param(vsc, 'wn_PLL', '320'); set_param(mdl, 'StopTime', '10');
  out = sim(mdl); xf = out.xFinal; assignin('base', 'xOnCycle', xf);
  S = grab(out); S.info = struct('tag', 'hyst_from320_at320', 'Lg', 0.8e-3, 'wn_PLL', 320, 'w_V', 50, 'w_P', 5, 'StopTime', 10, 'note', 'source run of the operating point');
  save(fullfile(wd, 'e3c_hyst_src320.mat'), '-struct', 'S', '-v7.3'); report('hyst src 320', S, T0);
  set_param(mdl, 'SaveFinalState', 'off', 'LoadInitialState', 'on', 'InitialState', 'xOnCycle', 'StopTime', '20');   % continues from the 10 s snapshot to 20 s
  for wn = [330 340 350 360]
    set_param(vsc, 'wn_PLL', num2str(wn));
    try
      out = sim(mdl); S = grab(out);
      S.info = struct('tag', sprintf('hyst_from320_at%d', wn), 'Lg', 0.8e-3, 'wn_PLL', wn, 'w_V', 50, 'w_P', 5, 'StopTime', 10, 'note', 'started from the wn=320 limit-cycle operating point');
      save(fullfile(wd, sprintf('e3c_hyst_at%d.mat', wn)), '-struct', 'S', '-v7.3'); report(sprintf('hyst at %d', wn), S, T0);
    catch ME, fprintf('[%6.0f s] hyst at %d FAILED: %s\n', toc(T0), wn, getReport(ME, 'basic', 'hyperlinks', 'off')); end
  end
  set_param(mdl, 'LoadInitialState', 'off');
catch ME
  fprintf('[%6.0f s] hysteresis block FAILED: %s\n', toc(T0), getReport(ME, 'basic', 'hyperlinks', 'off'));
  try, set_param(mdl, 'LoadInitialState', 'off', 'SaveFinalState', 'off'); catch, end
end, end
% ---------- extra E4 probes (stable cell) ----------
if do_probes
set_param(br, 'Inductance', '0.5e-3'); set_param(vsc, 'wn_PLL', '240'); set_param(mdl, 'StopTime', '6');
probes = {'wV_0250', {'w_V', '250'}; 'wV_0300', {'w_V', '300'}; 'wV_0350', {'w_V', '350'}; 'wV_3000', {'w_V', '3000'}; 'wni_100', {'wn_i', '100'}; 'wni_60', {'wn_i', '60'}; 'wV_1600_wni_100', {'w_V', '1600', 'wn_i', '100'}; 'Qmode_wP_50', {'QV', 'Reactive Power Control', 'w_P', '50'}; 'Qmode_wP_200', {'QV', 'Reactive Power Control', 'w_P', '200'}};
base = struct('w_V', get_param(vsc, 'w_V'), 'wn_i', get_param(vsc, 'wn_i'), 'QV', get_param(vsc, 'QV'), 'w_P', get_param(vsc, 'w_P'));
for k = 1:size(probes, 1)
  pv = probes{k, 2};
  try
    for j = 1:2:numel(pv), set_param(vsc, pv{j}, pv{j+1}); end
    out = sim(mdl); S = grab(out);
    S.info = struct('tag', ['e4x_' probes{k, 1}], 'Lg', 0.5e-3, 'wn_PLL', 240, 'w_V', str2double(get_param(vsc, 'w_V')), 'w_P', str2double(get_param(vsc, 'w_P')), 'wn_i', str2double(get_param(vsc, 'wn_i')), 'QV', get_param(vsc, 'QV'), 'StopTime', 6);
    save(fullfile(wd, ['e3c_e4x_' probes{k, 1} '.mat']), '-struct', 'S', '-v7.3'); report(['e4x ' probes{k, 1}], S, T0);
  catch ME, fprintf('[%6.0f s] e4x %s FAILED: %s\n', toc(T0), probes{k, 1}, getReport(ME, 'basic', 'hyperlinks', 'off'));
  end
  fnb = fieldnames(base); for j = 1:numel(fnb), set_param(vsc, fnb{j}, base.(fnb{j})); end
end
end
fprintf('HYST/E4X DONE in %.0f s\n', toc(T0));
bdclose(mdl);

  function S = grab(out)
    S = struct(); fs = 1e4;
    for kk = 1:numel(vars)
      ts = out.(vars{kk}); t = ts.Time(:); d = squeeze(ts.Data); if size(d, 1) ~= numel(t), d = d.'; end
      tu = (t(1):1/fs:t(end)).'; S.(vars{kk}) = interp1(t, d, tu, 'linear'); S.t = tu;
    end
  end
  function report(tag, S, T0)
    m = S.t > S.t(end) - 3; P = S.PP; F = S.FF; IG = S.IG; m1 = S.t > S.t(1) + 1 & S.t < S.t(1) + 4;
    fprintf('[%6.0f s] %-18s | P std first3s=%.3f last3s=%.3f | f min=%.3f max=%.3f | |Ig|max=%.2f pu\n', toc(T0), tag, std(P(m1)), std(P(m)), min(F(m)), max(F(m)), max(max(abs(IG(m, :)))));
  end
end
