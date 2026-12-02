function capture_e3()
%CAPTURE_E3  E3/E4 captures on the third-party GFL_test plant (VSC_Lib R2021a, mean model, 20 us step).
%  A  showcase cell (Lg 0.8 mH, wn_PLL 240 rad/s) for 30 s: is the oscillation sustained? limiter? frequency excursion?
%  B  continuation in wn_PLL at Lg 0.8 mH (200..360 rad/s, 10 s each): amplitude vs parameter across the Hopf point.
%  D  E4 search for an amplitude-type oscillation at a stable cell (Lg 0.5 mH, wn_PLL 240): sweep of the voltage-loop
%     bandwidth w_V and of the power-loop bandwidth w_P (6 s each).
%  Every run saves PCC voltage Vm.abc_pu, current Ig.abc_pu, P, Q and PLL frequency f, resampled to 10 kS/s (linear),
%  to ~/Documents/MATLAB/vsc_lib_work/e3_<tag>.mat with the knob values in .info. Nothing is modified on disk.
% the model's callbacks read these names from the BASE workspace (the June scripts were scripts, not functions)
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
defaults = struct('wn_PLL', get_param(vsc, 'wn_PLL'), 'w_V', get_param(vsc, 'w_V'), 'w_P', get_param(vsc, 'w_P'), 'L', get_param(br, 'Inductance'));
fprintf('defaults: wn_PLL=%s w_V=%s w_P=%s Lg=%s\n', defaults.wn_PLL, defaults.w_V, defaults.w_P, defaults.L);
T0 = tic;
% ---------- A: showcase 30 s ----------
run1('showcase30', 0.8e-3, 240, 50, 5, 30);
% ---------- B: continuation in wn_PLL ----------
for wn = [200 220 260 280 300 320 340 360]
  run1(sprintf('cont_wn%03d', wn), 0.8e-3, wn, 50, 5, 10);
end
% ---------- D: E4 search (stable cell) ----------
for wV = [100 200 400 800 1600]
  run1(sprintf('wV_%04d', wV), 0.5e-3, 240, wV, 5, 6);
end
for wP = [20 50 100 200]
  run1(sprintf('wP_%03d', wP), 0.5e-3, 240, 50, wP, 6);
end
fprintf('ALL DONE in %.0f s\n', toc(T0));
bdclose(mdl);   % discard the in-memory probes

  function run1(tag, Lg, wn, wV, wP, stopT)
    t1 = tic;
    set_param(br, 'Inductance', num2str(Lg)); set_param(vsc, 'wn_PLL', num2str(wn)); set_param(vsc, 'w_V', num2str(wV)); set_param(vsc, 'w_P', num2str(wP));
    set_param(mdl, 'StopTime', num2str(stopT));
    try
      out = sim(mdl);
      S = struct(); fs = 1e4;
      for k = 1:numel(vars)
        ts = out.(vars{k}); t = ts.Time(:); d = squeeze(ts.Data); if size(d, 1) ~= numel(t), d = d.'; end
        tu = (t(1):1/fs:t(end)).'; S.(vars{k}) = interp1(t, d, tu, 'linear'); S.t = tu;
        if k == 1, S.dt_orig = median(diff(t)); end
      end
      S.info = struct('tag', tag, 'Lg', Lg, 'wn_PLL', wn, 'w_V', wV, 'w_P', wP, 'StopTime', stopT, 'Sn_mask', 1e6, 'Un', 690, 'Imax_pu', 5, 'P0', 0.2, 'fs', fs, 'model', 'VSC_Lib R2021a GFL_test mean model');
      save(fullfile(wd, ['e3c_' tag '.mat']), '-struct', 'S', '-v7.3');
      m = S.t > S.t(end) - 3; P = S.PP; F = S.FF; IG = S.IG;
      fprintf('[%6.0f s] %-14s Lg=%.1fmH wn=%3d wV=%4d wP=%3d | P mean=%.3f std=%.3f | f min=%.3f max=%.3f | |Ig|max=%.2f pu | %.0f s sim\n', ...
        toc(T0), tag, Lg*1e3, wn, wV, wP, mean(P(m)), std(P(m)), min(F(m)), max(F(m)), max(max(abs(IG(m, :)))), toc(t1));
    catch ME
      fprintf('[%6.0f s] %-14s FAILED: %s\n', toc(T0), tag, getReport(ME, 'extended', 'hyperlinks', 'off'));
    end
  end
end
