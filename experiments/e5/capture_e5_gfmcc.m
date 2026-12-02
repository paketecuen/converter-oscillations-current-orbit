function capture_e5_gfmcc()
%CAPTURE_E5_GFMCC  E5 (b1): GFM_CC (VSC_Lib, LCL, current-controlled grid-forming) in its built-in "Detailed (switches
%  included)" mode, 2-level IGBT bridge with PWM at fpwm. Cases: stable (wn_CC 1000), N5k, N8k (LCL resonance) with
%  synchronous PWM (2000 Hz = 40 f1), plus the stable case with asynchronous PWM (2030 Hz). Continuous variable-step solver
%  (ode23tb) as shipped; logs at solver steps, then an acquisition chain: linear interpolation to 100 kS/s, FIR anti-alias
%  decimation to 10 kS/s ("acq") and to 50 kS/s ("raw50k"). Saves e5c_gfmcc_<tag>.mat. Model never saved.
assignin('base', 'fn', 50); assignin('base', 'Sn', 1e6); assignin('base', 'Pn', 1e6); assignin('base', 'Udcn', 1500); assignin('base', 'Ts', 20e-6);
repo = fullfile(getenv('HOME'), 'Documents', 'MATLAB', 'VSC_Lib', 'R2021a'); addpath(genpath(fullfile(repo, 'Library')));
exdir = fullfile(repo, 'Examples', '2-Level', 'GFM', 'LCL-filter'); addpath(exdir); cd(exdir);
wd = fullfile(getenv('HOME'), 'Documents', 'MATLAB', 'vsc_lib_work');
mdl = 'GFM_CC'; if bdIsLoaded(mdl), bdclose(mdl); end; load_system(fullfile(exdir, [mdl '.slx'])); set_param(mdl, 'InitFcn', '');
vsc = find_system(mdl, 'SearchDepth', 1, 'MaskType', 'VSC'); vsc = vsc{1};
bs0 = find_system(mdl, 'SearchDepth', 1, 'BlockType', 'BusSelector'); bs0 = bs0{1};
src = get_param(get_param(get_param(bs0, 'PortHandles').Inport(1), 'Line'), 'SrcPortHandle');
sigs = {'Vg.abc_pu', 'Ig.abc_pu', 'P', 'Q', 'f'}; vars = {'VG', 'IG', 'PP', 'QQ', 'FF'};
mybs = add_block('simulink/Signal Routing/Bus Selector', [mdl '/E5BS'], 'OutputSignals', strjoin(sigs, ','));
mp = get_param(mybs, 'PortHandles'); add_line(mdl, src, mp.Inport(1), 'autorouting', 'on');
for j = 1:numel(vars)
  tw = add_block('simulink/Sinks/To Workspace', [mdl '/e5tw_' vars{j}], 'VariableName', vars{j}, 'SaveFormat', 'Timeseries', 'SampleTime', '-1');
  add_line(mdl, mp.Outport(j), get_param(tw, 'PortHandles').Inport(1), 'autorouting', 'on');
end
set_param(mdl, 'StopTime', '4', 'ReturnWorkspaceOutputs', 'on');
set_param(vsc, 'bridge_type', 'Detailed (switches included)');
T0 = tic;
run1('stable_sync', 1000, 2000);
run1('N5k_sync', 5000, 2000);
run1('N8k_sync', 8000, 2000);
run1('stable_async', 1000, 2030);
fprintf('GFM_CC DETAILED DONE in %.0f s\n', toc(T0));
bdclose(mdl);

  function run1(tag, wnCC, fpwm)
    t1 = tic;
    set_param(vsc, 'wn_CC', num2str(wnCC), 'fpwm', num2str(fpwm));
    try
      out = sim(mdl); S = struct(); fs100 = 1e5;
      t = out.VG.Time(:); t100 = (t(1):1/fs100:t(end)).';
      for k = 1:numel(vars)
        ts = out.(vars{k}); tk = ts.Time(:); d = squeeze(ts.Data); if size(d, 1) ~= numel(tk), d = d.'; end
        [tk, iu] = unique(tk); d = d(iu, :);
        d100 = interp1(tk, d, t100, 'linear');
        S.(vars{k}) = resample(d100, 1, 10);            % 10 kS/s acquisition (FIR anti-alias)
        S.raw50k.(vars{k}) = resample(d100, 1, 2);      % 50 kS/s
      end
      S.t = t100(1) + (0:size(S.VG, 1) - 1).'/1e4; S.raw50k.t = t100(1) + (0:size(S.raw50k.VG, 1) - 1).'/5e4;
      S.info = struct('tag', ['gfmcc_' tag], 'plant', 'GFM_CC Detailed (switches included), IGBT 2-level, LCL', 'wn_CC', wnCC, 'fpwm', fpwm, 'solver', get_param(mdl, 'Solver'), 'mean_step', mean(diff(t)), 'StopTime', 4, 'fs', 1e4, 'chain', 'solver steps -> linear 100 kS/s -> resample 1/10 (acq) and 1/2 (raw50k)');
      save(fullfile(wd, ['e5c_gfmcc_' tag '.mat']), '-struct', 'S', '-v7.3');
      m = S.t > S.t(end) - 1.5; P = S.PP; F = S.FF; IG = S.IG;
      fprintf('[%6.0f s] %-14s wn_CC=%d fpwm=%d | steps=%d (mean %.2e s) | P mean=%.3f std=%.3f | f %.4f..%.4f | |Ig|max=%.2f | %.0f s sim\n', ...
        toc(T0), tag, wnCC, fpwm, numel(t), mean(diff(t)), mean(P(m)), std(P(m)), min(F(m)), max(F(m)), max(max(abs(IG(m, :)))), toc(t1));
    catch ME
      fprintf('[%6.0f s] %-14s FAILED: %s\n', toc(T0), tag, getReport(ME, 'basic', 'hyperlinks', 'off'));
    end
  end
end
