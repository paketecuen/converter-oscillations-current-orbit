function capture_e5_gfl_sw4()
%CAPTURE_E5_GFL_SW4  E5 (b2), fourth batch: genuinely STABLE control cells for the switched plant (the averaged 'stable' cell
%  0.5 mH / 240 shows a bounded 27 Hz mixed oscillation when switched): wn_PLL 360 at 0.5 mH, Lg 0.3 mH at 240, and w_V 30;
%  synchronous and asynchronous PWM. Third-batch header follows. The first switched batches (Output_Delay 375 us kept) collapsed even at the stable cell:
%  the averaged model's 'Equivalent Output Delay' (375 us) already represents the PWM + computation delay, and the explicit
%  PWM adds its own half-carrier delay (250 us at 2 kHz), so the delay was doubled. Declared adjustment for the switched
%  plant: Output_Delay = 375 us - 1/(2 fpwm) = 125 us. Runs: stable cell (must be stable), showcase sync, showcase async, wn 300.
%  Original header: GFL_test switched IN MEMORY: the Universal Bridge goes from "Average-model based VSC" to
%  "IGBT / Diodes" and a PWM Generator (2-Level) (three-phase bridge, external reference, carrier fpwm) is inserted between
%  the modulation-index saturation and the bridge gate input. Fixed step Ts = 5 us (discrete). Control run first: the
%  averaged bridge at Ts = 5 us must reproduce the showcase. Runs: showcase cell with synchronous PWM (2000 Hz = 40 f1) and
%  asynchronous PWM (2030 Hz), stable cell, and the voltage-loop oscillation cell (w_V 300). Acquisition chain from the
%  200 kS/s solver grid: FIR decimation to 10 kS/s ("acq") and 50 kS/s ("raw50k"). Saves e5c_gfl_<tag>.mat. Never saved.
assignin('base', 'fn', 50); assignin('base', 'Sn', 1e6); assignin('base', 'Pn', 1e6); assignin('base', 'Udcn', 1500); assignin('base', 'Ts', 5e-6);
repo = fullfile(getenv('HOME'), 'Documents', 'MATLAB', 'VSC_Lib', 'R2021a'); addpath(genpath(fullfile(repo, 'Library')));
exdir = fullfile(repo, 'Examples', '2-Level', 'GFL', 'L-filter'); addpath(exdir); cd(exdir);
wd = fullfile(getenv('HOME'), 'Documents', 'MATLAB', 'vsc_lib_work');
mdl = 'GFL_test'; if bdIsLoaded(mdl), bdclose(mdl); end; load_system(fullfile(exdir, [mdl '.slx']));
vsc = find_system(mdl, 'SearchDepth', 1, 'MaskType', 'VSC'); vsc = vsc{1};
br = find_system(mdl, 'LookUnderMasks', 'all', 'MaskType', 'Three-Phase Series RLC Branch'); br = br{1};
bs0 = find_system(mdl, 'SearchDepth', 1, 'BlockType', 'BusSelector'); bs0 = bs0{1};
src = get_param(get_param(get_param(bs0, 'PortHandles').Inport(1), 'Line'), 'SrcPortHandle');
sigs = {'Vm.abc_pu', 'Ig.abc_pu', 'P', 'Q', 'f'}; vars = {'VM', 'IG', 'PP', 'QQ', 'FF'};
mybs = add_block('simulink/Signal Routing/Bus Selector', [mdl '/E5BS'], 'OutputSignals', strjoin(sigs, ','));
mp = get_param(mybs, 'PortHandles'); add_line(mdl, src, mp.Inport(1), 'autorouting', 'on');
for j = 1:numel(vars)
  tw = add_block('simulink/Sinks/To Workspace', [mdl '/e5tw_' vars{j}], 'VariableName', vars{j}, 'SaveFormat', 'Timeseries', 'SampleTime', '-1');
  add_line(mdl, mp.Outport(j), get_param(tw, 'PortHandles').Inport(1), 'autorouting', 'on');
end
set_param(mdl, 'ReturnWorkspaceOutputs', 'on');
T0 = tic;
% ---------- control: averaged bridge at Ts = 5 us ----------
% control run already captured (e5c_gfl_avg_Ts5_showcase.mat: P std 0.170 vs 0.171 at Ts 20 us)
if ~exist(fullfile(wd, 'e5c_gfl_avg_Ts5_showcase.mat'), 'file'), run1('avg_Ts5_showcase', 0.8e-3, 240, 50, 6, NaN); end
% ---------- surgery: IGBT bridge + PWM generator ----------
ub = find_system(mdl, 'LookUnderMasks', 'all', 'FollowLinks', 'on', 'MaskType', 'Universal Bridge'); ub = ub{1}; parent = get_param(ub, 'Parent');
set_param(vsc, 'LinkStatus', 'none'); try, set_param(parent, 'LinkStatus', 'none'); catch, end
% the PWM Generator (2-Level) block is taken from the shipped documentation model power_PWMGenerator2Level (a library instance)
load_system('power_PWMGenerator2Level');
cands = find_system('power_PWMGenerator2Level', 'LookUnderMasks', 'all', 'Regexp', 'on', 'Name', 'PWM');
pick = '';
for k = 1:numel(cands)
  nm = regexprep(cands{k}, '\s+', ' ');
  if contains(nm, 'PWM Generator') && ~contains(nm, 'Multilevel') && ~contains(nm, '3-Level'), pick = cands{k}; break; end
end
fprintf('PWM candidates: %s\n', strjoin(regexprep(cands, '\s+', ' '), ' | '));
assert(~isempty(pick), 'PWM Generator (2-Level) not found in power_PWMGenerator2Level');
try, fprintf('reference block: %s\n', regexprep(get_param(pick, 'ReferenceBlock'), '\s+', ' ')); catch, end
hub = get_param(ub, 'PortHandles'); ln = get_param(hub.Inport(1), 'Line'); srcPort = get_param(ln, 'SrcPortHandle'); delete_line(ln);
pwm = add_block(pick, [parent '/E5PWM']);
mn = get_param(pwm, 'MaskNames'); mpv = get_param(pwm, 'MaskPrompts'); st = get_param(pwm, 'MaskStyles');
for k = 1:numel(mn), fprintf('   PWM mask %-16s = %-28s %s  [%s]\n', mn{k}, get_param(pwm, mn{k}), regexprep(mpv{k}, '\s+', ' '), st{k}); end
setp = @(pat, val) set_param(pwm, mn{find(~cellfun(@isempty, regexpi(mpv, pat)), 1)}, val);
try, setp('Generator type', 'Three-phase bridge (6 pulses)'); catch ME, fprintf('generator type: %s\n', ME.message); end
set_param(pwm, 'Fc', '2000'); set_param(pwm, 'ModulatorMode', 'Unsynchronized');   % carrier set by name: the prompt 'Frequency (Hz)' is ambiguous
try, setp('Internal generation', 'off'); catch ME, fprintf('internal ref: %s\n', ME.message); end
try, setp('Sample time', 'Ts'); catch ME, fprintf('sample time: %s\n', ME.message); end
set_param(ub, 'Device', 'IGBT / Diodes');
hp = get_param(pwm, 'PortHandles');
add_line(parent, srcPort, hp.Inport(1), 'autorouting', 'on');
add_line(parent, hp.Outport(1), hub.Inport(1), 'autorouting', 'on');
fprintf('switched bridge wired (IGBT / Diodes + %s)\n', regexprep(pick, '\s+', ' '));
set_param(vsc, 'Output_Delay', '125e-6'); fprintf('Output_Delay set to %s (PWM half-carrier delay removed from the equivalent delay)\n', get_param(vsc, 'Output_Delay'));
run1('swd_sync_stab360', 0.5e-3, 360, 50, 5, 2000);
run1('swd_async_stab360', 0.5e-3, 360, 50, 5, 2030);
run1('swd_sync_stabL03', 0.3e-3, 240, 50, 5, 2000);
run1('swd_sync_stabwV30', 0.5e-3, 240, 30, 5, 2000);
fprintf('GFL SWITCHED DONE in %.0f s\n', toc(T0));
bdclose(mdl);

  function run1(tag, Lg, wn, wV, stopT, fpwm)
    t1 = tic;
    set_param(br, 'Inductance', num2str(Lg)); set_param(vsc, 'wn_PLL', num2str(wn)); set_param(vsc, 'w_V', num2str(wV)); set_param(mdl, 'StopTime', num2str(stopT));
    if ~isnan(fpwm), set_param(pwm, 'Fc', num2str(fpwm)); fprintf('   carrier Fc = %s Hz (mode %s)\n', get_param(pwm, 'Fc'), get_param(pwm, 'ModulatorMode')); end
    try
      out = sim(mdl); S = struct();
      t = out.VM.Time(:); fs0 = 1/median(diff(t)); q10 = round(fs0/1e4); q50 = round(fs0/5e4);
      for k = 1:numel(vars)
        ts = out.(vars{k}); d = squeeze(ts.Data); if size(d, 1) ~= numel(t), d = d.'; end
        S.(vars{k}) = resample(d, 1, q10); S.raw50k.(vars{k}) = resample(d, 1, q50);
      end
      S.t = t(1) + (0:size(S.VM, 1) - 1).'/1e4; S.raw50k.t = t(1) + (0:size(S.raw50k.VM, 1) - 1).'/5e4;
      S.info = struct('tag', ['gfl_' tag], 'plant', 'GFL_test, Ts 5 us, Output_Delay 125 us (switched) / 375 us (averaged)', 'bridge', tern(isnan(fpwm), 'Average-model based VSC', 'IGBT / Diodes + PWM Generator (2-Level)'), 'fpwm', fpwm, 'Lg', Lg, 'wn_PLL', wn, 'w_V', wV, 'StopTime', stopT, 'fs', 1e4, 'chain', sprintf('%.0f kS/s solver grid -> resample 1/%d (acq) and 1/%d (raw50k)', fs0/1e3, q10, q50));
      save(fullfile(wd, ['e5c_gfl_' tag '.mat']), '-struct', 'S', '-v7.3');
      m = S.t > S.t(end) - 1.5; P = S.PP; F = S.FF; IG = S.IG;
      fprintf('[%6.0f s] %-18s Lg=%.1fmH wn=%d wV=%d fpwm=%s | P mean=%.3f std=%.3f | f %.4f..%.4f | |Ig|max=%.2f | %.0f s sim\n', ...
        toc(T0), tag, Lg*1e3, wn, wV, num2str(fpwm), mean(P(m)), std(P(m)), min(F(m)), max(F(m)), max(max(abs(IG(m, :)))), toc(t1));
    catch ME
      fprintf('[%6.0f s] %-18s FAILED: %s\n', toc(T0), tag, getReport(ME, 'basic', 'hyperlinks', 'off'));
    end
  end
end
function s = tern(c, a, b), if c, s = a; else, s = b; end, end
