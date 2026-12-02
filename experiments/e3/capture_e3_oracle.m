function capture_e3_oracle()
%CAPTURE_E3_ORACLE  E3 mechanism oracle: an ideal (instantaneous) synchronization angle, theta = atan2(v_beta, v_alpha) of
%  the measured PCC voltage, replaces the SRF-PLL angle inside the third-party model IN MEMORY (never saved to disk).
%  The PI PLL keeps running (its vq input becomes ~0), so the frequency signal still exists. If the sustained oscillation
%  of the showcase cell disappears with the ideal angle, the mechanism is the synchronization-loop dynamics (phase type);
%  if it persists, it lives in the voltage/current loops. Runs: showcase (0.8 mH, 240), collapse cell (0.8 mH, 200),
%  stable sanity cell (0.5 mH, 240). Saves e3_oracle_<tag>.mat (10 kS/s) like capture_e3.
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
% ---------- surgery inside the PLL subsystem (in memory) ----------
set_param(vsc, 'LinkStatus', 'none');   % break the library links in memory (VSC, Control loops, PLL) so the PLL subsystem can be edited; never saved
pll = [vsc '/Control loops/PLL'];
try, set_param([vsc '/Control loops'], 'LinkStatus', 'none'); catch, end
try, set_param(pll, 'LinkStatus', 'none'); catch, end
pic = find_system(pll, 'LookUnderMasks', 'all', 'FollowLinks', 'on', 'SearchDepth', 1, 'BlockType', 'SubSystem', 'Name', 'PI PLL controller'); pic = pic{1};
thetaOut = find_system(pll, 'LookUnderMasks', 'all', 'FollowLinks', 'on', 'SearchDepth', 1, 'BlockType', 'Outport', 'Name', 'Theta_rad'); thetaOut = thetaOut{1};
trig = find_system(pll, 'LookUnderMasks', 'all', 'FollowLinks', 'on', 'SearchDepth', 1, 'BlockType', 'Trigonometry');          % cos and sin of theta (feed the Mux -> CosSinTheta, abc2dq0)
inp = find_system(pll, 'LookUnderMasks', 'all', 'FollowLinks', 'on', 'SearchDepth', 1, 'BlockType', 'Inport', 'Name', 'abc_pu'); inp = inp{1};
% disconnect both outputs of the PI PLL controller (Theta -> Theta_rad/trig, w -> w_pu) and terminate them
wOut = find_system(pll, 'LookUnderMasks', 'all', 'FollowLinks', 'on', 'SearchDepth', 1, 'BlockType', 'Outport', 'Name', 'w_pu'); wOut = wOut{1};
ph = get_param(pic, 'PortHandles'); thetaPort = []; wPort = [];
for p = ph.Outport
  ln = get_param(p, 'Line'); if ln <= 0, continue; end
  dst = get_param(ln, 'DstBlockHandle');
  if any(dst == get_param(thetaOut, 'Handle')), thetaPort = p; delete_line(ln); end
  if any(dst == get_param(wOut, 'Handle')), wPort = p; delete_line(ln); end
end
assert(~isempty(thetaPort) && ~isempty(wPort), 'PI PLL controller outputs not found');
for p = [thetaPort wPort]
  tb = add_block('simulink/Sinks/Terminator', sprintf('%s/IdealTerm%d', pll, find([thetaPort wPort] == p)));
  add_line(pll, p, get_param(tb, 'PortHandles').Inport(1), 'autorouting', 'on');
end
c1 = add_block('simulink/Sources/Constant', [pll '/IdealW'], 'Value', '1');
add_line(pll, get_param(c1, 'PortHandles').Outport(1), get_param(wOut, 'PortHandles').Inport(1), 'autorouting', 'on');
% ideal angle path: abc_pu -> Clarke (power-invariant) -> demux -> atan2(beta, alpha)
gK = add_block('simulink/Math Operations/Gain', [pll '/IdealClarke'], 'Gain', 'sqrt(2/3)*[1 -1/2 -1/2; 0 sqrt(3)/2 -sqrt(3)/2]', 'Multiplication', 'Matrix(K*u)');
dm = add_block('simulink/Signal Routing/Demux', [pll '/IdealDemux'], 'Outputs', '2');
at = add_block('simulink/Math Operations/Trigonometric Function', [pll '/IdealAtan2'], 'Operator', 'atan2');
hi = get_param(inp, 'PortHandles'); hK = get_param(gK, 'PortHandles'); hD = get_param(dm, 'PortHandles'); hA = get_param(at, 'PortHandles');
add_line(pll, hi.Outport(1), hK.Inport(1), 'autorouting', 'on');
add_line(pll, hK.Outport(1), hD.Inport(1), 'autorouting', 'on');
add_line(pll, hD.Outport(2), hA.Inport(1), 'autorouting', 'on');   % y = v_beta
add_line(pll, hD.Outport(1), hA.Inport(2), 'autorouting', 'on');   % x = v_alpha
bias = add_block('simulink/Math Operations/Bias', [pll '/IdealOffset'], 'Bias', '0');   % convention offset (the dq block uses a reference axis 90 deg behind phase a)
hB = get_param(bias, 'PortHandles'); add_line(pll, hA.Outport(1), hB.Inport(1), 'autorouting', 'on');
add_line(pll, hB.Outport(1), get_param(thetaOut, 'PortHandles').Inport(1), 'autorouting', 'on');
for k = 1:numel(trig)
  ht = get_param(trig{k}, 'PortHandles');
  if get_param(ht.Inport(1), 'Line') <= 0, add_line(pll, hB.Outport(1), ht.Inport(1), 'autorouting', 'on'); end
end
fprintf('oracle wired: ideal angle -> Theta_rad and %d trig blocks (PI PLL controller left running for w_pu)\n', numel(trig));
T0 = tic;
% choose the convention offset on the stable sanity cell: the right one reproduces P = 0.2 pu and f = 1 pu
best = NaN; bestErr = Inf;
for off = [pi/2, -pi/2, 0, pi]
  set_param(bias, 'Bias', num2str(off, '%.15g'));
  S = run1(sprintf('probe_off%+.2f', off), 0.5e-3, 240, 4);
  if isempty(S), continue; end
  m = S.t > S.t(end) - 2; err = abs(mean(S.PP(m)) - 0.2) + abs(mean(S.FF(m)) - 1) + std(S.PP(m));
  fprintf('   offset %+.3f rad: P=%.3f f=%.3f Pstd=%.4f err=%.4f\n', off, mean(S.PP(m)), mean(S.FF(m)), std(S.PP(m)), err);
  if err < bestErr, bestErr = err; best = off; end
end
fprintf('chosen offset %+.3f rad (err %.4f)\n', best, bestErr); set_param(bias, 'Bias', num2str(best, '%.15g'));
run1('wn240', 0.8e-3, 240, 10);
run1('wn200', 0.8e-3, 200, 10);
run1('stable', 0.5e-3, 240, 6);
run1('wV300', 0.5e-3, 240, 6, 300);
fprintf('ORACLE DONE in %.0f s\n', toc(T0));
bdclose(mdl);   % discard every in-memory change

  function S = run1(tag, Lg, wn, stopT, wV)
    t1 = tic; S = [];
    if nargin < 5, wV = 50; end
    set_param(br, 'Inductance', num2str(Lg)); set_param(vsc, 'wn_PLL', num2str(wn)); set_param(vsc, 'w_V', num2str(wV)); set_param(mdl, 'StopTime', num2str(stopT));
    try
      out = sim(mdl); S = struct(); fs = 1e4;
      for k = 1:numel(vars)
        ts = out.(vars{k}); t = ts.Time(:); d = squeeze(ts.Data); if size(d, 1) ~= numel(t), d = d.'; end
        tu = (t(1):1/fs:t(end)).'; S.(vars{k}) = interp1(t, d, tu, 'linear'); S.t = tu;
      end
      S.info = struct('tag', ['oracle_' tag], 'Lg', Lg, 'wn_PLL', wn, 'w_V', wV, 'w_P', 5, 'StopTime', stopT, 'oracle', 'ideal instantaneous PCC angle (+ convention offset) and w = 1 replace the PLL outputs', 'offset', get_param(bias, 'Bias'), 'fs', fs);
      save(fullfile(wd, ['e3c_oracle_' tag '.mat']), '-struct', 'S', '-v7.3');
      m = S.t > S.t(end) - 3; P = S.PP; F = S.FF; IG = S.IG;
      fprintf('[%6.0f s] oracle %-8s Lg=%.1fmH wn=%3d | P mean=%.3f std=%.3f | f min=%.3f max=%.3f | |Ig|max=%.2f pu | %.0f s sim\n', ...
        toc(T0), tag, Lg*1e3, wn, mean(P(m)), std(P(m)), min(F(m)), max(F(m)), max(max(abs(IG(m, :)))), toc(t1));
    catch ME
      S = []; fprintf('[%6.0f s] oracle %-8s FAILED: %s\n', toc(T0), tag, getReport(ME, 'basic', 'hyperlinks', 'off'));
    end
  end
end
