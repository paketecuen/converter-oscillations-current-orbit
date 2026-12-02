function capture_e3_oracle2()
%CAPTURE_E3_ORACLE2  E3 mechanism oracle, final form (validated by debug_oracle.m): the SRF-PLL angle is replaced IN MEMORY
%  by the instantaneous PCC voltage angle atan2(v_beta, v_alpha) + pi/2 (the dq block of this model uses a reference axis
%  90 degrees behind phase a). The PI PLL controller keeps providing w_pu (its vq input is ~0, so w = 1). With this
%  surgery the stable cell reproduces the baseline exactly (P = 0.200, f = 1.000, |Ig| = 0.28 pu). Runs: showcase cell
%  (0.8 mH, wn 240), collapse cell (0.8 mH, wn 200), stable sanity (0.5 mH, 240), and the E4 voltage-loop oscillation
%  cell (0.5 mH, 240, w_V 300). Saves e3c_oracle_<tag>.mat at 10 kS/s. The third-party model is never saved.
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
% ---------- surgery (angle only) ----------
set_param(vsc, 'LinkStatus', 'none'); pll = [vsc '/Control loops/PLL'];
try, set_param([vsc '/Control loops'], 'LinkStatus', 'none'); catch, end
try, set_param(pll, 'LinkStatus', 'none'); catch, end
pic = find_system(pll, 'LookUnderMasks', 'all', 'FollowLinks', 'on', 'SearchDepth', 1, 'BlockType', 'SubSystem', 'Name', 'PI PLL controller'); pic = pic{1};
thetaOut = find_system(pll, 'LookUnderMasks', 'all', 'FollowLinks', 'on', 'SearchDepth', 1, 'BlockType', 'Outport', 'Name', 'Theta_rad'); thetaOut = thetaOut{1};
trig = find_system(pll, 'LookUnderMasks', 'all', 'FollowLinks', 'on', 'SearchDepth', 1, 'BlockType', 'Trigonometry');
inp = find_system(pll, 'LookUnderMasks', 'all', 'FollowLinks', 'on', 'SearchDepth', 1, 'BlockType', 'Inport', 'Name', 'abc_pu'); inp = inp{1};
ph = get_param(pic, 'PortHandles'); thetaPort = [];
for p = ph.Outport
  ln = get_param(p, 'Line'); if ln <= 0, continue; end
  dst = get_param(ln, 'DstBlockHandle'); if any(dst == get_param(thetaOut, 'Handle')), thetaPort = p; delete_line(ln); end
end
assert(~isempty(thetaPort), 'Theta output not found');
tb = add_block('simulink/Sinks/Terminator', [pll '/IdealTerm1']); add_line(pll, thetaPort, get_param(tb, 'PortHandles').Inport(1), 'autorouting', 'on');
gK = add_block('simulink/Math Operations/Gain', [pll '/IdealClarke'], 'Gain', 'sqrt(2/3)*[1 -1/2 -1/2; 0 sqrt(3)/2 -sqrt(3)/2]', 'Multiplication', 'Matrix(K*u)');
dm = add_block('simulink/Signal Routing/Demux', [pll '/IdealDemux'], 'Outputs', '2');
at = add_block('simulink/Math Operations/Trigonometric Function', [pll '/IdealAtan2'], 'Operator', 'atan2');
bias = add_block('simulink/Math Operations/Bias', [pll '/IdealOffset'], 'Bias', 'pi/2');
hi = get_param(inp, 'PortHandles'); hK = get_param(gK, 'PortHandles'); hD = get_param(dm, 'PortHandles'); hA = get_param(at, 'PortHandles'); hB = get_param(bias, 'PortHandles');
add_line(pll, hi.Outport(1), hK.Inport(1), 'autorouting', 'on'); add_line(pll, hK.Outport(1), hD.Inport(1), 'autorouting', 'on');
add_line(pll, hD.Outport(2), hA.Inport(1), 'autorouting', 'on'); add_line(pll, hD.Outport(1), hA.Inport(2), 'autorouting', 'on');
add_line(pll, hA.Outport(1), hB.Inport(1), 'autorouting', 'on'); add_line(pll, hB.Outport(1), get_param(thetaOut, 'PortHandles').Inport(1), 'autorouting', 'on');
for k = 1:numel(trig), ht = get_param(trig{k}, 'PortHandles'); if get_param(ht.Inport(1), 'Line') <= 0, add_line(pll, hB.Outport(1), ht.Inport(1), 'autorouting', 'on'); end, end
fprintf('oracle wired: theta = atan2(v_beta, v_alpha) + pi/2 -> Theta_rad and %d trig blocks; PI PLL keeps w_pu\n', numel(trig));
T0 = tic;
run1('wn240', 0.8e-3, 240, 50, 10);
run1('wn200', 0.8e-3, 200, 50, 10);
run1('stable', 0.5e-3, 240, 50, 6);
run1('wV300', 0.5e-3, 240, 300, 6);
run1('wV400', 0.5e-3, 240, 400, 6);
fprintf('ORACLE DONE in %.0f s\n', toc(T0));
bdclose(mdl);

  function run1(tag, Lg, wn, wV, stopT)
    t1 = tic;
    set_param(br, 'Inductance', num2str(Lg)); set_param(vsc, 'wn_PLL', num2str(wn)); set_param(vsc, 'w_V', num2str(wV)); set_param(mdl, 'StopTime', num2str(stopT));
    try
      out = sim(mdl); S = struct(); fs = 1e4;
      for k = 1:numel(vars)
        ts = out.(vars{k}); t = ts.Time(:); d = squeeze(ts.Data); if size(d, 1) ~= numel(t), d = d.'; end
        tu = (t(1):1/fs:t(end)).'; S.(vars{k}) = interp1(t, d, tu, 'linear'); S.t = tu;
      end
      S.info = struct('tag', ['oracle_' tag], 'Lg', Lg, 'wn_PLL', wn, 'w_V', wV, 'w_P', 5, 'StopTime', stopT, 'oracle', 'ideal instantaneous PCC angle (atan2 + pi/2) replaces the PLL angle; PI PLL keeps w', 'fs', fs);
      save(fullfile(wd, ['e3c_oracle_' tag '.mat']), '-struct', 'S', '-v7.3');
      m = S.t > S.t(end) - 3; P = S.PP; F = S.FF; IG = S.IG;
      fprintf('[%6.0f s] oracle %-8s Lg=%.1fmH wn=%3d wV=%4d | P mean=%.3f std=%.3f | f min=%.3f max=%.3f | |Ig|max=%.2f pu | %.0f s sim\n', ...
        toc(T0), tag, Lg*1e3, wn, wV, mean(P(m)), std(P(m)), min(F(m)), max(F(m)), max(max(abs(IG(m, :)))), toc(t1));
    catch ME
      fprintf('[%6.0f s] oracle %-8s FAILED: %s\n', toc(T0), tag, getReport(ME, 'basic', 'hyperlinks', 'off'));
    end
  end
end
