assignin('base','fn',50); assignin('base','Sn',1e6); assignin('base','Pn',1e6); assignin('base','Udcn',1500); assignin('base','Ts',20e-6);
load_system('powerlib');
pw=find_system('powerlib','LookUnderMasks','all','FollowLinks','on','Regexp','on','Name','^PWM Generator \(2-Level\)$');
fprintf('PWM blocks found: %d\n',numel(pw)); for k=1:numel(pw), fprintf('  %s\n',strrep(pw{k},newline,' ')); end
if ~isempty(pw), mn=get_param(pw{1},'MaskNames'); mv=get_param(pw{1},'MaskValues'); mp=get_param(pw{1},'MaskPrompts'); for j=1:numel(mn), fprintf('   %-16s = %-30s %s\n',mn{j},mv{j},strrep(mp{j},newline,' ')); end
  st=get_param(pw{1},'MaskStyles'); for j=1:numel(st), if contains(st{j},'popup'), fprintf('   popup %s: %s\n',mn{j},st{j}); end; end
end
% GFL_test bridge subsystem details: Saturation limits, mp3 gain, Uref path
repo=fullfile(getenv('HOME'),'Documents','MATLAB','VSC_Lib','R2021a'); addpath(genpath(fullfile(repo,'Library')));
exdir=fullfile(repo,'Examples','2-Level','GFL','L-filter'); addpath(exdir); cd(exdir);
mdl='GFL_test'; if bdIsLoaded(mdl), bdclose(mdl); end; load_system(fullfile(exdir,[mdl '.slx']));
ub=find_system(mdl,'LookUnderMasks','all','FollowLinks','on','MaskType','Universal Bridge'); ub=ub{1}; parent=get_param(ub,'Parent');
sat=[parent '/Saturation']; fprintf('Saturation limits: upper=%s lower=%s\n',get_param(sat,'UpperLimit'),get_param(sat,'LowerLimit'));
fprintf('mp3 gain: %s\n',get_param([parent '/mp3'],'Gain'));
ph=get_param(sat,'PortHandles'); ln=get_param(ph.Inport(1),'Line'); sb=get_param(ln,'SrcBlockHandle'); fprintf('Saturation <- %s\n',strrep(getfullname(sb),newline,' '));
ph=get_param([parent '/mp3'],'PortHandles'); ln=get_param(ph.Inport(1),'Line'); sb=get_param(ln,'SrcBlockHandle'); fprintf('mp3 <- %s\n',strrep(getfullname(sb),newline,' '));
ln=get_param(ph.Outport(1),'Line'); db=get_param(ln,'DstBlockHandle'); for d=db(:)', fprintf('mp3 -> %s\n',strrep(getfullname(d),newline,' ')); end
% device popup options of the Universal Bridge
st=get_param(ub,'MaskStyles'); mn=get_param(ub,'MaskNames'); for j=1:numel(mn), if strcmp(mn{j},'Device'), fprintf('Device popup: %s\n',st{j}); end; end
% how Ts is used: model fixed step and controller sample times (search for 'Ts' in sample-time parameters)
cfg=getActiveConfigSet(mdl); fprintf('FixedStep=%s Solver=%s\n',get_param(cfg,'FixedStep'),get_param(cfg,'Solver'));
bdclose(mdl);
% GFM_CC: popup options of bridge_type and a very short detailed run to check it simulates
exdir=fullfile(repo,'Examples','2-Level','GFM','LCL-filter'); addpath(exdir); cd(exdir);
mdl='GFM_CC'; if bdIsLoaded(mdl), bdclose(mdl); end; load_system(fullfile(exdir,[mdl '.slx'])); set_param(mdl,'InitFcn','');
vsc=find_system(mdl,'SearchDepth',1,'MaskType','VSC'); vsc=vsc{1}; st=get_param(vsc,'MaskStyles'); mn=get_param(vsc,'MaskNames'); for j=1:numel(mn), if strcmp(mn{j},'bridge_type'), fprintf('bridge_type popup: %s\n',st{j}); end; end
set_param(vsc,'bridge_type','Detailed (switches included)'); set_param(mdl,'StopTime','0.1','ReturnWorkspaceOutputs','on');
t0=tic; try, out=sim(mdl); fprintf('GFM_CC detailed 0.1 s OK in %.1f s; tout samples=%d (mean step %.2e s)\n',toc(t0),numel(out.tout),mean(diff(out.tout))); catch ME, fprintf('GFM_CC detailed FAILED: %s\n',ME.message); end
bdclose(mdl);
