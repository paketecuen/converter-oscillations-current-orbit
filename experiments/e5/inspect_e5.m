assignin('base','fn',50); assignin('base','Sn',1e6); assignin('base','Pn',1e6); assignin('base','Udcn',1500); assignin('base','Ts',20e-6);
repo=fullfile(getenv('HOME'),'Documents','MATLAB','VSC_Lib','R2021a'); addpath(genpath(fullfile(repo,'Library')));
% ---------------- GFM_CC ----------------
exdir=fullfile(repo,'Examples','2-Level','GFM','LCL-filter'); addpath(exdir); cd(exdir);
mdl='GFM_CC'; if bdIsLoaded(mdl), bdclose(mdl); end; load_system(fullfile(exdir,[mdl '.slx']));
fprintf('=== GFM_CC InitFcn: %s\n', strrep(get_param(mdl,'InitFcn'),newline,' | '));
fprintf('=== GFM_CC solver: %s  FixedStep=%s  StopTime=%s\n', get_param(mdl,'Solver'), get_param(mdl,'FixedStep'), get_param(mdl,'StopTime'));
vsc=find_system(mdl,'SearchDepth',1,'MaskType','VSC'); vsc=vsc{1};
mn=get_param(vsc,'MaskNames'); mv=get_param(vsc,'MaskValues'); mp=get_param(vsc,'MaskPrompts');
fprintf('=== VSC mask (%s) ===\n', strrep(vsc,newline,' ')); for k=1:numel(mn), fprintf('  %-14s = %-30s %s\n',mn{k},mv{k},strrep(mp{k},newline,' ')); end
pg=find_system(mdl,'LookUnderMasks','all','MaskType','powergui'); if isempty(pg), pg=find_system(mdl,'LookUnderMasks','all','Name','powergui'); end
for k=1:numel(pg), fprintf('powergui %s: SimulationMode=%s SampleTime=%s\n', pg{k}, get_param(pg{k},'SimulationMode'), get_param(pg{k},'SampleTime')); end
ub=find_system(mdl,'LookUnderMasks','all','FollowLinks','on','MaskType','Universal Bridge');
for k=1:numel(ub), fprintf('Universal Bridge: %s\n   Device=%s  Arms=%s\n', strrep(ub{k},newline,' '), get_param(ub{k},'Device'), get_param(ub{k},'Arms')); end
pw=find_system(mdl,'LookUnderMasks','all','FollowLinks','on','Regexp','on','MaskType','PWM.*');
for k=1:numel(pw), fprintf('PWM block: %s [%s]\n', strrep(pw{k},newline,' '), get_param(pw{k},'MaskType')); mn2=get_param(pw{k},'MaskNames'); mv2=get_param(pw{k},'MaskValues'); for j=1:numel(mn2), fprintf('     %-18s = %s\n',mn2{j},mv2{j}); end; end
% mask init snippet mentioning Detailed / fpwm / Ts
mi=get_param(vsc,'MaskInitialization'); L=strsplit(mi,newline); for k=1:numel(L), if ~isempty(regexpi(L{k},'detail|fpwm|Ts\b|switch')), fprintf('  maskinit: %s\n', L{k}); end; end
bdclose(mdl);
% ---------------- GFL_test bridge ----------------
exdir=fullfile(repo,'Examples','2-Level','GFL','L-filter'); addpath(exdir); cd(exdir);
mdl='GFL_test'; if bdIsLoaded(mdl), bdclose(mdl); end; load_system(fullfile(exdir,[mdl '.slx']));
fprintf('\n=== GFL_test solver: %s  FixedStep=%s\n', get_param(mdl,'Solver'), get_param(mdl,'FixedStep'));
pg=find_system(mdl,'LookUnderMasks','all','Name','powergui'); for k=1:numel(pg), fprintf('powergui %s: SimulationMode=%s SampleTime=%s\n', pg{k}, get_param(pg{k},'SimulationMode'), get_param(pg{k},'SampleTime')); end
ub=find_system(mdl,'LookUnderMasks','all','FollowLinks','on','MaskType','Universal Bridge');
for k=1:numel(ub)
  fprintf('Universal Bridge: %s\n', strrep(ub{k},newline,' ')); mn2=get_param(ub{k},'MaskNames'); mv2=get_param(ub{k},'MaskValues'); for j=1:numel(mn2), fprintf('     %-18s = %s\n',mn2{j},mv2{j}); end
  ph=get_param(ub{k},'PortHandles'); fprintf('   ports: in=%d out=%d lconn=%d rconn=%d\n', numel(ph.Inport), numel(ph.Outport), numel(ph.LConn), numel(ph.RConn));
  for p=ph.Inport, ln=get_param(p,'Line'); if ln>0, sb=get_param(ln,'SrcBlockHandle'); fprintf('   input <- %s [%s] signal "%s"\n', strrep(getfullname(sb),newline,' '), get_param(sb,'BlockType'), get_param(ln,'Name')); end; end
  parent=get_param(ub{k},'Parent'); fprintf('   parent: %s\n', strrep(parent,newline,' '));
  bb=find_system(parent,'LookUnderMasks','all','FollowLinks','on','SearchDepth',1); for j=2:numel(bb), fprintf('      %-40s [%s]\n', strrep(strrep(bb{j},[parent '/'],''),newline,' '), get_param(bb{j},'BlockType')); end
end
bdclose(mdl);
