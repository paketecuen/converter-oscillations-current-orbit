repo=fullfile(getenv('HOME'),'Documents','MATLAB','VSC_Lib','R2021a'); addpath(genpath(fullfile(repo,'Library')));
exdir=fullfile(repo,'Examples','2-Level','GFL','L-filter'); addpath(exdir); cd(exdir);
fn=50; Sn=1e6; Pn=1e6; Udcn=1500; Ts=20e-6;
mdl='GFL_test'; load_system(fullfile(exdir,[mdl '.slx']));
vsc=find_system(mdl,'SearchDepth',1,'MaskType','VSC'); vsc=vsc{1};
cl=[vsc '/Control loops']; pll=[cl '/PLL'];
fprintf('=== blocks inside %s ===\n',pll);
b=find_system(pll,'LookUnderMasks','all','FollowLinks','on','SearchDepth',1);
for k=2:numel(b)
  bt=get_param(b{k},'BlockType'); ph=get_param(b{k},'PortHandles'); 
  fprintf('  %-45s [%s]', strrep(b{k},[pll '/'],''), bt);
  if strcmp(bt,'Inport')||strcmp(bt,'Outport'), fprintf(' port=%s',get_param(b{k},'Port')); end
  for p=ph.Outport, ln=get_param(p,'Line'); if ln>0, dst=get_param(ln,'DstBlockHandle'); nm=''; for d=dst(:)', nm=[nm ' -> ' strrep(getfullname(d),[pll '/'],'')]; end; fprintf('%s',nm); end; end
  fprintf('\n');
end
fprintf('\n=== Control loops: inports/outports and what feeds the PLL ===\n');
ip=find_system(cl,'SearchDepth',1,'BlockType','Inport'); for k=1:numel(ip), fprintf('  in %s port %s\n',strrep(ip{k},[cl '/'],''),get_param(ip{k},'Port')); end
op=find_system(cl,'SearchDepth',1,'BlockType','Outport'); for k=1:numel(op), fprintf('  out %s port %s\n',strrep(op{k},[cl '/'],''),get_param(op{k},'Port')); end
ph=get_param(pll,'PortHandles');
for p=ph.Inport, ln=get_param(p,'Line'); if ln>0, fprintf('  PLL input <- %s (signal "%s")\n',strrep(getfullname(get_param(ln,'SrcBlockHandle')),[cl '/'],''),get_param(ln,'Name')); end; end
for p=ph.Outport, ln=get_param(p,'Line'); if ln>0, dst=get_param(ln,'DstBlockHandle'); fprintf('  PLL output "%s" ->',get_param(ln,'Name')); for d=dst(:)', fprintf(' %s',strrep(getfullname(d),[cl '/'],'')); end; fprintf('\n'); end; end
fprintf('\n=== Control loops subsystems ===\n'); s=find_system(cl,'SearchDepth',1,'BlockType','SubSystem'); for k=1:numel(s), fprintf('  %s\n',strrep(s{k},[cl '/'],'')); end
fprintf('\n=== PI PLL controller internals ===\n'); b2=find_system([pll '/PI PLL controller'],'LookUnderMasks','all','SearchDepth',1); for k=2:numel(b2), fprintf('  %-40s [%s]\n',strrep(b2{k},[pll '/PI PLL controller/'],''),get_param(b2{k},'BlockType')); end
