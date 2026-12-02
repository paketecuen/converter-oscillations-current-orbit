assignin('base','fn',50); assignin('base','Sn',1e6); assignin('base','Pn',1e6); assignin('base','Udcn',1500); assignin('base','Ts',20e-6);
repo=fullfile(getenv('HOME'),'Documents','MATLAB','VSC_Lib','R2021a'); addpath(genpath(fullfile(repo,'Library')));
exdir=fullfile(repo,'Examples','2-Level','GFL','L-filter'); addpath(exdir); cd(exdir);
mdl='GFL_test'; if bdIsLoaded(mdl), bdclose(mdl); end; load_system(fullfile(exdir,[mdl '.slx']));
vsc=find_system(mdl,'SearchDepth',1,'MaskType','VSC'); vsc=vsc{1}; pll=[vsc '/Control loops/PLL'];
dq=[pll '/abc2dq0_norm'];
fprintf('=== %s ===\n', dq); try, fprintf('MaskType=%s\n',get_param(dq,'MaskType')); mn=get_param(dq,'MaskNames'); mv=get_param(dq,'MaskValues'); for k=1:numel(mn), fprintf('  mask %s = %s\n',mn{k},mv{k}); end; catch, end
b=find_system(dq,'LookUnderMasks','all','FollowLinks','on');
for k=2:numel(b)
  bt=get_param(b{k},'BlockType'); nm=strrep(b{k},[dq '/'],''); extra='';
  switch bt
    case 'Gain', extra=['Gain=' get_param(b{k},'Gain')];
    case 'Fcn', extra=['Expr=' get_param(b{k},'Expr')];
    case 'Product', extra=['Inputs=' get_param(b{k},'Inputs')];
    case 'Sum', extra=['Inputs=' get_param(b{k},'Inputs')];
    case 'Trigonometry', extra=['Op=' get_param(b{k},'Operator')];
    case 'Constant', extra=['Value=' get_param(b{k},'Value')];
    case 'Inport', extra=['port=' get_param(b{k},'Port')];
    case 'Outport', extra=['port=' get_param(b{k},'Port')];
    case 'Demux', extra=['Outputs=' get_param(b{k},'Outputs')];
    case 'Mux', extra=['Inputs=' get_param(b{k},'Inputs')];
    case 'Selector', extra=['Indices=' get_param(b{k},'Indices')];
    case 'MATLABFcn', extra=['Fn=' get_param(b{k},'MATLABFcn')];
  end
  fprintf('  %-32s [%s] %s\n', strrep(nm,newline,' '), bt, strrep(extra,newline,' '));
end
% connections of the Mux feeding CosSinTheta: which trig (cos or sin) is input 1?
mx=find_system(pll,'LookUnderMasks','all','FollowLinks','on','SearchDepth',1,'BlockType','Mux'); mx=mx{1};
ph=get_param(mx,'PortHandles');
for i=1:numel(ph.Inport), ln=get_param(ph.Inport(i),'Line'); sb=get_param(ln,'SrcBlockHandle'); fprintf('Mux input %d <- %s (Operator %s)\n', i, strrep(get_param(sb,'Name'),newline,' '), get_param(sb,'Operator')); end
% PI PLL controller: what is vq's sign/path and w_set
pic=[pll '/PI PLL controller']; b2=find_system(pic,'LookUnderMasks','all','FollowLinks','on');
for k=2:numel(b2), bt=get_param(b2{k},'BlockType'); nm=strrep(b2{k},[pic '/'],''); extra='';
  switch bt, case 'Gain', extra=['Gain=' get_param(b2{k},'Gain')]; case 'Constant', extra=['Value=' get_param(b2{k},'Value')]; case 'Sum', extra=['Inputs=' get_param(b2{k},'Inputs')]; case 'Math', extra=['Op=' get_param(b2{k},'Operator')]; case 'Integrator', extra=['IC=' get_param(b2{k},'InitialCondition') ' limit=' get_param(b2{k},'LimitOutput')]; end
  fprintf('  PI: %-28s [%s] %s\n', strrep(nm,newline,' '), bt, extra); end
bdclose(mdl);
