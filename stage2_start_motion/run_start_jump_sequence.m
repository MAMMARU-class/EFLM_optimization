function result=run_start_jump_sequence(p,cfg,folder)
% Sequential optimization. Every jump completes broad then narrow before the next.
result=[]; target=cfg.target; jumps=cell(cfg.jumpCount,1); timeOffset=0; footOffset=0;
initial=struct('x',0,'z',cfg.initialLegLength,'vx',0,'vz',0,'forceZ',p.m*p.g);
try
 tab=build_exact_geometry_cache(p);
 initialStatic=initial_start_equilibrium(p,tab,cfg);
 save(fullfile(folder,'initial_static.mat'),'initialStatic');
 prepare_optimization_pool(cfg);
 warningGuard=onCleanup(@()bspline_warning_mode('restore',cfg)); %#ok<NASGU>
 bspline_warning_mode('disable',cfg);
 for step=1:cfg.jumpCount
  stepCfg=cfg; stepCfg.jumpIndex=step; stepCfg.initialState=initial;
  stepCfg.target=start_jump_target(cfg,step);
  stepCfg.minimumNecessaryTime=(abs(stepCfg.target.vx-initial.vx)/p.frictionCoefficient...
   -(target.vz-initial.vz))/p.g;
  stepFolder=fullfile(folder,sprintf('jump_%03d',step));
  if ~isfolder(stepFolder), mkdir(stepFolder); end
  settingsPath=fullfile(stepFolder,'settings.mat');
  if isfile(settingsPath)
   saved=load(settingsPath,'cfg');
   if ~isequaln(saved.cfg,stepCfg)
    error('EFLM:ResumeSettings',...
     'Jump %d was saved with a different landing-pose schedule. Start a new stage2 run; its checkpoints cannot be reused.',step);
   end
  else
   value=struct('cfg',stepCfg,'p',p); atomic(settingsPath,value);
  end
  fprintf('Jump %d/%d: target vx=%.6g, vz=%.6g m/s, next leg angle=%.6g deg\n',...
   step,cfg.jumpCount,stepCfg.target.vx,target.vz,rad2deg(stepCfg.target.legAngle));
  if stepCfg.stanceTime(2)/stepCfg.duty(1)<stepCfg.minimumNecessaryTime
   error('EFLM:InfeasibleTiming','Jump %d requires T >= %.6g s; timing bounds are too short.',step,stepCfg.minimumNecessaryTime);
  end
  resultPath=fullfile(stepFolder,'result.mat');
  if isfile(resultPath)
   saved=load(resultPath,'result'); one=saved.result;
  else
   one=optimize_start_motion(p,tab,stepCfg,stepFolder);
   one.sequenceTimeOffset=timeOffset; one.sequenceFootOffset=footOffset;
   atomic(resultPath,struct('result',one));
  end
  % Output can be regenerated after interruption without rerunning optimization.
  if ~isfile(fullfile(stepFolder,'outputs_complete.mat'))
   export=one; export.final.body=rmfield(export.final.body,{'horizontalGRF','verticalGRF'});
   save_run_outputs(export,stepFolder);
   for axis={'x','z'}
    c=one.final.body.grf.(['c' axis{1}]);
    writetable(table((0:numel(c)-1)',c,'VariableNames',{'controlIndex','forceN'}),...
     fullfile(stepFolder,['bspline_' axis{1} '_controls.csv']));
   end
   fid=fopen(fullfile(stepFolder,'report.txt'),'w');
   fprintf(fid,'Jump %d/%d\nStatus: %s\nTarget vx: %.12g\nTarget vz: %.12g\nWork: %.12g J\nMax violation: %.12g\n',...
    step,cfg.jumpCount,one.status,stepCfg.target.vx,target.vz,one.final.energy,one.final.maxViolation);
   startAngle=atan2(-stepCfg.initialState.x,stepCfg.initialState.z);
   fprintf(fid,'Start leg length: %.12g m; start leg angle: %.12g deg\n',...
    hypot(stepCfg.initialState.x,stepCfg.initialState.z),rad2deg(startAngle));
   fprintf(fid,'Landing target leg length: %.12g m; leg angle: %.12g deg\n',...
    stepCfg.target.legLength,rad2deg(stepCfg.target.legAngle));
   fprintf(fid,'Broad: %d starts, %d feasible; narrow: %d starts, %d feasible\n',...
    one.stageStats.broad.starts,one.stageStats.broad.feasibleStarts,...
    one.stageStats.narrow.starts,one.stageStats.narrow.feasibleStarts);
   fprintf(fid,'Landing residual [z vx vz]: %.12g %.12g %.12g\n',one.final.terminalResidual);
   fclose(fid);
   if cfg.video, render_cycle_dashboard_video(one,stepFolder); end
   atomic(fullfile(stepFolder,'outputs_complete.mat'),struct('complete',true));
  end
  if ~one.valid, error('EFLM:NoSolution','Jump %d is infeasible; subsequent jumps were not started.',step); end
  jumps{step}=one;
  b=one.final.body;
  timeOffset=timeOffset+b.T; footOffset=footOffset+b.landingFootX;
  % The optimized landing must meet this fixed pose within constraint tolerance.
  % Use its exact prescribed coordinates for the next stance; carry velocities.
  initial=struct('x',stepCfg.target.xRelative,'z',stepCfg.target.z,...
   'vx',b.flightVx(end),'vz',b.flightVz(end),'forceZ',0);
 end
 result=struct('settings',cfg,'parameters',p,'jumps',{jumps},'valid',true,...
  'status','all_jumps_feasible','totalTime',timeOffset,...
  'totalWork',sum(cellfun(@(r)r.final.energy,jumps)));
 atomic(fullfile(folder,'result.mat'),struct('result',result));
 fid=fopen(fullfile(folder,'report.txt'),'w');
 fprintf(fid,'Sequential B-spline start motion\nJumps: %d\nStatus: %s\nTotal time: %.12g s\nTotal work: %.12g J\n',...
  cfg.jumpCount,result.status,result.totalTime,result.totalWork);
 for step=1:cfg.jumpCount
  fprintf(fid,'Jump %d: target vx %.12g, target vz %.12g, work %.12g J\n',...
   step,jumps{step}.settings.target.vx,target.vz,jumps{step}.final.energy);
 end
 fclose(fid);
catch ME
 fid=fopen(fullfile(folder,'error.txt'),'w'); fprintf(fid,'%s\n',getReport(ME,'extended')); fclose(fid);
 fprintf('Stage2 stopped: %s\nResume using the parent folder: %s\n',ME.message,folder);
 result=[];
end
end
function atomic(path,value)
tmp=[path '.tmp']; save(tmp,'-struct','value','-v7'); movefile(tmp,path,'f');
end
