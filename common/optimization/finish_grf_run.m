function result=finish_grf_run(result,folder,cfg,p)
springEnabled=~isfield(cfg,'springEnabled') || cfg.springEnabled;
if cfg.layoutVersion==3
 old=result.final.body.bspline;
 result.final.body.bspline.absoluteImpulse=result.final.body.Ts*spline_absolute_area(old.cx,old.knotsX);
end
save(fullfile(folder,'result.mat'),'result','-v7');
export=result; export.final.body=rmfield(export.final.body,{'horizontalGRF','verticalGRF'});
save_run_outputs(export,folder);
if cfg.layoutVersion==4, g=result.final.body.grf; else, g=result.final.body.bspline; end
for axis={'x','z'}
 label=axis{1}; c=g.(['c' label]); amplitude=g.(['A' label]);
 writetable(table((0:numel(c)-1)',c,amplitude*c,...
  'VariableNames',{'controlIndex','coefficient','forceCoefficientN'}),...
  fullfile(folder,['grf_' label '_controls.csv']));
end
fid=fopen(fullfile(folder,'report.txt'),'w');
fprintf(fid,'Stage1, layout %d\n',cfg.layoutVersion);
if springEnabled
 fprintf(fid,'Spring link: elastic\n');
else
 fprintf(fid,'Spring link: rigid at reference length\n');
end
if isfield(cfg,'objectiveKind'), fprintf(fid,'Objective: %s\n',cfg.objectiveKind); end
fprintf(fid,'Variables: %d; equalities: 2; effective dimension: %d\n',numel(cfg.initial),numel(cfg.initial)-2);
fprintf(fid,'Broad: %d/%d starts at %d nodes; narrow: %d at %d nodes; checkpoint: %d starts\n',...
 result.stageStats.global.starts,cfg.broadStarts,cfg.nodes,result.stageStats.local.starts,cfg.narrowNodes,cfg.save_interval);
fprintf(fid,'Narrow boxes: %d/%d; planned starts per box: %d\n',...
 size(result.stageStats.local.centers,1),result.settings.narrowCenterCount,cfg.localStarts);
fprintf(fid,'Narrow starts skipped by screening: %d\n',result.stageStats.local.skippedStarts);
fprintf(fid,'Status: %s\nCost: %.12g\nSpeed: %.12g\nCoT: %.12g\nMax violation: %.12g\n',...
 result.status,result.final.objective,result.final.body.speed,result.final.cot,result.final.maxViolation);
fprintf(fid,'Broad seconds: %.9g\nNarrow seconds: %.9g\n',result.stageStats.global.elapsed,result.stageStats.local.elapsed);
if cfg.layoutVersion==4
 a=result.bestVariables;
 ix=cfg.index;
 duty=result.final.body.Ts/result.final.body.T;
 fprintf(fid,'\nSelected parameters\n');
 fprintf(fid,'T_st [s]: %.15g\nDuty [-]: %.15g\nv_x(0) [m/s]: %.15g\ntheta_L [rad]: %.15g\nr(0) [m]: %.15g\n',...
  a(ix.stanceTime),duty,a(1),a(2),a(ix.r0));
 if isfield(result,'swing')
  fprintf(fid,'T_sw [s]: %.15g\nFlight per step [s]: %.15g\n',...
   result.final.body.Ts+2*result.final.body.Tf,result.final.body.Tf);
 end
 for axis={'x','z'}
  label=axis{1}; c=g.(['c' label]); amplitude=g.(['A' label]);
  fprintf(fid,'\n%s GRF control points (index, coefficient, force [N])\n',upper(label));
  for j=1:numel(c)
   fprintf(fid,'%d, %.15g, %.15g\n',j-1,c(j),amplitude*c(j));
  end
 end
end
fclose(fid);
if cfg.video
 render_eflm_video(result,folder);
 render_cycle_dashboard_video(result,folder);
end
fprintf('Saved: %s\n',folder);
end
