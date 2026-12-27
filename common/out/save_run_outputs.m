function save_run_outputs(result,folder)
r=result.final; b=r.body;
data=[b.t,b.x,b.z,b.vx,b.vz,b.Fx,b.Fz,r.s,r.sd,...
 r.angles,r.angularVelocity,r.tau,r.power,r.rpm,r.torqueLower,r.torqueUpper,...
 r.equilibriumResidual,r.exactToeResidual];
names={'t','x','z','vx','vz','Fx','Fz','ds','ds_dt',...
 'qh','qk','qa','dqh','dqk','dqa','tauH','tauK','powerH','powerK','rpmH','rpmK',...
 'tauLowerH','tauLowerK','tauUpperH','tauUpperK','geometryResidual','forceResidual','toeErrorX','toeErrorZ'};
writetable(array2table(data,'VariableNames',names),fullfile(folder,'trajectory.csv'));
writetable(array2table([b.Ts+b.flightTime,b.flightX,b.flightZ,b.flightVx,b.flightVz],...
 'VariableNames',{'t','x','z','vx','vz'}),fullfile(folder,'flight.csv'));
variableNames={'AmpH','thetaL','v','Duty'};
if numel(result.bestVariables)>=5, variableNames{5}='r0'; end % Old logs remain readable.
if numel(result.bestVariables)>=6, variableNames{6}='stanceScale'; end
if isfield(result.settings,'variableNames'), variableNames=result.settings.variableNames; end
writetable(array2table([result.bestVariables,b.speed,r.cot,r.energy,b.distance,b.T,b.Ts,b.Tf,r.maxViolation,result.valid],...
 'VariableNames',matlab.lang.makeUniqueStrings([variableNames,{'speed','CoT','energy','distance','period','stanceTime','flightTime','maxViolation','valid'}])),...
 fullfile(folder,'summary.csv'));
if isfield(b,'horizontalGRF')
 h=b.horizontalGRF;
 impulseMode=isfield(h,'absoluteImpulseTarget');
 amplitude=result.bestVariables(1);
 if impulseMode, amplitude=h.amplitude; end
 writetable(table((1:numel(h.knots))',h.knots,h.values,h.slopes,...
  amplitude*h.values,'VariableNames',{'index','time','shape','slope','Fx'}),...
  fullfile(folder,'horizontal_grf_control_points.csv'));
 if isfield(h,'beta')
  writetable(table((1:numel(h.knots))',h.beta,'VariableNames',{'index','beta'}),...
   fullfile(folder,'horizontal_grf_beta.csv'));
 end
 if impulseMode
 writetable(array2table(reshape(h.shapeConstraints,[],2),...
  'VariableNames',{'sign','nonzeroArea'}),fullfile(folder,'horizontal_grf_shape_constraints.csv'));
 writetable(table(h.k,h.absoluteImpulseTarget,h.amplitude,h.S0,h.Sx,h.CH,...
  h.amplitude*h.impulse,h.amplitude*h.signedLobeArea,...
  'VariableNames',{'k','Ix','Ax','S0','Sx','CH','netImpulse','signedLobeImpulse'}),...
  fullfile(folder,'horizontal_grf_summary.csv'));
 else
 writetable(array2table(reshape(h.shapeConstraints,[],3),...
  'VariableNames',{'sign','amplitude','nonzeroArea'}),fullfile(folder,'horizontal_grf_shape_constraints.csv'));
 writetable(table(h.k,h.j,h.impulse,h.normalizedImpulse,result.bestVariables(1)*h.impulse,...
  'VariableNames',{'k','j','shapeImpulse','normalizedImpulse','horizontalImpulse'}),...
  fullfile(folder,'horizontal_grf_summary.csv'));
 end
end
if isfield(b,'verticalGRF')
 h=b.verticalGRF;
 writetable(table((1:numel(h.knots))',h.knots,h.values,h.beta,h.slopes,h.amplitude*h.values,...
  'VariableNames',{'index','time','shape','beta','slope','Fz'}),fullfile(folder,'vertical_grf_control_points.csv'));
 writetable(table((1:numel(h.shapeConstraints))',h.shapeConstraints,...
  'VariableNames',{'segment','nonnegativeResidual'}),fullfile(folder,'vertical_grf_shape_constraints.csv'));
end
if isfield(r,'constraintChannels')
 names={'torqueUpperH','torqueUpperK','torqueLowerH','torqueLowerK',...
 'angleUpperH','angleUpperK','angleLowerH','angleLowerK','springUpper','springLower',...
 'rpmH','rpmK','height'};
 if size(r.constraintChannels,2)>=16
  names=[names,{'frictionPositive','frictionNegative','normalForce'}];
 end
 if size(r.constraintChannels,2)==14
  names=[names,{'toeAngleFromUp'}];
 elseif ismember(size(r.constraintChannels,2),[15 18])
  names=[names,{'toeAngleLower','toeAngleUpper'}];
 end
 writetable(array2table([b.t,r.constraintChannels],'VariableNames',[{'t'},names]),...
  fullfile(folder,'constraint_residuals.csv'));
end
plots=fullfile(folder,'plots'); if ~isfolder(plots), mkdir(plots); end
% Match the reference comparison plots in _logs/test/20261105_161428_342.
f=figure('Visible','off','Color','white','Units','pixels',...
 'Position',[100 100 1500 1125]); clean=onCleanup(@()close(f));
layout=tiledlayout(f,3,2,'TileSpacing','compact','Padding','compact');

ax=nexttile(layout); plot(ax,b.t,[b.x b.z],'LineWidth',2);
ylabel(ax,'$\mathrm{position}\;[\mathrm{m}]$','Interpreter','latex');
legend(ax,{'$x$','$z$'},'Location','best','Interpreter','latex');

ax=nexttile(layout); plot(ax,b.t,[b.Fx b.Fz],'LineWidth',2);
ylabel(ax,'$\mathrm{GRF}\;[\mathrm{N}]$','Interpreter','latex');
legend(ax,{'$F_x$','$F_z$'},'Location','best','Interpreter','latex');

ax=nexttile(layout); plot(ax,b.t,rad2deg(r.angles),'LineWidth',2);
ylabel(ax,'$\mathrm{angle}\;[\mathrm{deg}]$','Interpreter','latex');
legend(ax,{'$\mathrm{hip}$','$\mathrm{knee}$','$\mathrm{ankle}$'},...
 'Location','best','Interpreter','latex');

ax=nexttile(layout); c=stage1_swing_cycle(result);
if isempty(c)
 plot(ax,b.t,r.tau,'LineWidth',2);
else
 sw=c.sw;
 writetable(array2table([sw.t,b.Ts+sw.t,sw.q,sw.qd,sw.springDisplacement,sw.tau],...
  'VariableNames',{'swingTime','cycleTime','qh','qk','dqh','dqk','ds','tauH','tauK'}),...
  fullfile(folder,'swing.csv'));
 plot(ax,c.t,c.tau,'LineWidth',2); xlim(ax,[0 c.T]);
 xregion(ax,b.Ts,c.T,'FaceColor',[.65 .65 .65],'FaceAlpha',.22,'HandleVisibility','off');
 xlabel(ax,'time [s]');
end
ylabel(ax,'$\mathrm{torque}\;[\mathrm{N\,m}]$','Interpreter','latex');
legend(ax,{'$\mathrm{hip}$','$\mathrm{knee}$'},'Location','best','Interpreter','latex');

ax=nexttile(layout); plot(ax,b.t,r.s*1000,'LineWidth',2);
ylabel(ax,'$d_s\;[\mathrm{mm}]$','Interpreter','latex');
xlabel(ax,'$\mathrm{time}\;[\mathrm{s}]$','Interpreter','latex');

ax=nexttile(layout); plot(ax,b.t,r.power,'LineWidth',2);
ylabel(ax,'$\mathrm{power}\;[\mathrm{W}]$','Interpreter','latex');
xlabel(ax,'$\mathrm{time}\;[\mathrm{s}]$','Interpreter','latex');

set(findall(f,'Type','axes'),'FontSize',25,'LineWidth',1.5,...
 'TickLabelInterpreter','latex');
set(findall(f,'Type','legend'),'FontSize',25,'Interpreter','latex');
exportgraphics(f,fullfile(plots,'stance.png'),'Resolution',220);
savefig(f,fullfile(plots,'stance.fig'));
end
