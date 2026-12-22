function callback=stage6_solver_progress(label,maxIterations,stageName)
% Compact progress shared by lsqnonlin and fmincon.
if nargin<3, stageName='Stage 6'; end
started=tic;
callback=@update;
 function stop=update(~,values,state)
  stop=false;
  if strcmp(state,'iter') && values.iteration~=1 && mod(values.iteration,5)~=0
   return
  end
  if isfield(values,'constrviolation')
   detail=sprintf('cost %.6g | violation %.3g',values.fval,values.constrviolation);
  elseif isfield(values,'resnorm')
   detail=sprintf('squared violation sum %.6g',values.resnorm);
  else
   detail='';
  end
  progress=min(1,values.iteration/max(1,maxIterations));
  filled=floor(20*progress);
  fprintf('%s | %s [%s%s] %3.0f%% | iter %d/%d | %s | %.0f s\n',...
   stageName,label,repmat('=',1,filled),repmat(' ',1,20-filled),100*progress,...
   values.iteration,maxIterations,detail,toc(started));
  drawnow limitrate;
 end
end
