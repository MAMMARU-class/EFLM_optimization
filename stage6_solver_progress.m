function callback=stage6_solver_progress(label,maxIterations,stageName,physicalViolation)
% Compact progress shared by lsqnonlin and fmincon.
if nargin<3, stageName='Stage 6'; end
if nargin<4, physicalViolation=[]; end
started=tic;
lastWidth=0;
callback=@update;
 function stop=update(x,values,state)
  stop=false;
  if strcmp(state,'done')
   if lastWidth>0, fprintf(1,'\n'); end
   lastWidth=0;
   return
  end
  if ~strcmp(state,'init') && values.iteration~=1 && mod(values.iteration,5)~=0
   return
  end
  if ~isempty(physicalViolation)
   detail=sprintf('cost %.6g | physical violation %.6g',values.fval,physicalViolation(x));
  elseif isfield(values,'constrviolation')
   detail=sprintf('cost %.6g | violation %.3g',values.fval,values.constrviolation);
  elseif isfield(values,'resnorm')
   detail=sprintf('squared violation sum %.6g',values.resnorm);
  else
   detail='';
  end
  progress=min(1,values.iteration/max(1,maxIterations));
  filled=floor(20*progress);
  line=sprintf('%s | %s [%s%s] %3.0f%% | iter %d/%d | %s | %.0f s',...
   stageName,label,repmat('=',1,filled),repmat(' ',1,20-filled),100*progress,...
   values.iteration,maxIterations,detail,toc(started));
  if lastWidth>0, fprintf(1,'%s',repmat(char(8),1,lastWidth)); end
  padding=max(0,lastWidth-numel(line));
  fprintf(1,'%s%s',line,repmat(' ',1,padding));
  lastWidth=numel(line)+padding;
  drawnow limitrate;
 end
end
