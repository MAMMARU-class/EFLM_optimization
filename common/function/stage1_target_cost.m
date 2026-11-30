function J = stage1_target_cost(speed,cot,cfg)
% Selectable objective; legacy settings without objectiveKind keep their cost.
if isfield(cfg,'objectiveKind')
 switch char(cfg.objectiveKind)
  case {'maximize_speed','negative_speed_squared'}
   J=-speed.^2;
   return;
  case 'speed_cot_targets'
   % Use the historical weighted target cost below.
  case 'speed_cot_tradeoff'
   J=-cfg.w1*(speed/cfg.targetSpeed)+cfg.w2*(cot/cfg.targetCoT);
   return;
  case 'speed_target_min_cot'
   J=cfg.w1*(speed-cfg.targetSpeed).^2+cfg.w2*cot;
   return;
  otherwise
   error('EFLM:ObjectiveKind','Unknown objectiveKind: %s',char(cfg.objectiveKind));
 end
end
% Dimensionless squared relative errors; w1 is speed, w2 is CoT.
J=cfg.w1*((speed-cfg.targetSpeed)/cfg.targetSpeed).^2 ...
 +cfg.w2*((cot-cfg.targetCoT)/cfg.targetCoT).^2;
end
