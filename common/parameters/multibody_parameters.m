function p=multibody_parameters(p,includeLinks)
% CAD mass properties in SI units, ordered for the planar EFLM equations.
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
modelFolder=fullfile(root,'model','leg_model');
rows=readtable(fullfile(modelFolder,'info','link_mass_properties.csv'));
names={'body','thigh','shank','toe','spring_link'};
[found,order]=ismember(names,rows.body_id);
assert(all(found),'EFLM:MassProperties','Missing required CAD link mass properties.');
rows=rows(order,:);
mount=jsondecode(fileread(fullfile(modelFolder,'mujoco','parameters.json')));
p.m=sum([rows.mass_kg;mount.boom.mass_kg]);
if ~includeLinks, return; end
p.boomMass=mount.boom.mass_kg;
p.boomRadius=mount.boom.radius_m;
p.linkMass=[rows.mass_kg;p.boomMass];
p.linkInertia=[rows.inertia_yy_at_com_kg_m2;p.boomMass*p.boomRadius^2/2];
p.linkCOM=[rows.com_x_m,rows.com_z_m;0,0];
% The planar reduction currently supports the documented Z half-turn mount.
assert(isequal(mount.body_cad_rotation_deg(:)',[0 0 180]),...
 'EFLM:BodyMount','Planar mass mapping requires the documented body mount.');
p.linkCOM(1,1)=-p.linkCOM(1,1);

end
