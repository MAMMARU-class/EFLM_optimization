function p=multibody_parameters(p,includeLinks,mergeSpring)
% CAD mass properties in SI units, ordered for the planar EFLM equations.
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
modelFolder=fullfile(root,'model','leg_model');
rows=readtable(fullfile(modelFolder,'info','link_mass_properties.csv'));
names={'thigh','shank','toe','spring_upper','spring_lower'};
[found,order]=ismember(names,rows.body_id);
assert(all(found),'EFLM:MassProperties','Missing required CAD link mass properties.');
rows=rows(order,:);
mount=jsondecode(fileread(fullfile(modelFolder,'mujoco','parameters.json')));
p.bodyCAD=jsondecode(fileread(fullfile(modelFolder,'info','body_biped_mass_properties.json')));
p.motorCAD=jsondecode(fileread(fullfile(modelFolder,'info','hip_motor_mass_properties.json')));
p.movingLegMass=sum(rows.mass_kg);
p.boomMass=mount.boom.mass_kg;
p.boomRadius=mount.boom.radius_m;
if includeLinks
 p.linkMass=[0;rows.mass_kg(1:4);p.boomMass;rows.mass_kg(5)];
 p.linkInertia=[0;rows.inertia_yy_at_com_kg_m2(1:4);p.boomMass*p.boomRadius^2/2;rows.inertia_yy_at_com_kg_m2(5)];
 p.linkCOM=[0 0;rows.com_x_m(1:4),rows.com_z_m(1:4);0,0;rows.com_x_m(5),rows.com_z_m(5)];
end
p=apply_hip_motor_mass(p,1);
if ~includeLinks, return; end

% Keep the boom at index 6 for saved trajectories.
p.springMassMergedIntoL2=false;
p.splitSpring=true;
end
