function p=multibody_parameters(p,includeLinks,mergeSpring)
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

p.springMassMergedIntoL2=mergeSpring;
if ~mergeSpring, return; end
% Freeze spring-link mass properties relative to L2 at the CAD reference pose.
angles=deg2rad([mount.angles_deg.thigh,mount.angles_deg.shank,mount.angles_deg.toe]);
rotation=@(a) [cos(a),sin(a);-sin(a),cos(a)];
springOrigin=rotation(angles(1))*[p.L1-p.LD;0];
knee=rotation(angles(1))*[p.L1;0];
springEnd=knee+rotation(angles(2))*[p.L2;0]-rotation(angles(3))*[p.LB;0];
axis=springEnd-springOrigin;
springRotation=rotation(atan2(-axis(2),axis(1)));
springCOM=rotation(angles(2))'*(springOrigin+springRotation*p.linkCOM(5,:)'-knee);
shankCOM=p.linkCOM(3,:)';
masses=p.linkMass([3,5]);
centers=[shankCOM,springCOM];
combinedCOM=centers*masses/sum(masses);
p.linkInertia(3)=sum(p.linkInertia([3,5])+masses.*sum((centers-combinedCOM).^2,1)');
p.linkCOM(3,:)=combinedCOM';
p.linkMass(3)=sum(masses);
p.linkMass(5)=0;
p.linkInertia(5)=0;
p.linkCOM(5,:)=[0,0];
p.springMergeReferenceAngles=angles;
end
