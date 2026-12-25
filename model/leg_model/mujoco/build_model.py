"""Build the fixed-base leg. Edit parameters.json to replace estimated geometry."""
import json
import math
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np

ROOT = Path(__file__).resolve().parent
cfg = json.loads((ROOT / 'parameters.json').read_text())
L, angles = cfg['lengths_m'], cfg['angles_deg']
def vec(a):
    return np.array([math.cos(a), 0, -math.sin(a)])
def s(v):
    return ' '.join(f'{x:.12g}' for x in v)
def add(parent, tag, **kw):
    return ET.SubElement(parent, tag, {k:str(v) for k,v in kw.items()})
def data(name):
    return json.loads(next((ROOT.parent/'info').glob(name+'_mass_properties.json')).read_text())
def inertia(body, name, offset_m=(0, 0, 0)):
    d=data(name); i=d['inertia_at_com_g_mm2']; c=d['center_of_mass_mm']
    com=np.array([c[k]*.001 for k in ('x','y','z')])+offset_m
    add(body,'inertial',pos=s(com),mass=d['mass_g']*.001,
        fullinertia=s([i[k]*1e-9 for k in ('xx','yy','zz','yx','zx','zy')]))
root=ET.Element('mujoco',model='EFLM fixed-base leg')
add(root,'compiler',angle='radian',meshdir='visual_meshes',inertiafromgeom='false')
add(root,'option',timestep='.000125',integrator='implicitfast',gravity='0 0 -9.81')
default=add(root,'default')
add(default,'joint',axis='0 1 0',damping='.03')
add(default,'geom',type='mesh',contype='0',conaffinity='0',rgba='.16 .16 .18 1')
add(default,'site',size='.003',rgba='1 .3 .1 1')
assets=add(root,'asset')
add(assets,'texture',name='bright_background',type='skybox',builtin='gradient',
    rgb1='.16 .18 .21',rgb2='.28 .30 .33',width='512',height='3072')
visual=add(root,'visual')
add(visual,'headlight',ambient='.30 .30 .30',diffuse='.40 .40 .40',specular='.12 .12 .12')
for name in ('body','hip_motor','thigh_L1','shank_L2','toe_L4','spring_link_upper','spring_link_lower'):
    add(assets,'mesh',name=name,file=name+'.stl')
world=add(root,'worldbody');add(world,'light',pos='0 -1 1',dir='0 1 -1',diffuse='.4 .4 .4',specular='.15 .15 .15')
body=add(world,'body',name='body',pos='0 0 0')
# Rotate CAD geometry and its mass properties together, keeping the model frame fixed.
body_cad=add(body,'body',name='body_cad',euler=s(np.radians(cfg['body_cad_rotation_deg'])))
inertia(body_cad,'body')
add(body_cad,'geom',mesh='hip_motor',rgba='.26 .26 .28 1')
add(body_cad,'geom',mesh='body',rgba='.26 .26 .28 1');add(body,'site',name='body_origin',pos='0 0 0')
boom_config = cfg['boom']
boom = add(body, 'body', name='boom', pos='0 0 0')
boom_mass = boom_config['mass_kg']
boom_radius = boom_config['radius_m']
diameter_inertia = boom_mass * boom_radius**2 / 4
add(boom, 'inertial', pos='0 0 0', mass=boom_mass,
    diaginertia=s([diameter_inertia, 2 * diameter_inertia, diameter_inertia]))
add(boom, 'geom', name='boom_disk', type='cylinder',
    size=s([boom_radius, boom_config['visual_thickness_m'] / 2]),
    quat=s([math.sqrt(.5), math.sqrt(.5), 0, 0]),
    contype='0', conaffinity='0', rgba='.52 .57 .62 .35')
add(body,'site',name='O',pos=s(cfg['hip_origin_in_body_m']))
a,b,c=[math.radians(angles[k]) for k in ('thigh','shank','toe')]
thigh=add(body,'body',name='thigh',pos=s(cfg['hip_origin_in_body_m']),euler=s([0,a,0]));inertia(thigh,'thigh_L1')
add(thigh,'joint',name='hip');add(thigh,'geom',mesh='thigh_L1',rgba='.26 .26 .28 1')
add(thigh,'site',name='A',pos=s([L['thigh_spring_x'],0,0]))
shank=add(thigh,'body',name='shank',pos=s([L['thigh'],0,0]),euler=s([0,b-a,0]));inertia(shank,'shank_L2')
add(shank,'joint',name='knee');add(shank,'geom',mesh='shank_L2');add(shank,'site',name='B')
toe=add(shank,'body',name='toe',pos=s([L['shank'],0,0]),euler=s([0,c-b,0]));inertia(toe,'toe_L4')
add(toe,'joint',name='ankle');add(toe,'geom',mesh='toe_L4');add(toe,'site',name='C')
add(toe,'site',name='Y',pos=s([L['toe'],0,0]));add(toe,'site',name='D',pos=s([L['toe_spring_x'],0,0]))
# The CAD 80 mm dimension is C to the terminal axle center, not pad surface.
# A mass-neutral contact pad: the toe's explicit inertial remains the supplied CAD value.
pad=cfg['toe_pad']; radius=pad['diameter_m']/2
inner_radius=pad['inner_diameter_m']/2
assert 0 < inner_radius < radius and pad['width_m'] > 0
# Convex annular sectors preserve the bore for MuJoCo collision detection.
# A single concave ring mesh would have a solid convex collision hull.
n=pad['segments']; step=2*math.pi/n
vertices=[(r*math.cos(t),y,r*math.sin(t))
          for y in (-pad['width_m']/2,pad['width_m']/2)
          for r in (inner_radius,radius) for t in (0,step)]
add(assets,'mesh',name='toe_pad_sector',vertex=s(np.array(vertices).ravel()))
for k in range(n):
    add(toe,'geom',name=f'toe_pad_{k:02d}',type='mesh',mesh='toe_pad_sector',
        pos=s([L['toe'],0,0]),euler=s([0,k*step,0]),
        rgba=s(pad['rgba']),contype='1',conaffinity='1',friction='1 .005 .0001')
add(toe,'site',name='toe_pad_tip',pos=s([L['toe']+radius,0,0]))
A=L['thigh_spring_x']*vec(a)
D=L['thigh']*vec(a)+L['shank']*vec(b)+L['toe_spring_x']*vec(c)
delta=D-A; length=np.linalg.norm(delta); angle=math.atan2(-delta[2],delta[0])
upper=add(thigh,'body',name='spring_upper',pos=s([L['thigh_spring_x'],0,0]),euler=s([0,angle-a,0]))
add(upper,'joint',name='spring_pivot')
# Assign the assembly mass properties to the upper part.
inertia(upper,'spring_link_L3',cfg['spring_upper_mesh_offset_m'])
# CAD cylinder axis is at Y=15.50 mm; align it with the slider axis.
add(upper,'geom',mesh='spring_link_upper',pos=s(cfg['spring_upper_mesh_offset_m']),rgba='.75 .75 .78 1')
lower=add(upper,'body',name='spring_lower',pos=s([length,0,0]),euler=s([0,math.pi,0]))
# MuJoCo requires positive inertial values on a body with a joint.
add(lower,'joint',name='spring_extension',type='slide',axis='-1 0 0',damping='1',armature='0.001')
add(lower,'inertial',pos='0 0 0',mass='1e-6',diaginertia='1e-10 1e-10 1e-10')
add(lower,'geom',mesh='spring_link_lower',rgba='.8 .8 .85 1');add(lower,'site',name='spring_D')
eq=add(root,'equality');add(eq,'connect',site1='spring_D',site2='D',solref='.00025 1',solimp='.9999 .9999 .001')
act=add(root,'actuator')
for joint in ('hip','knee','ankle'):
    add(act,'motor',name=joint+'_torque',joint=joint,gear='1')
ET.indent(root)
ET.ElementTree(root).write(ROOT/'leg.xml',encoding='utf-8',xml_declaration=True)
print(ROOT/'leg.xml')
