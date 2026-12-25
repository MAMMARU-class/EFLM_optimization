"""Build the body-centred biped from the single-leg template."""
from pathlib import Path
import json
import xml.etree.ElementTree as ET
from copy import deepcopy
import mujoco as mj

base = Path(__file__).resolve().parent
root = ET.parse(base/'leg.xml').getroot()
root.set('model','EFLM biped')
world = root.find('worldbody')
old = world.find('body')
world.remove(old)
assets = root.find('asset')
eq, act = root.find('equality'), root.find('actuator')
eq.clear()
act.clear()
add = ET.SubElement
black = old.find(".//geom[@mesh='thigh_L1']").get('rgba')

def numbers(v):
    return ' '.join(f'{n:.12g}' for n in v)

def inertia(b, name):
    d = json.loads((base.parent/'info'/(name+'_mass_properties.json')).read_text())
    c, i = d['center_of_mass_mm'], d['inertia_at_com_g_mm2']
    add(b,'inertial',mass=str(d['mass_g']/1000),pos=numbers(c[k]/1000 for k in 'xyz'),
        fullinertia=numbers(i[k]*1e-9 for k in ('xx','yy','zz','yx','zx','zy')))

# CAD X,Y,Z -> world Y,Z,X. The root stays at the world origin.
body = add(world,'body',name='body',quat='.5 .5 .5 .5')
inertia(body,'body_biped')
add(body,'geom',mesh='body',rgba=black)
add(body,'site',name='body_origin')
for side, sign in [('left',1),('right',-1)]:
    prefix = side+'_'
    motor = add(body,'body',name=prefix+'hip_motor',pos=numbers([sign*.012,0,0]),
                quat='1 0 0 0' if sign==1 else '0 0 1 0')
    inertia(motor,'hip_motor')
    add(motor,'geom',mesh='hip_motor',rgba=black)
    # Leg X,Y,Z -> CAD Z,X,Y. Local Y is the hinge axis.
    mount = add(body,'body',name=prefix+'mount',pos=numbers([sign*(.012+.0402),0,0]),
                quat='.5 -.5 -.5 -.5')
    add(mount,'site',name=prefix+'O')
    leg = deepcopy(old.find("body[@name='thigh']"))
    leg.set('pos','0 0 0')
    mount.append(leg)
    for el in leg.iter():
        if el.get('name'):
            el.set('name',prefix+el.get('name'))
        if sign==1:
            if el.get('pos'):
                x,y,z = map(float,el.get('pos').split())
                el.set('pos',numbers([x,-y,z]))
            if el.get('fullinertia'):
                xx,yy,zz,xy,xz,yz = map(float,el.get('fullinertia').split())
                el.set('fullinertia',numbers([xx,yy,zz,-xy,xz,-yz]))
            if el.get('mesh') and el.get('mesh')!='toe_pad_sector':
                mesh = el.get('mesh')+'_mirrored'
                add(assets,'mesh',name=mesh,file=mesh+'.stl')
                el.set('mesh',mesh)
    pin = deepcopy(ET.parse(base/'leg.xml').find('equality/connect'))
    pin.set('site1',prefix+'spring_D')
    pin.set('site2',prefix+'D')
    eq.append(pin)
    for j in ('hip','knee','ankle'):
        add(act,'motor',name=prefix+j+'_torque',joint=prefix+j,gear='1')
ET.indent(root)
out = base/'biped.xml'
ET.ElementTree(root).write(out,encoding='utf-8',xml_declaration=True)
model = mj.MjModel.from_xml_path(str(out))
print(out, model.nq, model.nu)
