"""Step 2. Sourced dimensions of the spacecraft -> data/structure.json.
"""
import os
OUT = os.environ.get("SEARCH_DIR", "data/search"); os.makedirs(OUT, exist_ok=True)
import json
I='https://ilrs.dgfi.tum.de/docs/LRR_eng_radioastron.pdf'; H='http://www.asc.rssi.ru/radioastron/documents/rauh/en/rauh.pdf'; K='https://arxiv.org/pdf/1303.5013'; A='https://ilrs.dgfi.tum.de/docs/radioastron_3.pdf'
D='scaled from the ILRS / protocol drawings (10-m rim, 17.000-m span)'
g=lambda v,s,b,src: dict(value=v,sigma=s,basis=b,source=src)
G=dict(f=g(4.22,.02,'published',H),R=g(5.0,.01,'published',H),r_disc=g(1.35,.03,'photo',K),r_ring=g(1.54,.03,'photo + drawing',K),
 hub_r=g(1.24,.02,'drawing',D),hub_x0=g(-.58,.03,'drawing',D),hub_x1=g(-.03,.03,'drawing',D),sci_r=g(.40,.03,'drawing',D),sci_x=g(-1.07,.05,'drawing',D),sci_hy=g(.8,.3,'assumed length','assumed'),
 bus_w=g(1.93,.02,'drawing',D),bus_x0=g(-2.216,.02,'drawing',D),bus_x1=g(-1.52,.02,'drawing',D),tank_r=g(.355,.015,'drawing',D),tank_yz=g(.81,.03,'drawing',D),tank_x=g(-1.85,.03,'drawing',D),
 wing_x=g(-1.727,.02,'drawing',D),wing_y0=g(1.813,.02,'drawing',D),wing_y1=g(8.505,.02,'published span 17.000 m',A),wing_w=g(2.048,.02,'drawing',D),wing_fill=g(.957,.01,'drawing (gaps between 4 panels)',D),
 foc_r=g(.39,.02,'drawing',D),foc_x0=g(4.51,.03,'drawing',D),foc_x1=g(5.53,.03,'drawing',D),feed_r=g(.43,.03,'drawing',D),feed_x0=g(3.93,.05,'drawing',D),
 strut_r=g(.05,.01,'photo (0.15 x 0.05 m bars, same mean width)',D),hga_r=g(.75,.005,'published',H),hga_px=g(-2.48,.03,'drawing',D),hga_pz=g(2.27,.3,'drawing; published vector gives 2.57',D),hga_arm=g(.8,.05,'drawing',D),
 hga_tilt=g(31.8,60,'zero-drive pose; final pose unknown','https://arxiv.org/pdf/2110.02437'))
json.dump(dict(frame='+X dish boresight, Y wing axis, +Z side of the 1.5-m antenna, origin at the dish vertex; metres',geometry=G,
 mass=dict(total_kg=g(3800,100,'inferred: 3850 kg at launch, 230-255 kg propellant left',"Lavochkin project page; Avdeev et al."),com=g([-.16,0,.02],[.06,.01,.03],'published table shifted to the vertex',I),inertia='not published'),
 finishes=dict(dish_front='aluminium coating on carbon fibre, satin silver-grey',dish_back='crinkled gold-coloured insulation film',bus='same film',plates='white',cells='dark, mirror-like',wing_back='not seen in any source',struts='black carbon fibre')),open('data/structure.json','w'),indent=1)
