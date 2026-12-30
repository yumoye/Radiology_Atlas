"""Names and teaching notes for the CT angiogram of the aorta. Structures are listed by system; k is the key used in the label map."""
SYSTEMS = {'Aorta': '#ff6b78', 'Arch branches': '#ffb86b', 'Celiac branches': '#f2ec7a', 'Mesenteric arteries': '#9ad48f', 'Renal arteries': '#6fe0d2',
           'Pelvic & leg arteries': '#e58bff', 'Heart & pulmonary arteries': '#ff9d7a', 'Veins': '#5aa0ff'}
STRUCTURES = []


def add(k, en, sys, hu, tip, path):
    STRUCTURES.append(dict(k=k, en=en, sys=sys, hu=hu, tip=tip, path=path))


def pair(k, en, sys, hu, tip, path):
    for side, name in (('right', 'Right'), ('left', 'Left')):
        add(f'{k}_{side}', f'{name} {en}', sys, hu, tip, path)


A, B, C, M, R, P, H, V = SYSTEMS
BIG = 'About 400–550 HU here; above about 250 HU is usually enough to judge the aorta'
MID = 'About 350–550 HU here'
THIN = 'About 150–400 HU here: a vessel of 1–3 mm is averaged with its surroundings and looks less dense than a large one'
# ---- aorta
add('ao_root', 'Aortic root', A, BIG, 'From the aortic valve to the sinotubular junction. The three sinuses bulge above the cusps, and the coronary arteries arise from two of them.',
    'Measure it in a plane at right angles to the vessel. Motion of the heart draws double contours here in a scan without ECG gating and can look like a dissection flap. The upper border is set by level; the image shows no line there.')
add('ao_asc', 'Ascending aorta', A, BIG, 'From the sinotubular junction to the origin of the brachiocephalic trunk. The pulmonary trunk lies to its left and the superior vena cava to its right.',
    'A flap in this part makes a dissection Stanford type A, a surgical emergency. A crescent of dense wall on the scan without contrast suggests an intramural hematoma.')
add('ao_arch', 'Aortic arch', A, BIG, 'From the brachiocephalic trunk to the left subclavian artery. It runs back and to the left over the pulmonary artery and the left main bronchus.',
    'Count the branches and follow each one to the edge of the scan: a flap can continue into them. A common origin of the brachiocephalic trunk and the left common carotid artery is a frequent variant.')
add('ao_desc', 'Descending thoracic aorta', A, BIG, 'From the left subclavian artery to the diaphragm, first on the left of the spine and then in front of it.',
    'Traumatic rupture is most often at the isthmus, just beyond the left subclavian artery. A smooth bulge on the inner side of the isthmus can be a normal ductus bump. A flap that begins here makes a dissection type B.')
add('ao_abd', 'Abdominal aorta', A, BIG, 'From the diaphragm to the division at about the level of L4. It lies in front of the spine, to the left of the inferior vena cava.',
    'A diameter of 3 cm or more is an aneurysm. Measure from outer wall to outer wall, because thrombus does not take up contrast and the open lumen can look normal. This case has a few small spots of calcium in the wall. The upper border is set by level.')
# ---- arch
add('bct', 'Brachiocephalic trunk', B, BIG, 'The first branch of the arch. It divides behind the right sternoclavicular joint into the right common carotid and right subclavian arteries.',
    'Check its origin for a flap or plaque. Very dense contrast in the vein beside it can cause streaks that cross the lumen.')
pair('cca', 'common carotid artery', B, MID, 'Runs up the neck beside the trachea and thyroid gland, medial to the internal jugular vein. It gives off no branch below its division.',
     'In a type A dissection, look for a flap or a poorly filled lumen, which puts the brain at risk. The scan ends below the carotid bifurcation.')
pair('sca', 'subclavian artery', B, MID, 'Arches over the top of the lung and runs between the anterior and middle scalene muscles to the outer border of the first rib.',
     'The usual narrowing lies near the origin, more often on the left. If it is severe, blood can run backward down the vertebral artery (subclavian steal). An aberrant right subclavian artery is the last branch of the arch and passes behind the esophagus.')
pair('va', 'vertebral artery', B, THIN, 'Arises from the top of the subclavian artery and usually enters the transverse foramen of C6.',
     'Unequal size of the two sides is common and usually normal. The left one can arise directly from the arch.')
# ---- celiac
add('celiac', 'Celiac trunk', C, MID, 'The first front branch of the abdominal aorta. It divides into the left gastric, common hepatic and splenic arteries.',
    'A hooked narrowing at the upper side comes from the median arcuate ligament and is stronger in expiration. In this case the trunk runs steeply downward.')
add('lga', 'Left gastric artery', C, THIN, 'The smallest branch of the celiac trunk. It climbs toward the esophagus and then follows the lesser curvature of the stomach.',
    'A frequent source of bleeding from a gastric ulcer. Look for contrast that leaks into the stomach.')
add('cha', 'Common hepatic artery', C, MID, 'Runs to the right along the upper border of the pancreas and divides into the gastroduodenal artery and the proper hepatic artery.',
    'Tumor of the pancreatic head that surrounds it matters for surgery. Describe the angle of contact.')
add('pha', 'Hepatic artery beyond the gastroduodenal artery', C, THIN, 'Climbs in the hepatoduodenal ligament, in front of the portal vein and to the left of the bile duct.',
    'In this case it supplies mainly the left side, because the right liver has an artery from the superior mesenteric artery.')
add('gda', 'Gastroduodenal artery', C, THIN, 'Runs down behind the first part of the duodenum, along the front of the pancreatic head.',
    'It bleeds when an ulcer of the back wall of the duodenum erodes it. In a narrowing of the celiac trunk it enlarges and carries blood back from the superior mesenteric artery.')
add('splenic', 'Splenic artery', C, MID, 'Winds along the upper border of the pancreas to the hilum of the spleen.',
    'The most common site of an aneurysm of a visceral artery. After pancreatitis, look for a pseudoaneurysm.')
# ---- mesenteric
add('sma', 'Superior mesenteric artery', M, BIG, 'Leaves the front of the aorta about 1 cm below the celiac trunk, passes over the left renal vein and the third part of the duodenum, and enters the mesentery.',
    'Always follow it to its end in acute abdominal pain: an embolus usually stops some centimeters beyond the origin, a thrombosis sits at the origin. Fat around it that is replaced by soft tissue suggests tumor or vasculitis.')
add('sma_br', 'Branches of the superior mesenteric artery', M, THIN, 'Jejunal and ileal arteries leave its left side; the middle colic, right colic and ileocolic arteries leave its right side.',
    'Use the coronal 10 mm projection to find a cut-off branch. All these branches share one label, and the thinnest are not labeled.')
add('rrha', 'Right hepatic artery from the superior mesenteric artery', M, THIN, 'A normal variant, seen in about 10% of people: the artery of the right liver leaves the superior mesenteric artery and climbs behind the portal vein.',
    'Mention it before surgery of the pancreas or liver, because it runs behind the pancreatic head and can be injured there. Here it is well seen in the coronal 10 mm projection.')
add('ima', 'Inferior mesenteric artery', M, THIN, 'Leaves the front left side of the aorta about 3–4 cm above its division and supplies the left colon and upper rectum.',
    'It is often closed in an aneurysm of the abdominal aorta without symptoms. After stent graft repair it is a common source of a type II endoleak.')
# ---- renal
pair('renal', 'renal artery', R, MID, 'Leaves the side of the aorta at about L1 to L2, just below the superior mesenteric artery. The right one passes behind the inferior vena cava.',
     'Look for plaque at the origin in older people and for a string-of-beads shape in the middle part in fibromuscular dysplasia. Extra renal arteries are common, so follow the aorta down to the pelvis.')
# ---- pelvis and leg
pair('cia', 'common iliac artery', P, BIG, 'From the division of the aorta to the front of the sacroiliac joint, where it divides into the external and internal iliac arteries.',
     'Aneurysms of the abdominal aorta often continue here. Note diameter, bends and calcium before a stent graft.')
pair('eia', 'external iliac artery', P, BIG, 'Follows the medial border of the psoas muscle to the inguinal ligament.',
     'The access route for stent grafts and catheters. Blood above the inguinal ligament after a puncture can spread behind the peritoneum.')
pair('iia', 'internal iliac artery', P, MID, 'Runs down and back into the pelvis and supplies its organs, wall and the buttock.',
     'In a pelvic fracture, look for contrast that leaks near its branches. Small branches are not labeled.')
pair('cfa', 'common femoral artery', P, BIG, 'The continuation of the external iliac artery below the inguinal ligament. It lies in front of the femoral head, lateral to the vein.',
     'The usual puncture site. Check for a pseudoaneurysm or a fistula to the vein afterwards. On the left it divides early in this case, at the level of the femoral head. The upper border is set by level.')
pair('sfa', 'superficial femoral artery', P, BIG, 'The front and medial branch at the division. It runs down the thigh to the knee and supplies the lower leg.',
     'A common place of narrowing and occlusion in peripheral arterial disease, mostly in the lower thigh, below this scan.')
pair('pfa', 'deep femoral artery', P, MID, 'The branch that leaves to the back and outside. It supplies the muscles of the thigh.',
     'When the superficial femoral artery is closed, it carries the blood to the leg through collaterals, so its origin must be judged.')
# ---- heart
add('pa', 'Pulmonary trunk', H, BIG, 'Leaves the right ventricle in front and to the left of the ascending aorta and divides below the arch.',
    'In a scan timed for the aorta it is often filled as well, so look for emboli. A trunk wider than the ascending aorta suggests pulmonary hypertension. The border to the right heart and to both branches is set by position.')
add('pa_right', 'Right pulmonary artery', H, BIG, 'Passes behind the ascending aorta and the superior vena cava to the right hilum.',
    'Saddle emboli lie across the division of the trunk. Branches in the lung are not labeled.')
add('pa_left', 'Left pulmonary artery', H, BIG, 'Arches over the left main bronchus to the left hilum, below the aortic arch.',
    'The ductus ligament joins it to the aorta near the isthmus. Branches in the lung are not labeled.')
add('la', 'Left atrium and pulmonary veins', H, BIG, 'The chamber farthest back, in front of the esophagus and the descending aorta. The pulmonary veins enter from both sides.',
    'In arterial embolism, look for a clot in the left atrial appendage. Slow filling can imitate a clot. Veins and atrium share one label, because the image shows no border.')
add('lv', 'Left ventricle, cavity', H, BIG, 'The cavity filled with contrast. The dark spots inside are the papillary muscles.',
    'Look for a thin wall or a clot at the apex as the source of an embolus. The borders to the left atrium and the aortic root are drawn at the narrowest place, because the valves are hardly visible.')
add('rh', 'Right atrium and right ventricle', H, 'Uneven, about 250–900 HU: dense contrast from the arm mixes with blood without contrast from the legs',
    'The front and right part of the heart. Both chambers share one label, because the tricuspid valve cannot be seen here.',
    'The uneven filling is normal in an early scan and must not be read as a clot.')
# ---- veins
add('svc', 'Superior vena cava', V, 'About 700–1000 HU and more here: undiluted contrast from the arm', 'Runs down on the right of the ascending aorta to the right atrium.',
    'Its streaks can cross the ascending aorta and imitate a flap. Use a wide window.')
add('bcv_right', 'Right brachiocephalic vein', V, 'Above 1000 HU here: undiluted contrast from the arm', 'Short and steep, formed behind the sternoclavicular joint by the subclavian and internal jugular veins.',
    'This is why contrast is better given in the right arm for the aortic arch: the dense left vein would cross in front of its branches.')
add('bcv_left', 'Left brachiocephalic vein', V, 'About 80–200 HU here: hardly filled, because the contrast was given on the right', 'Crosses in front of the arch branches to the superior vena cava.',
    'Do not take the less dense vein in front of the arch for a mass or a hematoma.')
