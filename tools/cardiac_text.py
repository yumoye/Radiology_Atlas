"""Names and teaching notes for the heart MRI atlas. Structures are listed by system; k is the key used in the label map.

hu holds the signal on this sequence (3D gradient echo with T2 preparation and water excitation, no contrast agent), since MRI has no Hounsfield units.
"""
import numpy as np

CROP = np.s_[0:262, 55:235, 40:235]                        # part of the scan in the atlas: arch branches to the top of the liver, sternum to spine
SYSTEMS = {'Heart chambers': '#ff9fb2', 'Heart muscle': '#ff9d7a', 'Coronary vessels': '#ffd166', 'Arteries': '#ff6b78', 'Veins': '#7cb8ff', 'Pericardial space': '#4fd8d0',
           'Mediastinum': '#c49bff', 'Lungs & spine': '#c5ccd6', 'Upper abdomen': '#b9a58f'}
STRUCTURES = []
# the number of a structure in the working label volume made by cardiac_segmentation/segment.py
KEYS = '''lv rv la laa ra lvw septum rvw pap_al pap_pm mband ias root aao arch dao bct rsca rcca lcca lsca pt rpa lpa rspv ripv lspv lipv
svc ivc rbcv lbcv azy cs hv lm lad lcx rca ita_right ita_left sar trans obl pcf thymus eso tduct liver stomach spleen vert csf cord lung_right lung_left'''.split()
NUMBER = {k: i for i, k in enumerate(KEYS, 1)}


def add(k, en, sys, hu, tip, path):
    if k not in NUMBER:
        raise KeyError(k)
    STRUCTURES.append(dict(k=k, en=en, sys=sys, hu=hu, tip=tip, path=path))


H, M, C, A, V, P, D, L, U = SYSTEMS
BLOOD = 'Bright: blood is bright on this sequence without contrast'
BRIGHT = 'Bright; signal depends on the distance to the receiver coils'
VEN = 'Bright, like the blood in the heart'
MUS = 'Dark gray, the reference tissue here (about 400)'
FLUID = 'The brightest tissue on this scan'
SLOW = 'Only gray here, darker than the superior vena cava beside it'

# ---- chambers
add('lv', 'Left ventricle', H, BLOOD, 'Lies to the left and behind the right ventricle and forms the apex. The label is the cavity without the papillary muscles.',
    'Volumes come from cine images at end-diastole and end-systole, not from a single 3D scan like this one. With papillary muscles counted as muscle, the normal ejection fraction on MRI is about 49–79% in men and 52–79% in women; use the limits for your own method. Look at the apex for thrombus.')
add('rv', 'Right ventricle', H, BLOOD, 'The most anterior chamber, behind the sternum. It is coarsely trabeculated and wraps around the septum. The outflow tract, up to the pulmonary valve, is part of this label.',
    'The right ventricle is crescent-shaped, so one diameter says little about its size; volumes are better. Small outpouchings near the moderator band can be normal. Report regional wall motion before you suggest arrhythmogenic cardiomyopathy.')
add('la', 'Left atrium', H, 'A little darker than the left ventricle on this scan', 'The most posterior chamber, directly in front of the esophagus. Receives the pulmonary veins, usually two on each side.',
    'Its closeness to the esophagus matters in catheter ablation. The border with the left ventricle is drawn as a flat plane at the mitral valve; the thin leaflets are not labeled.')
add('laa', 'Left atrial appendage', H, 'Bright, brightest at its tip', 'A narrow pouch that points forward along the left side of the pulmonary trunk. It covers the start of the left main and circumflex arteries.',
    'The usual site of thrombus in atrial fibrillation. Slow flow and the pectinate muscles can look like a filling defect; early and late images after contrast help. The neck of the appendage is cut where it is narrowest, so this border is approximate.')
add('ra', 'Right atrium', H, BLOOD, 'Forms the right border of the heart. Receives both venae cavae and the coronary sinus. Its broad appendage points forward over the right coronary artery and is part of this label.',
    'The crista terminalis, a muscle ridge at the back wall, and a prominent Eustachian valve at the opening of the inferior vena cava are normal and can look like a mass.')
# ---- muscle
add('lvw', 'Left ventricular wall', M, MUS, 'The free wall of the left ventricle: anterior, lateral and inferior. The septum has its own label. The outline near the mitral valve and at the diaphragm is approximate.',
    'Measure thickness on short-axis cine images at end-diastole, not on this scan. In adults, 15 mm or more without another cause fits hypertrophic cardiomyopathy, and 13 mm or more in relatives of a patient. A thin segment suggests an old infarct; late enhancement shows the scar.')
add('septum', 'Interventricular septum', M, MUS, 'The muscle between the ventricles. It bulges toward the right ventricle. A small part next to the aortic root is only a thin membrane.',
    'A flat septum, or one that bulges to the left, means pressure or volume overload of the right ventricle. The membranous part can be thinner than one pixel and seem to be missing; check for a jet on cine or flow images before you call a defect. No clear gap is visible on this scan. The thin membranous part just below the aortic valve is not labeled.')
add('rvw', 'Right ventricular wall', M, MUS, 'The free wall is only a few millimeters thick. Small ridges and papillary muscles inside the right ventricle count as part of the cavity in this atlas.',
    'Fat in the groove beside the wall, and normal fat in the front wall, are often mistaken for disease. The thin wall is close to the pixel size, so its outline is approximate.')
add('mband', 'Moderator band', M, MUS, 'A muscle band that crosses the right ventricle from the septum to the free wall near the base of the anterior papillary muscle. It carries a part of the right bundle branch.',
    'A normal structure that marks a chamber as the right ventricle, which helps in congenital heart disease. Do not call it thrombus or tumor.')
add('pap_al', 'Anterolateral papillary muscle', M, 'Dark gray in bright blood', 'Sends its tendons to both leaflets of the mitral valve. It usually has two blood supplies, from the left anterior descending and the circumflex artery.',
    'State whether papillary muscles count as cavity or as muscle when you report volumes, and do it the same way on follow-up.')
add('pap_pm', 'Posteromedial papillary muscle', M, 'Dark gray in bright blood', 'Lies near the inferior wall, often with several heads. It usually has one blood supply, from the right coronary or the circumflex artery.',
    'With its single supply it ruptures more often than the anterolateral muscle after an infarct, which causes sudden mitral regurgitation.')
add('ias', 'Interatrial septum', M, 'Dark line between the bright atria', 'The thin wall between the atria. The oval fossa in its middle is the thinnest part.',
    'On axial bright-blood images the thin fossa can vanish and look like a defect. Confirm an atrial septal defect with flow images and look for a large right ventricle. A sinus venosus defect lies high, next to the superior vena cava; check the right upper pulmonary vein too.')
# ---- coronary vessels
CORO = 'Thin line, brighter than the dark, suppressed fat'
add('lm', 'Left main coronary artery', C, CORO, 'Leaves the left sinus of the aortic root and runs behind the pulmonary trunk. It is short and divides into the anterior descending and circumflex arteries.',
    'Check that it does not start from the right sinus and run between the aorta and the pulmonary trunk; this course is linked to sudden death in young athletes. MRI without contrast can show the origins of the coronary arteries; here the vessel is only two to three pixels wide, so the label is approximate.')
add('lad', 'Left anterior descending artery', C, CORO, 'Runs in the groove between the ventricles, toward the apex. Supplies the anterior wall, most of the septum and usually the apex.',
    'Only the first part is labeled, as far as it can be followed. A part of the artery may run inside the muscle (myocardial bridge), a frequent finding that is usually harmless.')
add('lcx', 'Left circumflex artery', C, CORO, 'Runs under the left atrial appendage into the left atrioventricular groove and supplies the lateral wall.',
    'It lies beside the great cardiac vein, and on this scan the two are hard to tell apart further on. Only the first part is labeled.')
add('rca', 'Right coronary artery', C, CORO, 'Leaves the right sinus, passes under the right atrial appendage and runs in the right atrioventricular groove. In most people it also gives the posterior descending artery (right dominance).',
    'Trace its origin: a right coronary artery from the left sinus can run between the aorta and the pulmonary trunk. The label covers the first part, as far as the vessel can be followed.')
add('cs', 'Coronary sinus', C, 'Gray strip between two dark lines', 'Collects most of the venous blood of the heart. Runs in the back of the left atrioventricular groove and opens into the right atrium beside the inferior vena cava. Only the short last part at its opening is labeled.',
    'A wide coronary sinus should prompt a search for a persistent left superior vena cava (0.3–0.5% of people, more often with congenital heart disease) or high right atrial pressure.')
# ---- arteries
add('root', 'Aortic root', A, BRIGHT, 'From the aortic valve to the sinotubular junction, with three sinuses. The right and left coronary arteries leave from the two sinuses in front.',
    'Measure it on a plane at right angles to its axis; axial slices cut it obliquely and give false values. In Marfan syndrome the root is typically the widest part. The leaflets of the valve are not labeled.')
add('aao', 'Ascending aorta', A, BRIGHT, 'From the sinotubular junction to the origin of the brachiocephalic trunk.',
    'For an aneurysm of the root or ascending aorta without a known cause, surgery is advised at 5.5 cm, or at 5.0 cm in selected patients in experienced centers. Heritable disease and fast growth lower the limit.')
add('arch', 'Aortic arch', A, BRIGHT, 'Runs back and to the left over the left main bronchus. Gives off the brachiocephalic trunk, the left common carotid and the left subclavian artery.',
    'A common origin of the brachiocephalic trunk and the left common carotid artery is the most common variant. Just beyond the left subclavian artery, look for coarctation.')
add('dao', 'Descending thoracic aorta', A, BRIGHT, 'Begins just beyond the left subclavian artery and runs along the left front of the spine.',
    'Compare its flow with that of the ascending aorta in coarctation. Pulsation can blur the wall on scans without ECG gating; this scan is gated.')
add('bct', 'Brachiocephalic trunk', A, BRIGHT, 'The first branch of the arch. Divides into the right common carotid and the right subclavian artery.', 'Without this trunk, look for an aberrant right subclavian artery behind the esophagus.')
add('rsca', 'Right subclavian artery', A, BRIGHT, 'Arises from the brachiocephalic trunk. Only its first part is on this scan.', 'An aberrant right subclavian artery comes from the end of the arch and crosses behind the esophagus.')
add('rcca', 'Right common carotid artery', A, BRIGHT, 'Arises from the brachiocephalic trunk and runs up beside the trachea. Only its first part is on this scan.', 'At its origin, separate it from the subclavian artery by following both upward.')
add('lcca', 'Left common carotid artery', A, BRIGHT, 'The second branch of the arch.', 'It may share its origin with the brachiocephalic trunk; this is a normal variant.')
add('lsca', 'Left subclavian artery', A, BRIGHT, 'The third branch of the arch. Runs up along the top of the left lung.', 'It is the landmark for coarctation and for the zones used to plan a stent graft. ')
add('pt', 'Pulmonary trunk', A, BRIGHT, 'Starts at the pulmonary valve in front and to the left of the aortic root and divides below the arch. The two great arteries twist around each other.',
    'In adults, a diameter above 29 mm in men or 27 mm in women, or wider than the ascending aorta, raises the possibility of pulmonary hypertension. In young people a trunk a little wider than the aorta can be normal. If the great arteries run parallel, think of transposition.')
add('rpa', 'Right pulmonary artery', A, BRIGHT, 'Passes behind the ascending aorta and the superior vena cava, above the left atrium.', 'Flow is normally divided a little in favor of the right lung. Narrowing of a branch changes this balance, which MRI can measure. The outline in the hilum is approximate, because veins, arteries and lymph nodes have similar signal there.')
add('lpa', 'Left pulmonary artery', A, BRIGHT, 'Arches over the left main bronchus and descends behind it.', 'An artery that starts from the right one and passes between trachea and esophagus is a pulmonary artery sling. The outline in the hilum is approximate, because veins, arteries and lymph nodes have similar signal there.')
add('ita_right', 'Right internal thoracic vessels', A, 'Bright dot behind the ribs', 'Artery and veins run down beside the sternum. They cannot be separated on this scan and share one label.', 'They are wide when they serve as collaterals, for example in coarctation.')
add('ita_left', 'Left internal thoracic vessels', A, 'Bright dot behind the ribs', 'Artery and veins run down beside the sternum. They cannot be separated on this scan and share one label.', 'The left artery is the preferred graft to the left anterior descending artery. Before another operation, check how close it lies to the sternum.')
# ---- veins
add('rspv', 'Right superior pulmonary vein', V, SLOW, 'Passes behind the superior vena cava and in front of the right pulmonary artery to reach the left atrium.', 'Check that it enters the left atrium and not the superior vena cava (partial anomalous return, often with a sinus venosus defect). Only its last part has a visible border here; the other pulmonary veins are not labeled, because they fade before they reach the atrium on this scan.')
add('ripv', 'Right inferior pulmonary vein', V, SLOW, 'Runs almost horizontally into the lower back part of the left atrium.', 'The number of openings varies; a separate middle vein is common on the right. Report variants before ablation. The label is approximate.')
add('lspv', 'Left superior pulmonary vein', V, SLOW, 'Enters the left atrium just behind the appendage. A fold of the wall separates the two.', 'This fold can look like a thrombus or a mass. Only a short part has a visible border here; the label is approximate.')
add('lipv', 'Left inferior pulmonary vein', V, SLOW, 'Enters the back of the left atrium, in front of the descending aorta.', 'The two left veins may join before the atrium (common trunk). Its signal is low here, probably because of flow; it should not be read as thrombus without images after contrast.')
add('svc', 'Superior vena cava', V, VEN, 'Descends to the right of the ascending aorta into the right atrium.', 'Look at its lower back wall for a sinus venosus defect, and to the left of the arch for a second superior vena cava.')
add('ivc', 'Inferior vena cava', V, VEN, 'Passes behind the liver and through the diaphragm into the right atrium.', 'A wide vein suggests high right atrial pressure. If it is missing behind the liver, look for a wide azygos vein (interrupted inferior vena cava).')
add('rbcv', 'Right brachiocephalic vein', V, VEN, 'Short and nearly vertical. Joins the left one to form the superior vena cava.', 'Follow it down to the junction to tell it from the arteries behind it.')
add('lbcv', 'Left brachiocephalic vein', V, VEN, 'Crosses in front of the branches of the aortic arch, behind the thymus.', 'If it is small or missing, look for a persistent left superior vena cava. In rare cases it passes below the arch.')
add('azy', 'Azygos vein', V, VEN, 'Ascends on the right front of the spine and arches over the right main bronchus into the superior vena cava.', 'Wide when an inferior or superior vena cava is blocked or interrupted. On this scan it lies in front of the spine beside the aorta and crosses to the right behind the left atrium. The part between this crossing and the arch is not labeled, because it cannot be followed with certainty.')
add('hv', 'Hepatic veins', V, VEN, 'Three main veins that join the inferior vena cava just below the diaphragm. Only the parts that stand out from the liver are labeled.', 'Wide veins suggest congestion from right heart failure. The separate veins share one label.')
# ---- pericardium
add('pcf', 'Pericardial fluid', P, FLUID, 'Fluid between the two layers of the pericardium. Here a thin layer lies below the left ventricle and in front of the apex.',
    'The sac normally holds about 10–50 ml, and a space wider than 4 mm is generally called abnormal. This case shows a small amount, as is common in healthy people. The pericardium itself is a thin dark line; more than 4 mm suggests constriction in the right clinical setting, but a normal thickness does not exclude it.')
add('sar', 'Superior aortic recess', P, FLUID, 'The part of the pericardial space that surrounds the ascending aorta. In front it fills the triangle between the aorta and the pulmonary trunk; its back part is a crescent behind the aorta.',
    'A classic pitfall: it can look like a lymph node or a dissection. It has fluid signal, touches the aorta and has no mass effect.')
add('trans', 'Transverse sinus', P, FLUID, 'A passage behind the ascending aorta and the pulmonary trunk and above the left atrium.', 'Fluid here can look like a dissection of the aorta or a lymph node. The limits between the recesses are set by position, not by a visible border.')
add('obl', 'Oblique sinus', P, FLUID, 'A pocket behind the left atrium, between the pulmonary veins. Its upper end reaches below the carina.', 'Fluid here can look like a subcarinal node, a bronchogenic cyst or disease of the esophagus.')
# ---- mediastinum
add('thymus', 'Thymus', D, 'Gray, brighter than muscle', 'Lies in front of the great vessels. In young adults a small, flat or triangular remnant is common.',
    'A soft thymus that does not press on its neighbors is normal at this age. In adults, chemical-shift images help to tell a normal thymus from a tumor.')
add('eso', 'Esophagus', D, 'Gray', 'Runs behind the left atrium and in front of the spine.', 'It is collapsed and hard to separate from its surroundings on this scan. The outline is approximate.')
add('tduct', 'Thoracic duct', D, 'Very bright: slow, clear fluid', 'Ascends between the azygos vein and the descending aorta, crosses to the left at about the level of the arch and runs up beside the left subclavian artery. Only the part beside the arch is labeled.',
    'Fluid-sensitive MRI can show it without contrast. It matters in chylothorax and in the lymphatic problems of patients with a single ventricle.')
# ---- lungs and spine
add('lung_right', 'Right lung', L, 'Nearly black: little tissue, much air', 'Air-filled lung gives almost no signal on this sequence. The small vessels inside it are part of the label.', 'Look for effusion, collapse and nodules on every heart MRI, but this sequence cannot exclude small nodules.')
add('lung_left', 'Left lung', L, 'Nearly black: little tissue, much air', 'Lies beside the left ventricle. The small vessels inside it are part of the label.', 'Bright tissue in the lower lobe can be collapse, pneumonia or, with its own artery from the aorta, a sequestration.')
add('vert', 'Thoracic spine', L, 'Dark: the fat of the marrow is suppressed', 'Vertebral bodies and discs share one label.', 'Focal bright marrow on images with fat suppression needs another look.')
add('csf', 'Cerebrospinal fluid', L, FLUID, 'Surrounds the spinal cord in the spinal canal.', 'A simple reference for the signal of fluid on this sequence.')
add('cord', 'Spinal cord', L, 'Gray in bright fluid', 'Runs in the thoracic spinal canal.', 'The field of view and sequence do not allow a judgment of the cord.')
# ---- abdomen
add('liver', 'Liver', U, 'Bright, similar to blood on this scan', 'Its dome lies below the right side of the heart.', 'Look for cysts and for signs of congestion. Too much iron makes liver and heart muscle dark on T2*-weighted images.')
add('stomach', 'Stomach', U, 'Mixed, depends on its content', 'Its upper part lies below the left half of the diaphragm.', 'A hiatal hernia can look like a mass behind the heart.')
add('spleen', 'Spleen', U, 'Similar to the liver on this scan', 'Only its top is on this scan.', 'In stress perfusion, a drop of the signal of the spleen shows that adenosine works.')
