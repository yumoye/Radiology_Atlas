"""Names and teaching notes for the abdomen in four contrast phases. Notes that do not depend on the phase or on the
case come from abdomen_text.py; k is the key used in the label map."""
from abdomen_text import STRUCTURES as BASE

SYSTEMS = {'Liver & biliary': '#c49bff', 'Pancreas, spleen & adrenals': '#c49bff', 'Gastrointestinal': '#c49bff', 'Kidneys & ureters': '#4fd8d0',
           'Arteries': '#ff6b78', 'Veins': '#5aa0ff', 'Muscles': '#d9a38f', 'Bones': '#c5ccd6', 'Spine': '#c5ccd6', 'Ribs': '#c5ccd6', 'Chest base': '#4fd8d0'}
H, P, G, U, A, V, X, B, S, R, C = SYSTEMS
OLD = {s['k']: s for s in BASE}
STRUCTURES = []


def add(k, en, sys, hu, tip, path):
    STRUCTURES.append(dict(k=k, en=en, sys=sys, hu=hu, tip=tip, path=path))


def pair(k, en, sys, hu, tip, path):
    for side, name in (('right', 'Right'), ('left', 'Left')):
        pick = lambda t: t if isinstance(t, str) else t[side == 'left']
        add(f'{k}_{side}', f'{name} {en}', sys, hu, pick(tip), pick(path))


def old(k, sys, hu, **new):
    """A structure with the note of the abdomen atlas; new replaces en, tip or path."""
    for q in ([k] if k in OLD else [f'{k}_right', f'{k}_left']):
        s = {**OLD[q], **new}
        add(q, s['en'], sys, hu, s['tip'], s['path'])


ART = 'Brightest in the arterial phase; later the arteries fall to the density of the veins'
VEN = 'Hardly enhanced in the arterial phase, brightest in the portal venous phase'
MUS = 'Enhances little; the change between the phases is small'
BONE = 'Changes little between the phases; use the bone window'
WALL = 'The inner layer of the wall is brightest in the late arterial and early portal venous phase'

# ---- liver and biliary
add('liver', 'Liver', H, 'Peaks in the portal venous phase, because about three quarters of its blood comes from the portal vein',
    'Compare the four phases: without contrast the vessels are darker than the liver; in the arterial phase the liver has hardly changed; in the portal venous phase it is brightest; in the delayed phase it fades. It is not divided into segments here, because their borders cannot be seen.',
    'Hepatocellular carcinoma is brighter than the liver in the arterial phase and turns darker in the portal venous or delayed phase (washout). A hemangioma fills slowly from its edge with bright nodules. Most metastases are darker than the liver in the portal venous phase.')
add('hv', 'Hepatic veins', V, 'Not enhanced in the arterial phase, bright in the portal venous phase',
    'Drain the liver into the inferior vena cava just below the diaphragm. They are the last vessels of the liver to fill: still dark in the arterial phase, filled in the portal venous phase.',
    'Use them to judge the timing: contrast in the portal vein with unfilled hepatic veins means a late arterial phase, the best phase for tumors with a rich arterial supply. If they stay dark in the portal venous phase, think of Budd–Chiari syndrome or heart failure.')
add('pvb', 'Portal vein branches in the liver', V, VEN, 'Run inside the liver with branches of the hepatic artery and the bile ducts. The split from the hepatic veins is approximate in the small branches.',
    'A clot stays dark in every phase. A tumor in the vein takes up contrast in the arterial phase. Patchy bright areas of the liver in the arterial phase can come from a blocked portal branch and are not always a tumor.')
add('gb', 'Gallbladder', H, 'Bile does not enhance; the wall does', 'Lies in its fossa on the lower surface of the liver. The bile has nearly the same density in all four phases.',
    'The unenhanced phase shows calcified stones and blood best. A polyp or tumor takes up contrast; sludge does not.')
# ---- pancreas, spleen, adrenals
add('panc', 'Pancreas', P, 'Brightest in the late arterial (pancreatic) phase, about 35–45 seconds after the injection',
    'Lies across the spine from the duodenum to the splenic hilum. Head, body and tail share one label, because no border between them can be seen.',
    'Ductal cancer is usually darker than the gland and is clearest in the late arterial phase. A neuroendocrine tumor is usually brighter than the gland in the arterial phase and can disappear in the portal venous phase. Necrosis does not enhance.')
add('spleen', 'Spleen', P, 'Uneven in the arterial phase, even in the portal venous phase',
    'In the arterial phase the spleen is normally striped, because blood passes through the red pulp at different speeds. About a minute later it is even.',
    'Do not call the stripes of the arterial phase a tear, an infarct or a tumor. Look at the same place in the portal venous phase.')
old('adr', P, 'Without contrast, 10 HU or less suggests a lipid-rich adenoma',
    path='The unenhanced phase answers the first question about a nodule: 10 HU or less suggests a benign adenoma. If it is denser, the washout helps: an adenoma loses at least 60% of its enhancement after 15 minutes. The delayed phase of this scan is earlier than that.')
# ---- gastrointestinal tract
old('eso', G, WALL)
add('stom', 'Stomach', G, WALL, 'Filled with water here, so the bright inner layer of the wall stands out against the dark fluid, best in the arterial phase.',
    'Water as oral contrast keeps the bright inner layer and active bleeding visible; dense oral contrast would hide both. An empty stomach looks thick-walled.')
add('duo', 'Duodenum', G, WALL, 'Runs around the pancreatic head and crosses between the superior mesenteric vessels in front and the aorta behind. The label stops where the bowel becomes the jejunum; that border is approximate.',
    'Look for bleeding: contrast in the lumen that is absent without contrast, appears in the arterial phase and spreads in the later phases.')
add('sb', 'Small bowel', G, WALL + '. The label includes the lumen',
    'Jejunum and ileum share one label, because CT shows no border between them. The loops moved between the phases, so the label fits the portal venous phase best.',
    'When ischemia is suspected, compare the wall with the unenhanced phase: a wall that does not get brighter has no blood supply; a wall that is already dense without contrast contains blood.')
add('colon', 'Colon and rectum', G, WALL + '. The label includes the lumen', 'Frames the small bowel, from the cecum in the right iliac fossa to the rectum. Its parts share one label. Gas moved between the phases, so the label fits the portal venous phase best.',
    'For acute bleeding compare the unenhanced, arterial and portal venous phases: dense stool or a clip is bright in all of them, fresh blood appears in the arterial phase and grows.')
# ---- urinary tract
pair('cor', 'renal cortex', U, 'Rises early and strongly; much brighter than the medulla in the arterial phase',
     'The outer layer of the kidney, with columns that reach between the pyramids. The border with the medulla is clear only in the arterial (corticomedullary) phase, and the label was drawn there. Switch to the unenhanced phase to see that it disappears.',
     'A small tumor in the medulla can be missed in the arterial phase. The most common type of kidney cancer, the clear cell type, enhances as strongly as the cortex and can hide beside it.')
pair('med', 'renal medulla', U, 'Slower than the cortex; reaches the same density in the nephrographic phase, after about 90–100 seconds',
     'The pyramids between the cortex and the renal sinus. They are dark in the arterial phase, catch up in the portal venous phase and give their contrast to the calyces in the delayed phase.',
     'In the arterial phase the pyramids can look like cysts or tumors. Check them in the later phases.')
pair('coll', 'renal sinus and collecting system', U, 'Urine about 0–20 HU at first; several hundred HU once contrast is excreted',
     'The center of the kidney with fat, vessels, calyces and the renal pelvis. In the delayed phase the calyces and the renal pelvis fill with bright excreted contrast.',
     ('Stones must be looked for without contrast: in the delayed phase they vanish in the bright urine. A small cyst in this kidney stays dark in every phase.', 'Stones must be looked for without contrast: in the delayed phase they vanish in the bright urine. A filling defect in the bright renal pelvis can be a tumor, a clot or a stone.'))
add('cyst', 'Small cyst of the right kidney', U, 'Close to water, about 0–20 HU in every phase', 'A round area with a sharp edge and no change between the phases. Simple cysts are common and harmless.',
    'Compare the phases before you call it a cyst: a rise of 20 HU or more means that it takes up contrast and is a solid or complex mass. Very small lesions cannot be measured reliably.')
pair('ur', 'ureter', U, 'Like soft tissue at first; bright with excreted contrast in the delayed phase',
     'Runs down on the psoas muscle and crosses in front of the iliac vessels. It is easy to follow only in the delayed phase, where the label was drawn. A wave of contraction can empty a short piece.',
     'In the delayed phase look for a filling defect, a narrow place or contrast outside the ureter after an injury. In the other phases a gonadal vein beside it is easily mistaken for it.')
# ---- arteries
add('aorta', 'Aorta', A, ART, 'Runs in front of the spine to its division at about L4. The arterial phase is made for this vessel and its branches.',
    'Without contrast, a dense crescent in the wall means fresh blood (intramural hematoma); contrast hides it. In the arterial phase look for a flap. After repair with a stent graft, a small leak may appear only in the delayed phase.')
old('celiac', A, ART, tip='The first large front branch of the abdominal aorta, at about T12–L1. It divides into the left gastric, splenic and common hepatic arteries. The label ends just behind the pancreas, where the branches can no longer be followed one by one here.')
add('lga', 'Left gastric artery and vein', A, ART, 'Run side by side from the celiac trunk and the portal vein to the lesser curvature of the stomach. Both are equally bright in this late arterial phase and touch each other, so they share one label.',
    'When the pressure in the portal vein is high, the vein widens and feeds varices of the esophagus. A normal vein is about 5 mm wide or less.')
old('sa', A, ART, tip='Runs to the left along the pancreas to the splenic hilum. Only the outer part is labeled, because the first part lies in the gland beside the bright splenic vein and cannot be told apart from it here.')
old('sma', A, ART)
old('ima', A, ART, tip='A small vessel from the front left side of the aorta at about L3. It supplies the colon from the splenic flexure to the upper rectum. Only its first part is labeled.')
old('ra', A, ART)
pair('cia', 'common iliac artery', A, ART, OLD['cia_right']['tip'], OLD['cia_right']['path'])
pair('eia', 'external iliac artery', A, ART, 'Follows the inner edge of the psoas muscle toward the groin. Only its upper part is in the scan.', 'Compare it with the vein beside it: in the arterial phase only the artery is bright.')
pair('iia', 'internal iliac artery', A, ART, 'Turns backward into the pelvis and soon divides into branches. Only its first part is labeled.', OLD['iia_right']['path'])
# ---- veins
add('pv', 'Portal vein', V, VEN, 'Forms behind the pancreatic neck where the splenic and superior mesenteric veins meet and rises to the liver.',
    'Do not diagnose a clot in the arterial phase: blood without contrast looks the same. Confirm it in the portal venous phase. Early strong filling, as bright as the aorta, suggests a connection between an artery and the vein.')
for k in 'sv smv imv'.split():
    old(k, V, VEN)
add('ivc', 'Inferior vena cava', V, 'Uneven in the arterial and portal venous phases, even in the delayed phase', 'Rises to the right of the aorta. In the arterial phase bright blood from the kidneys meets dark blood from the legs.',
    'Streaks of mixed blood at the level of the renal veins look like a clot. The delayed phase shows an even vein.')
old('rv', V, 'Filled already in the arterial phase, because blood passes through the kidneys fast')
pair('civ', 'common iliac vein', V, 'Fills late; still mixed in the portal venous phase', (OLD['civ_right']['tip'], OLD['civ_left']['tip']),
     'Blood from the legs returns late. Judge a suspected clot in the delayed phase or with ultrasound, not in the arterial phase.')
pair('eiv', 'external iliac vein', V, 'Fills late; often still darker than the artery in the portal venous phase', 'Lies medial to and behind the external iliac artery. Only its upper part is in the scan.',
     'An unfilled vein can look like an enlarged lymph node. Scroll to tell a tube from a node, or look at the delayed phase.')
# ---- muscles
pair('ps', 'psoas and iliacus muscle', X, MUS, 'The psoas runs down beside the lumbar spine, the iliacus lies on the inner side of the iliac wing. They join on their way to the hip and share one label.', OLD['ps_right']['path'])
for k in 'ql es rec'.split():
    old(k, X, MUS)
pair('wall', 'lateral abdominal wall muscles', X, MUS, 'External oblique, internal oblique and transversus abdominis lie on each other like three sheets. This person has little fat between them, so they share one label.',
     'Bleeding into the wall can be active: look for a bright spot in the arterial phase that grows in the later phases.')
for k in 'gmax gmed gmin'.split():
    old(k, X, MUS)
# ---- bones and spine
old('hip', B, BONE)
old('sac', B, BONE)
old('cart', B, 'About 80–150 HU; may calcify')
for v in 'T9 T10 T11 T12 L1 L2 L3 L4 L5'.split():
    old(v.lower(), S, BONE)
old('disc', S, 'About 70–110 HU; no clear change between the phases')
old('canal', S, 'About 10–50 HU')
for i in range(6, 13):
    old(f'rib{i}', R, BONE)
# ---- chest base
add('heart', 'Heart, lower part', C, 'Blood is bright in the arterial phase and fades later', 'The lowest slices of the heart lie on the diaphragm above the liver.', 'Look at the visible heart and pericardium on every abdominal CT: fluid and calcified coronary arteries are easy to miss.')
old('lung', C, '−700 to −900 HU; use the lung window')
