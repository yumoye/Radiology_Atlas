"""Names and teaching notes for the abdomen and pelvis atlas. Structures are listed by system; k is the key used in the label map."""
SYSTEMS = {'Liver & biliary': '#c49bff', 'Pancreas, spleen & adrenals': '#c49bff', 'Gastrointestinal': '#c49bff', 'Kidneys, ureters & bladder': '#4fd8d0',
           'Male pelvis': '#ff9d7a', 'Arteries': '#ff6b78', 'Veins': '#5aa0ff', 'Muscles': '#d9a38f', 'Bones': '#c5ccd6', 'Spine': '#c5ccd6',
           'Ribs': '#c5ccd6', 'Chest base': '#4fd8d0'}
STRUCTURES = []


def add(k, en, sys, hu, tip, path):
    STRUCTURES.append(dict(k=k, en=en, sys=sys, hu=hu, tip=tip, path=path))


def pair(k, en, sys, hu, tip, path):
    for side, name, other in (('right', 'Right', 'left'), ('left', 'Left', 'right')):
        pick = lambda t: (t if isinstance(t, str) else t[side == 'left']).replace('{side}', side).replace('{other}', other)
        add(f'{k}_{side}', f'{name} {en}', sys, hu, pick(tip), pick(path))


H, P, G, U, M, A, V, X, B, S, R, C = SYSTEMS
LIVER = 'Liver about 80–120 HU in the portal venous phase'
ART = 'About 150–200 HU in the portal venous phase, close to the portal vein'
VEN = 'About 100–200 HU in the portal venous phase: brightest in the portal and renal veins, darker in the veins of the legs'
WALL = 'Wall about 80–120 HU after contrast; the lumen holds gas, fluid or oral contrast'
MUS = 'About 40–70 HU after contrast'
BONE = 'Cancellous bone about 100–300 HU, lower with age, cortex higher; use the bone window'

# ---- liver and biliary
SEG = {
 1: ('segment 1 (caudate lobe)', 'Lies between the inferior vena cava behind and the fissure for the ligamentum venosum in front. It drains straight into the inferior vena cava through its own small veins.', 'It is often enlarged in cirrhosis and in Budd–Chiari syndrome, because its venous drainage is separate. Its papillary process can look like a lymph node near the pancreatic head.'),
 2: ('segment 2', 'The upper part of the left lateral section, to the left of the falciform ligament and above the left portal vein.', 'It lies against the heart and stomach, so motion can hide small lesions here.'),
 3: ('segment 3', 'The lower part of the left lateral section, to the left of the falciform ligament and below segment 2.', 'A long left lateral section can reach the spleen and be mistaken for a perisplenic mass or fluid.'),
 4: ('segment 4', 'The left medial section, between the middle hepatic vein and the falciform ligament. Its lower part (4b, quadrate lobe) lies beside the gallbladder.', 'Focal fat and focal fatty sparing are common here, next to the falciform ligament and in front of the porta hepatis. They do not displace vessels.'),
 5: ('segment 5', 'The lower part of the right anterior section, between the middle and right hepatic veins and below the right portal vein. The gallbladder lies beside it.', 'Cholecystitis and gallbladder cancer reach this segment and segment 4b first.'),
 6: ('segment 6', 'The lower part of the right posterior section, behind the plane of the right hepatic vein. It borders the right kidney.', 'The hepatorenal recess behind it is where free fluid collects when the patient lies supine.'),
 7: ('segment 7', 'The upper part of the right posterior section, behind the plane of the right hepatic vein.', 'Its top lies behind the lung base. Look at it again on coronal images.'),
 8: ('segment 8', 'The upper part of the right anterior section, under the dome of the diaphragm.', 'Lesions at the dome are easy to miss on axial images. Check coronal and sagittal images.')}
for i, (en, tip, path) in SEG.items():
    add(f'seg{i}', 'Liver ' + en, H, LIVER, tip + ' Segment borders follow the vessels and cannot be seen on the liver itself; here a model drew them.', path)
add('gb', 'Gallbladder', H, 'Bile about 0–20 HU', 'Lies in its fossa on the lower surface of the liver, between segments 4 and 5. The wall is normally up to 3 mm thick.',
    'Many gallstones have the same density as bile, so a normal CT does not exclude them. Wall thickening also occurs in hepatitis, heart failure and low albumin.')
add('cbd', 'Common bile duct', H, 'Bile about 0–20 HU', 'Descends in front of the portal vein and to the right of the hepatic artery, then behind the first part of the duodenum and through the back of the pancreatic head.',
    'About 6 mm is a common upper limit for its diameter, but it widens with age and after cholecystectomy. Follow it down to look for a stone or an abrupt stop.')

# ---- pancreas, spleen, adrenals
PAN = 'About 70–110 HU in the portal venous phase, brighter in the late arterial (pancreatic) phase'
add('panc_head', 'Pancreatic head', P, PAN, 'Lies in the curve of the duodenum, to the right of the superior mesenteric vein. The common bile duct runs through its back part and the gastroduodenal artery marks its front edge.',
    'A cancer here can widen both the bile duct and the pancreatic duct (double duct sign). It is seen best in the pancreatic phase.')
add('panc_unc', 'Uncinate process', P, PAN, 'The part of the head that hooks to the left behind the superior mesenteric vein. Its tip is normally a wedge with a flat or concave edge.',
    'A rounded, bulging tip suggests a mass. A tumor here may cause no jaundice until late.')
add('panc_neck', 'Pancreatic neck', P, PAN, 'The narrow part in front of the superior mesenteric vein and the start of the portal vein.', 'After blunt trauma, look here first: the pancreas is pressed against the spine and tends to tear at the neck and body.')
add('panc_body', 'Pancreatic body', P, PAN, 'Crosses in front of the aorta and the origin of the superior mesenteric artery, with the splenic vein along its back surface.', 'Fatty lobulation increases with age and is normal. Check the width of the pancreatic duct, normally up to about 3 mm.')
add('panc_tail', 'Pancreatic tail', P, PAN, 'Runs toward the splenic hilum in front of the left kidney. The border with the body is a convention and cannot be seen; here the gland is cut at right angles to its course.', 'An accessory spleen in or near the tail can look like an enhancing tumor. It matches the spleen in every phase.')
add('spleen', 'Spleen', P, 'About 100–130 HU in the portal venous phase', 'Lies behind and to the side of the stomach under the left hemidiaphragm. In the portal venous phase it is even; in the arterial phase it normally looks striped.',
    'Do not call a laceration on an arterial phase image alone. Clefts on its upper border are normal and have smooth edges.')
pair('adr', 'adrenal gland', P, 'About 60–90 HU after contrast; a value of 10 HU or less without contrast suggests a lipid-rich adenoma',
     ('Lies behind the inferior vena cava, between the liver and the right crus of the diaphragm. It is often a thin line or an inverted V.', 'Lies in front of the upper pole of the left kidney, lateral to the left crus and behind the pancreas and splenic vein. It is often an inverted Y.'),
     'Each limb is normally thinner than about 10 mm and has straight or concave edges. Look for a nodule, a common incidental finding.')

# ---- gastrointestinal tract
add('eso', 'Esophagus, abdominal part', G, WALL, 'Passes through the esophageal hiatus in front and to the left of the aorta, then joins the stomach at the gastroesophageal junction.', 'The junction can look like a mass when the stomach is empty (pseudomass). Check it with the stomach filled or by endoscopy.')
add('stom_f', 'Stomach, fundus and body', G, WALL, 'The fundus lies under the left hemidiaphragm and the body curves down and to the right. When the patient lies supine, fluid collects in the fundus and gas in the front.', 'An empty stomach looks thick-walled. Judge the wall only where the lumen is distended.')
add('stom_a', 'Stomach, antrum and pylorus', G, WALL, 'Begins at the angular notch of the lesser curvature; no line on CT marks the border with the body, so it is approximate. This part crosses the midline toward the gallbladder and ends at the pylorus. Its muscular wall is normally thicker than that of the body.', 'Thickening here can be normal contraction. Focal, uneven thickening or loss of the wall layers needs endoscopy.')
add('duo1', 'Duodenum, first part', G, WALL, 'Runs backward and up from the pylorus toward the gallbladder. Only its beginning is intraperitoneal and mobile.', 'Look for wall thickening and tiny gas bubbles outside the lumen: ulcers of the bulb often perforate here.')
add('duo2', 'Duodenum, second part', G, WALL, 'Descends along the right side of the pancreatic head, in front of the right renal hilum. The bile and pancreatic ducts open on its inner side.', 'Diverticula are common near the papilla. Filled with fluid, they can look like a cystic pancreatic mass.')
add('duo3', 'Duodenum, third part', G, WALL, 'Crosses from right to left between the superior mesenteric vessels in front and the aorta and inferior vena cava behind.', 'After blunt trauma, look here for a wall hematoma or retroperitoneal gas. A narrow angle of the superior mesenteric artery can compress it.')
add('duo4', 'Duodenum, fourth part', G, WALL, 'Ascends to the left of the aorta to the duodenojejunal flexure, which normally lies to the left of the spine.', 'If the flexure is not on the left side, think of malrotation and check the positions of the superior mesenteric artery and vein.')
add('jej', 'Jejunum', G, WALL, 'The upper part of the small bowel, mostly in the left upper abdomen. It has more folds and enhances more than the ileum. CT shows no exact border with the ileum; here the border is approximate and runs between loops.', 'Small bowel wider than about 3 cm suggests obstruction or ileus. Follow it to the point where the width changes.')
add('ile', 'Ileum', G, WALL, 'The lower part of the small bowel, mostly in the right lower abdomen and pelvis. Its folds are fewer. The border with the jejunum is approximate here.', 'Thickening of the last loops occurs in Crohn disease and in infection. An empty loop can look thick, so compare it with distended neighbors.')
add('app', 'Appendix', G, 'Wall similar to bowel; the lumen may hold gas, fluid or oral contrast', 'A narrow, blind-ending tube from the cecum, below the ileocecal valve. Its tip can point in any direction; in this case it runs straight down beside the psoas muscle and is about 5 mm wide.', 'A width above 6 mm is only a weak sign on its own. Look for wall thickening, streaky fat around it and a stone (appendicolith).')
add('cec', 'Cecum', G, WALL, 'The blind lower end of the large bowel in the right iliac fossa, below the ileocecal valve.', 'It is the widest part of the colon. A width above about 9–10 cm raises the risk of perforation. Fat in the lips of the ileocecal valve is normal.')
add('asc', 'Ascending colon', G, WALL, 'Runs up from the ileocecal valve to the hepatic flexure under the liver. It is retroperitoneal, with the right kidney and psoas behind it.', 'Stool can hide a tumor. Look for a short segment of wall thickening with abrupt edges.')
add('trans', 'Transverse colon', G, WALL, 'Hangs on its mesentery between the hepatic and splenic flexures, just behind the front abdominal wall. The label includes both flexures.', 'In the supine patient gas collects here. The splenic flexure is a watershed area and is prone to ischemic colitis.')
add('desc', 'Descending colon', G, WALL, 'Runs down the left flank from the splenic flexure to the left iliac fossa. It is retroperitoneal and usually narrower than the ascending colon.', 'When collapsed it can look thick-walled. Diverticula are small gas-filled pouches on its edge.')
add('sig', 'Sigmoid colon', G, WALL, 'A mobile loop from the left iliac fossa to the rectum. Its length and position vary from person to person.', 'The most common site of diverticulitis. Cancer can look similar, so follow-up endoscopy is often advised. A long loop can twist (volvulus).')
add('rect', 'Rectum and anal canal', G, WALL, 'Follows the curve of the sacrum and coccyx, surrounded by the fat of the mesorectum. It narrows to the anal canal at the pelvic floor.', 'CT does not show the wall layers; MRI is used for local staging of rectal cancer. Look for lymph nodes in the mesorectal fat.')

# ---- urinary tract
pair('kid', 'kidney', U, 'About 120–200 HU after contrast; cortex and medulla are equally bright from about 90–100 seconds',
     ('Lies behind the liver, duodenum and hepatic flexure, usually slightly lower than the left kidney.', 'Lies behind the pancreatic tail, stomach and descending colon, usually slightly higher than the right kidney.'),
     'Small tumors are seen best in the nephrographic phase. Persistent notches from fetal lobulation and a dromedary hump are normal.')
pair('sinus', 'renal sinus and pelvis', U, 'Fat about −100 HU, urine about 0–20 HU; excreted contrast appears after about 3 minutes',
     'The central space of the kidney with fat, vessels, calyces and the renal pelvis. In this phase the urine is not yet opacified.',
     'Cysts beside the renal pelvis can look like a dilated collecting system. A late (excretory) phase separates them.')
pair('ur', 'ureter', U, 'Urine and wall about 10–50 HU before contrast is excreted',
     ('Runs down on the psoas muscle and crosses in front of the iliac vessels. It then follows the pelvic side wall to the back of the bladder.', 'Runs down on the psoas muscle, lateral to the inferior mesenteric vein, and crosses in front of the iliac vessels. It then follows the pelvic side wall to the back of the bladder.'),
     'Stones tend to stop at three narrow places: where the renal pelvis joins the ureter, where it crosses the iliac vessels, and where it enters the bladder. A gonadal vein beside it can be mistaken for the ureter; follow both.')
add('blad', 'Urinary bladder', U, 'Urine about 0–20 HU', 'Lies behind the pubic symphysis and in front of the rectum. The top is covered by peritoneum.', 'Judge the wall only when the bladder is full. Later, excreted contrast settles at the back and can hide or imitate a lesion.')

# ---- male pelvis
add('pros', 'Prostate', M, 'About 40–100 HU after contrast', 'Lies below the bladder, behind the lower pubic symphysis and in front of the rectum.', 'CT does not separate the zones reliably; MRI is used to look for cancer.')
add('semv', 'Seminal vesicles', M, 'About 20–60 HU', 'A bow-tie shape behind the bladder and in front of the rectum, above the prostate. Slight asymmetry is common.', 'Loss of the fat angle between the vesicle and the bladder can be a sign of tumor spread, but it also changes with bladder and rectal filling.')

# ---- arteries
add('aorta_t', 'Descending thoracic aorta', A, ART, 'Its lowest part lies to the left of the spine and passes behind the crura of the diaphragm at about T12.', 'Look for wall thickening, a flap or an ulcer, also on an abdominal scan.')
add('aorta', 'Abdominal aorta', A, ART, 'Runs in front of the spine, slightly left of the midline, from the aortic hiatus to its division at about L4.', 'An outer diameter of 3 cm or more is an aneurysm. Measure at right angles to the vessel, from outer wall to outer wall.')
add('celiac', 'Celiac trunk', A, ART, 'The first large front branch of the abdominal aorta, at about T12–L1. It divides into the left gastric, splenic and common hepatic arteries.', 'The median arcuate ligament can press on it from above. The narrowing gives a hooked shape on sagittal images and is stronger in expiration.')
add('lga', 'Left gastric artery', A, ART, 'The smallest branch of the celiac trunk. It rises to the gastroesophageal junction, then follows the lesser curvature. A vein runs beside it.', 'It can give off a left hepatic artery, which then crosses the fissure for the ligamentum venosum.')
add('sa', 'Splenic artery', A, ART, 'Runs to the left along the upper edge of the pancreas to the splenic hilum. It is often winding, more so with age.', 'The most common site of an aneurysm of the abdominal organ arteries. A loop cut across can look like a pancreatic nodule.')
add('cha', 'Common and proper hepatic artery', A, ART, 'The common hepatic artery runs to the right to the upper edge of the pancreatic head, gives off the gastroduodenal artery and continues as the proper hepatic artery in front of the portal vein.', 'Variants are common. A right hepatic artery from the superior mesenteric artery runs behind the portal vein.')
add('gda', 'Gastroduodenal artery', A, ART, 'Descends from the common hepatic artery, behind the first part of the duodenum and along the front edge of the pancreatic head.', 'An ulcer in the back wall of the first part of the duodenum can erode it and cause severe bleeding.')
add('sma', 'Superior mesenteric artery', A, ART, 'Arises from the front of the aorta about 1 cm below the celiac trunk, behind the pancreatic neck. It runs down to the left of the superior mesenteric vein, inside a collar of fat.', 'Look for a filling defect, most often a few centimeters after the origin when it is an embolus. Loss of the fat around it can mean tumor encasement.')
add('ima', 'Inferior mesenteric artery', A, ART, 'A small vessel from the front left side of the aorta at about L3. It supplies the colon from the splenic flexure to the upper rectum.', 'After aortic repair with a stent graft, blood can flow back through it into the aneurysm sac (type II endoleak).')
pair('ra', 'renal artery', A, ART, ('Arises at about L1–L2 and runs behind the inferior vena cava to the renal hilum.', 'Arises at about L1–L2 and runs behind the left renal vein to the renal hilum.'),
     'More than one renal artery is a common variant. Look at the origin for narrowing.')
add('ra2_left', 'Accessory left renal artery', A, ART, 'A variant in this person: a second artery to the left kidney. It leaves the left internal iliac artery, makes a loop, climbs in front of the psoas muscle and enters the lower part of the renal hilum. Do not confuse it with the ureter or the gonadal vein beside it.',
    'About one person in four has more than one renal artery, but an origin from an iliac artery is rare. Report it before kidney donation, aortic repair or pelvic surgery: tying it off can cost part of the kidney.')
pair('cia', 'common iliac artery', A, ART, 'Starts where the aorta divides, at about L4, and ends at the level of the sacroiliac joint by dividing into the external and internal iliac arteries.', 'An aneurysm is usually defined as a diameter of 2.5 cm, or 1.5 times normal. The ureter crosses near its division.')
pair('eia', 'external iliac artery', A, ART, 'Follows the inner edge of the psoas muscle to the inguinal ligament, where it becomes the femoral artery.', 'Its two lower branches, the inferior epigastric and deep circumflex iliac arteries, mark the change to the femoral artery.')
pair('iia', 'internal iliac artery', A, ART, 'Turns backward into the pelvis and soon divides into branches for the pelvic organs and the gluteal muscles. Only its first part is labeled.', 'In pelvic fractures with bleeding, look for contrast leaking from its branches.')
pair('fa', 'femoral artery', A, ART, 'Continues from the external iliac artery below the inguinal ligament. It lies lateral to the femoral vein.', 'After a catheter puncture, look for a pseudoaneurysm, a hematoma or early filling of the vein.')

# ---- veins
add('pv', 'Portal vein', V, VEN, 'Forms behind the pancreatic neck where the splenic and superior mesenteric veins meet. It rises behind the bile duct and hepatic artery to the porta hepatis. Its branches in the liver have their own label.', 'Look for thrombus, gas and collateral vessels. Unmixed blood in an early phase can look like a clot.')
add('sv', 'Splenic vein', V, VEN, 'Runs from the splenic hilum along the back surface of the pancreas, straighter and thicker than the splenic artery.', 'Thrombosis is a complication of pancreatitis and causes isolated varices of the gastric fundus.')
add('smv', 'Superior mesenteric vein', V, VEN, 'Runs up to the right of the superior mesenteric artery and joins the splenic vein behind the pancreatic neck.', 'If the vein lies to the left of the artery, think of malrotation. A deformed or narrowed vein next to a pancreatic mass suggests invasion.')
add('imv', 'Inferior mesenteric vein', V, VEN, 'Rises to the left of the duodenojejunal flexure and joins the splenic vein, the superior mesenteric vein or the place where they meet.', 'In diverticulitis, check it for infected thrombus and gas.')
add('mes', 'Branches of the superior mesenteric vessels', V, 'About 100–180 HU in the portal venous phase; arteries and veins are nearly equally bright, and thin branches look less dense', 'Arteries and veins run side by side in the fat of the mesentery to the small bowel and right colon. They are labeled together, because this phase does not separate them reliably. The smallest branches are not labeled.',
    'Normal branches fan out evenly. Look for a swirl of vessels (volvulus or internal hernia), crowding, and hazy fat around them.')
add('ivc', 'Inferior vena cava', V, VEN, 'Forms from the common iliac veins at about L5 and rises to the right of the aorta, then through the back of the liver to the right atrium.', 'Bright blood from the kidneys mixes with darker blood from the legs. The uneven filling at this level is normal and can imitate thrombus.')
add('pvb', 'Portal vein branches in the liver', V, VEN, 'The right branch divides into an anterior and a posterior branch; the left branch turns forward into the umbilical fissure. They run inside the liver segments, while the hepatic veins run between the sections. The split from the hepatic veins is approximate in the small branches.',
    'Look for a filling defect, and for gas in the outer 2 cm of the liver, a sign of bowel ischemia until proven otherwise. Gas in the bile ducts lies more centrally.')
add('hv', 'Hepatic veins', V, VEN, 'The right, middle and left hepatic veins run between the liver sections and join the inferior vena cava just below the diaphragm. The middle and left veins usually share a short trunk.',
    'They fill a little later than the portal vein. When they stay dark in a late phase or are thin and irregular, think of Budd–Chiari syndrome. When they and the inferior vena cava are wide, think of right heart failure.')
pair('rv', 'renal vein', V, VEN, ('Short; runs from the renal hilum to the inferior vena cava in front of the right renal artery.', 'Long; crosses in front of the aorta below the superior mesenteric artery. It receives the left adrenal and gonadal veins.'),
     ('Kidney cancer can grow into it and on into the inferior vena cava. Check it whenever there is a renal mass.', 'It can be compressed between the aorta and the superior mesenteric artery (nutcracker). A course behind the aorta or a ring around it is a known variant.'))
pair('gon', 'gonadal vein', V, 'About 60–150 HU in the portal venous phase', ('Runs up on the psoas muscle beside the ureter and opens straight into the inferior vena cava below the renal vein.', 'Runs up on the psoas muscle beside the ureter and opens into the left renal vein.'),
     ('It is easy to mistake for the ureter. Follow it up: the vein ends in the inferior vena cava, the ureter in the kidney.', 'Widening with reflux causes a left varicocele. When a varicocele appears suddenly, check the left kidney and renal vein for a tumor.'))
pair('civ', 'common iliac vein', V, VEN, ('Runs behind and to the side of the right common iliac artery to the inferior vena cava at about L5.', 'Longer than the right one. It passes behind the right common iliac artery, in front of L5.'),
     ('In the portal venous phase it may not be evenly filled. Confirm a suspected thrombus in a later phase or with ultrasound.', 'Compression by the right common iliac artery (May–Thurner) favors thrombosis of the left leg.'))
pair('eiv', 'external iliac vein', V, VEN, 'Lies medial to and behind the external iliac artery, along the pelvic brim.', 'In this phase it is still much darker than the artery, because blood from the leg returns late. A lymph node beside it can look the same on a single slice; scroll to tell a tube from a node.')
pair('iiv', 'internal iliac vein', V, VEN, 'Collects blood from the pelvis and joins the external iliac vein in front of the sacroiliac joint. Only its upper part is labeled. It is often double; on the right side here one trunk joins high, near the start of the inferior vena cava.', 'In this case it is brighter than the external iliac vein, because blood returns from the pelvis earlier than from the leg.')
pair('fv', 'femoral vein', V, VEN, 'Lies medial to the femoral artery at the groin and continues as the external iliac vein above the inguinal ligament.', 'Usually not opacified at this time, so a normal look does not exclude deep vein thrombosis.')

# ---- muscles
add('dia', 'Diaphragm, crura', X, MUS, 'Two bands beside the aorta, attached to the upper lumbar vertebrae. The right crus is longer and thicker.', 'Nodular crura can look like enlarged lymph nodes. Follow them to the next slices.')
pair('rec', 'rectus abdominis muscle', X, MUS, 'A long strap beside the midline, from the lower ribs to the pubis. The two sides meet at the linea alba.', 'Look here for a hematoma during anticoagulation. Below the arcuate line it can spread into the pelvis.')
pair('eo', 'external oblique muscle', X, MUS, 'The outermost of the three flat muscles of the side wall. In front it becomes a broad aponeurosis.', 'A lateral hernia can hide between the muscle layers without a visible bulge.')
pair('io', 'internal oblique muscle', X, MUS, 'The middle and usually thickest of the three flat muscles of the side wall. Below the iliac crest its label includes the transversus, because the two can no longer be told apart.', 'A Spigelian hernia passes through at the outer edge of the rectus muscle.')
pair('tra', 'transversus abdominis muscle', X, MUS, 'The innermost and thinnest flat muscle of the side wall. A thin line of fat separates it from the internal oblique. Where the line is not visible, the border is estimated.', 'Behind it lies extraperitoneal fat. Fluid or gas there follows the muscle and does not surround bowel loops.')
pair('es', 'erector spinae muscle', X, MUS, 'The large outer column of the deep back muscles.', 'Muscle density falls when fat replaces it. This is a sign of low muscle quality.')
pair('ts', 'multifidus and deep spinal muscles', X, MUS, 'The deep muscles next to the spinous processes and laminae, medial to the erector spinae.', 'One-sided atrophy can follow nerve root damage or surgery.')
pair('ql', 'quadratus lumborum muscle', X, MUS, 'Runs from the iliac crest to the 12th rib, lateral to the psoas and in front of the erector spinae.', 'Retroperitoneal blood or gas can follow its surface to the flank.')
pair('ps', 'psoas major muscle', X, MUS, 'Runs from the lumbar spine to the lesser trochanter and joins the iliacus in the pelvis.', 'Look for an abscess in spinal infection and a hematoma in patients on anticoagulants. Compare the two sides.')
pair('il', 'iliacus and iliopsoas muscle', X, MUS, 'Fills the inner surface of the iliac wing. Together with the psoas it forms the iliopsoas; in the lower pelvis, where the two can no longer be told apart, both carry this label.', 'A hematoma here can press on the femoral nerve.')
pair('pir', 'piriformis muscle', X, MUS, 'Runs from the front of the sacrum through the greater sciatic foramen to the greater trochanter. The sciatic nerve usually leaves the pelvis just below it.',
     'Compare both sides: asymmetry, or swelling around the sciatic nerve, can go with sciatica that has no cause in the spine.')
pair('obt', 'obturator internus muscle', X, MUS, 'Covers the inner side of the hip bone at the level of the acetabulum and leaves the pelvis through the lesser sciatic foramen.',
     'An abscess or hematoma of the pelvic side wall can lie in or beside it. Compare the thickness on both sides.')
pair('gmax', 'gluteus maximus muscle', X, MUS, 'The largest and most superficial buttock muscle.', 'Calcified injection granulomas in the fat over it are common and harmless.')
pair('gmed', 'gluteus medius muscle', X, MUS, 'Lies on the outer iliac wing, partly under the gluteus maximus, and attaches to the greater trochanter.', 'Fatty change near the trochanter suggests a chronic tendon tear.')
pair('gmin', 'gluteus minimus muscle', X, MUS, 'The deepest gluteal muscle, directly on the iliac wing.', 'Fatty change of its front part is common with age.')

pair('oe', 'obturator externus muscle', X, MUS, 'Covers the outer side of the obturator membrane and runs behind the femoral neck to the femur.', 'An obturator hernia passes between this muscle and the pectineus. Look here when a thin older person has small bowel obstruction.')
pair('qf', 'quadratus femoris and gemelli muscles', X, MUS, 'Short muscles behind the hip joint. The quadratus femoris runs from the ischial tuberosity to the back of the femur; the gemelli lie above it, beside the tendon of the obturator internus. They are labeled together.', 'Narrowing of the space between the ischium and the lesser trochanter can press on the quadratus femoris (ischiofemoral impingement).')
pair('pect', 'pectineus muscle', X, MUS, 'A flat muscle from the upper pubic bone to the femur. It forms the floor of the femoral triangle, behind the femoral vein. Lower down it merges with the adductors on CT, so its label stops there.', 'A femoral hernia lies in front of it, medial to the femoral vein, and often flattens the vein.')
pair('add', 'adductor muscles', X, MUS, 'The adductor longus, brevis and magnus and the gracilis fill the inner side of the thigh. They are labeled together.', 'Injury near the pubic symphysis is a common cause of groin pain in athletes; MRI shows it better than CT.')
pair('sar', 'sartorius muscle', X, MUS, 'A strap from the anterior superior iliac spine that crosses the front of the thigh. It is the outer border of the femoral triangle.', 'Use it to find the femoral vessels: they lie just medial to it. In adolescents its origin can be torn off the iliac spine.')
pair('tfl', 'tensor fasciae latae muscle', X, MUS, 'A small muscle at the front and outer side of the hip, lateral to the sartorius. It pulls on the iliotibial tract.', 'It can enlarge after damage to the nerve or tendons of the hip abductors and look like a mass. Compare both sides.')
pair('quad', 'quadriceps femoris muscle', X, MUS, 'The rectus femoris starts above the hip joint; the three vastus muscles surround the femoral shaft. They are labeled together. Near the femur the label is not complete.', 'After hip surgery or a fall on anticoagulants, look for a hematoma between these muscles.')
pair('ham', 'hamstring muscles', X, MUS, 'The semitendinosus, semimembranosus and long head of the biceps femoris start at the ischial tuberosity. Only their upper ends are in this scan.', 'Avulsion of the ischial tuberosity affects young athletes. Old bone fragments here can look like a tumor.')
add('lev', 'Levator ani and anal sphincters', X, MUS, 'The levator ani forms a funnel around the lower rectum. Its lowest part, the puborectalis, slings around the junction with the anal canal, and the sphincters continue below. CT does not separate them.',
    'The fat of the ischioanal fossa on each side should be clean. Stranding, gas or fluid there suggests an abscess; MRI shows fistulas.')

# ---- bones
pair('hip', 'hip bone', B, BONE, 'Made up of the ilium, ischium and pubis, which meet in the acetabulum. The sacroiliac joint is behind and the pubic symphysis in front.', 'The pelvis is a ring: when you see one break, look for a second one, also at the sacroiliac joint and the symphysis.')
pair('fem', 'proximal femur', B, BONE, 'The head sits in the acetabulum. The neck leads to the greater and lesser trochanters.', 'Undisplaced neck fractures are easy to miss on axial images; check the coronal plane. Look at the shape of the head for osteonecrosis.')
add('sac', 'Sacrum', B, BONE, 'Five fused vertebrae between the hip bones. The nerve roots leave through the sacral foramina.', 'Vertical insufficiency fractures run beside the foramina and are often missed. Compare the foramina on both sides.')
pair('scap', 'scapula, lower tip', B, BONE, 'The inferior angle of the scapula at the upper edge of the scan, about level with the 7th rib. It moves outward when the arms are raised.', 'Do not take it for a rib or a chest wall mass. Follow it upward on the slices above.')
add('cart', 'Costal cartilages', B, 'About 80–150 HU; may calcify', 'Join the front ends of the ribs. The 7th to 10th form the costal margin.', 'In a thin person the xiphoid process or a prominent cartilage can be felt as a lump.')
add('stern', 'Sternum, lower end', B, BONE, 'The lower body and xiphoid process at the upper edge of the scan.', 'The shape of the xiphoid varies greatly, and a cleft or a hole is normal.')

# ---- spine
NOTE = {'T12': 'It carries the last pair of ribs. Use it to count, but remember that the number of ribs varies.', 'L1': 'The spinal cord usually ends at about L1–L2.',
        'L4': 'The iliac crests and the division of the aorta usually lie at about this level.', 'L5': 'The last mobile vertebra, wedge-shaped, with thick transverse processes. A transitional vertebra is a common variant, so count from above when it matters.'}
for v in ['T7', 'T8', 'T9', 'T10', 'T11', 'T12', 'L1', 'L2', 'L3', 'L4', 'L5']:
    add(v.lower(), f'{v} vertebra', S, BONE, NOTE.get(v, 'Check the height and edges of the body, the pedicles and the back wall. Sagittal images show the alignment.'),
        'Look for a compression fracture, a lytic or sclerotic lesion and disc space infection on every abdominal CT. Use the bone window.')
add('disc', 'Intervertebral discs', S, 'About 70–110 HU', 'Lie between the vertebral bodies and are thickest in the lumbar spine.', 'CT shows large herniations, gas and calcification. MRI is better for nerve compression.')
add('canal', 'Spinal canal: cord and thecal sac', S, 'About 10–50 HU', 'Holds the end of the spinal cord down to about L1–L2, then the cauda equina in cerebrospinal fluid.', 'Contrast between cord, nerve roots and fluid is poor on CT. Use MRI when cord or cauda equina compression is suspected.')
for i in range(4, 13):
    pair(f'rib{i}', f'rib {i}', R, BONE, 'A floating rib. Its front end lies free in the muscles of the abdominal wall.' if i > 10 else 'Only the part within this scan is labeled. Follow it from the spine to the front, slice by slice.',
         'Scroll along the whole rib in the bone window. Healed fractures show as a local thickening.' if i < 8 else
         ('Fractures of the lower right ribs are linked to injury of the liver and right kidney.', 'Fractures of the lower left ribs are linked to injury of the spleen and left kidney.'))

# ---- chest base
add('heart', 'Heart, lower part', C, 'Blood about 90–180 HU in the portal venous phase', 'The lowest slices of the heart lie on the diaphragm above the left liver lobe.', 'Look at the visible heart and pericardium on every abdominal CT: fluid, thrombus and coronary calcification are easy to miss.')
pair('lung', 'lung base', C, '−700 to −900 HU; use the lung window', 'The lower lobe reaches far down behind the liver and spleen, in the posterior costophrenic recess.', 'Always check the lung bases in the lung window: nodules, pneumonia and small effusions can explain upper abdominal pain.')
