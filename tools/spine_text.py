"""Names and teaching notes for the lumbar spine MRI atlas. Structures are listed by system; k is the key used in the label map.

hu holds the signal on this sequence (3D T2-weighted turbo spin echo, SPACE, without fat suppression), since MRI has no Hounsfield units.
"""
SYSTEMS = {'Nerve roots': '#f2ec7a', 'Cord & thecal sac': '#7cc4ff', 'Discs': '#4fd8d0', 'Ligaments': '#ffc46b', 'Facet joints': '#ffd0e6', 'Vertebral bodies': '#c5ccd6', 'Posterior elements': '#e3b98f',
           'Sacrum & pelvis': '#a9b8cf', 'Back muscles': '#ff9d7a', 'Vessels': '#ff6b78', 'Epidural space': '#9ad48f', 'Abdominal organs': '#c49bff', 'Fascia & fat': '#a9b3a0'}
STRUCTURES = []
NUMBER = {}


def add(k, en, sys, hu, tip, path):
    NUMBER[k] = len(STRUCTURES) + 1
    STRUCTURES.append(dict(k=k, en=en, sys=sys, hu=hu, tip=tip, path=path))


R, S, D, L, J, B, P, G, M, V, E, O, F = SYSTEMS
MARROW = 'Dark to intermediate gray: marrow with a thin black line of cortical bone around it'
BRIGHTFAT = 'Bright: turbo spin echo T2 keeps the signal of fat unless it is suppressed'
CSF = 'The brightest tissue here'
NERVE = 'Intermediate gray in bright fat, with fine darker bundles inside'
MUS = 'Dark, with bright streaks of fat between the bundles'
BLACK = 'Black'
SIDES = (('right', 'Right'), ('left', 'Left'))
LUMBAR = ('L1', 'L2', 'L3', 'L4', 'L5')

# ---- cord and thecal sac
add('cord', 'Spinal cord', S, 'Gray, darker than the fluid around it', 'The lower thoracic cord, with the lumbar enlargement behind T10 to T12.',
    'Look for bright signal inside the cord on two planes: ischemia, inflammation, compression or tumor. Dark flow voids on its surface suggest a dural arteriovenous fistula.')
add('conus', 'Conus medullaris', S, 'Gray, tapering in bright fluid', 'The tapered end of the cord. Here it ends close to the L1–L2 disc, which is within the usual range in adults (T12 to L2, most often near L1).',
    'A conus below L2 in an adult is low and should prompt a search for a tethered cord, a thick or fatty filum and a hidden spinal defect.')
add('cauda', 'Cauda equina, other roots', S, 'Thin gray lines and dots in bright fluid', 'The lumbar, sacral and coccygeal roots below the conus, with the filum terminale. Roots that can be followed one by one have labels of their own. In a person lying on the back they sink to the back of the sac, and the roots that leave next lie at the front and side.',
    'Crowded, wavy roots mean stenosis. Roots stuck together or to the wall (empty-looking sac) suggest arachnoiditis. A large central disc herniation can compress all of them: cauda equina syndrome is an emergency.')
add('csf', 'Cerebrospinal fluid in the thecal sac', S, CSF, 'Fluid in the dural sac, which ends at about S2. The dura is the thin dark line around it.',
    'Judge central stenosis by how much fluid is left around the roots. Dark streaks in the fluid, mostly in the thoracic part, are often flow artifacts.')
add('dura', 'Dura and arachnoid', S, 'Thin dark line between bright fluid and bright fat', 'The wall of the thecal sac. On MRI dura and arachnoid look like one line.',
    'In an epidural collection this line is pushed toward the roots. A subdural collection lies inside it.')
INTRA = {
    'l4': 'It lies at the front and side of the sac and leaves it just above the L4 pedicle.', 'l5': 'It lies at the front and side of the sac at L4–L5 and leaves it behind the body of L5.',
    's1': 'Below the exit of L5 it is the thickest root at the front and side of the sac.', 's2': 'It lies behind and medial to the S1 root and leaves near the lower end of the sac.',
    's3': 'It lies close to the midline at the back of the sac. This label ends where the root can no longer be followed.'}
for l, tip in INTRA.items():
    for s, side in SIDES:
        add(f'{l}i_{s}', f'{side} {l.upper()} root in the thecal sac', R, 'Dark dot or short line in bright fluid on axial slices', tip,
            {'l4': 'Compression at L3–L4 in the lateral part of the sac affects this root before it leaves.', 'l5': 'This is the traversing root at L4–L5. A paracentral herniation at that level meets it here or in the lateral recess.',
             's1': 'This is the traversing root at L5–S1. Compare its size and position with the other side.', 's2': 'The roots S2 to S4 supply the bladder and bowel. Loss of the fluid around them fits with cauda equina compression.',
             's3': 'The roots S2 to S4 supply the bladder and bowel. Loss of the fluid around them fits with cauda equina compression.'}[l])
# ---- nerve roots
ROOT = {
    'l1': ('It leaves the canal under the pedicle of L1 and passes the L1–L2 disc.', 'Disc herniation is uncommon at this level. Groin pain with a normal lumbar MRI should turn attention to the hip and the abdominal wall.'),
    'l2': ('It leaves under the pedicle of L2 and enters the psoas muscle, where it joins the lumbar plexus.', 'A far lateral L2–L3 herniation can press on it outside the canal. Always look beside the disc, not only behind it.'),
    'l3': ('It leaves under the pedicle of L3 and contributes to the femoral and obturator nerves.', 'Compression causes pain in the front of the thigh and a weak knee extension. Look for a lateral L3–L4 herniation or a paracentral L2–L3 herniation.'),
    'l4': ('It leaves under the pedicle of L4 through the L4–L5 foramen. It contributes to the femoral nerve and, through the lumbosacral trunk, to the sciatic nerve.', 'A paracentral L3–L4 herniation and a foraminal L4–L5 herniation can both press on L4. The knee reflex may be reduced.'),
    'l5': ('It leaves under the pedicle of L5 through the L5–S1 foramen and runs over the sacral ala.', 'A paracentral L4–L5 herniation is the classic cause of L5 compression. Spondylolysis with slip narrows the L5–S1 foramen. Weak lifting of the foot is typical.'),
    's1': ('It leaves the sac near the L5–S1 disc, runs down in the lateral recess and passes through the first sacral foramen. It is the thickest root here.', 'A paracentral L5–S1 herniation pushes it backward. Compare both sides on axial slices: one root that is displaced or swollen stands out. The ankle reflex may be reduced.'),
    's2': ('It leaves the sac near its lower end and passes through the second sacral foramen.', 'Tarlov (perineural) cysts are common here. They have the signal of fluid and most cause no symptoms.')}
for l, (tip, path) in ROOT.items():
    for s, side in SIDES:
        add(f'{l}_{s}', f'{side} {l.upper()} nerve root and ganglion', R, NERVE, tip + ' The dorsal root ganglion is the oval swelling of the nerve in the foramen.' * (l not in ('s1', 's2')) + ' The ganglion usually lies inside the sacral canal.' * (l in ('s1', 's2')),
            path + (' The gray L1 nerve has little contrast to the veins around it, so this label is approximate.' if l == 'l1' else ''))
# ---- discs
NP = 'Brighter than the annulus in a healthy disc, because it is rich in water'
AF = 'Very dark'
DISC = {
    'l5s1': ('L5–S1', 'The lowest disc, wedge-shaped and tilted.', 'With L4–L5 the most common level of herniation. A paracentral herniation meets the S1 root, a foraminal one the L5 root. Epidural fat is thick here, so a herniation may not reach the sac.'),
    'l4l5': ('L4–L5', 'It lies near the line between the iliac crests.', 'With L5–S1 the most common level of herniation. A paracentral herniation meets the L5 root. Degenerative slip is most common at this level.'),
    'l3l4': ('L3–L4', 'It lies just above the usual level of the aortic bifurcation.', 'A paracentral herniation meets the L4 root, a foraminal or far lateral one the L3 root.'),
    'l2l3': ('L2–L3', 'The canal behind it is wide and holds the full cauda equina.', 'Herniations are less common here. Foraminal and far lateral ones make up a larger share than at the lower levels.'),
    'l1l2': ('L1–L2', 'The tip of the conus lies close to this level.', 'A herniation here can press on the conus as well as on the roots.'),
    't12l1': ('T12–L1', 'The disc of the thoracolumbar junction.', 'The junction takes much of the load in falls, so look for fractures of the bodies next to it.'),
    't11t12': ('T11–T12', 'A thin disc in front of the cord.', 'Herniations here can compress the cord and are often calcified, which is seen better on CT.'),
    't10t11': ('T10–T11', 'A thin thoracic disc in front of the cord.', 'Search it on sagittal slices; routine axial slices often stop below this level.')}
for l, (name, tip, path) in DISC.items():
    add(f'{l}_np', f'{name} disc, nucleus pulposus', D, NP, tip + ' The nucleus is the soft center of the disc. A thin dark cleft across it is normal in adults.',
        'Loss of brightness and of height marks degeneration; the Pfirrmann scale grades it from I to V on T2-weighted sagittal images. ' + path)
    add(f'{l}_af', f'{name} disc, annulus fibrosus', D, AF, tip + ' The annulus is the firm ring of collagen around the nucleus. It blends with the longitudinal ligaments.',
        'A small bright spot in the back of the annulus is a fissure (high-intensity zone). It is also found in people without pain. ' + path)
add('s1s2', 'Remnant S1–S2 disc', D, 'Dark, with a slightly brighter center', 'A thin remainder of the disc between the first two sacral segments, common and normal.',
    'If this disc is as large as a lumbar disc, think of a transitional vertebra and check the numbering of all levels before you report.')
EP = [('T10', 'inferior'), ('T11', 'superior'), ('T11', 'inferior'), ('T12', 'superior'), ('T12', 'inferior')] + [(l, w) for l in LUMBAR for w in ('superior', 'inferior')] + [('S1', 'superior')]
for l, w in EP:
    add(f'{l.lower()}_{w[0]}ep', f'{l} {w} end plate', D, 'Thin black line', 'Bone and cartilage between disc and vertebral body. The disc receives most of its nutrition through it.',
        'Modic changes are signal changes of the marrow beside the end plate: type 1 dark on T1 and bright on T2, type 2 bright on T1, type 3 dark on both. A dent is a Schmorl node.' + (' The angle of this end plate to the horizontal is the sacral slope.' if l == 'S1' else ''))
# ---- ligaments
add('all', 'Anterior longitudinal ligament', L, BLACK, 'A band along the front of the bodies and discs. It limits extension.',
    'It cannot be told apart from cortical bone and annulus. After extension trauma, look for a gap with bright fluid in front of the disc.')
add('pll', 'Posterior longitudinal ligament', L, BLACK, 'Runs along the back of the bodies, narrow behind the bodies and wide behind the discs. Behind the bodies, veins and fat lift it away from the bone.',
    'It is strong in the midline, so herniations tend to pass beside it. It often cannot be told apart from the dura or the annulus.')
LEVELS = ('T11–T12', 'T12–L1', 'L1–L2', 'L2–L3', 'L3–L4', 'L4–L5', 'L5–S1')
for l in LEVELS:
    k = l.lower().replace('–', '')
    add(f'lf_{k}', f'{l} ligamentum flavum', L, 'Black to dark gray', 'Joins the laminae of the two vertebrae and forms the back wall of the canal. Its two halves form a V on axial slices, with fat in the angle. At the side it blends with the capsule of the facet joint.',
        'Thickening, often given as more than 4 mm, narrows the canal from behind, together with the facet joints. Bright cysts beside it usually come from the facet joint.')
for l in LEVELS[:-1]:
    k = l.lower().replace('–', '')
    add(f'isl_{k}', f'{l} interspinous ligament', L, 'Mixed dark and bright streaks', 'A thin sheet between two spinous processes. Streaks of fat inside it are normal.',
        'Bright fluid signal on fat-suppressed images after trauma means injury of the posterior ligaments. Fluid between spinous processes that touch each other is typical of Baastrup disease.')
add('ssl', 'Supraspinous ligament and midline fascia', L, BLACK, 'A cord over the tips of the spinous processes. It usually ends at L4; below that, only fascia covers the midline.',
    'A break in this black line is a sign of an unstable flexion injury.')
add('slam', 'Sacral laminae', G, BLACK, 'The dark, thin back wall of the sacral canal.',
    'A gap in the laminae of S1 (spina bifida occulta) is a common harmless variant.')
# ---- facet joints and posterior elements
FJ = (('l1', 'T12–L1'), ('l2', 'L1–L2'), ('l3', 'L2–L3'), ('l4', 'L3–L4'), ('l5', 'L4–L5'), ('s1', 'L5–S1'))
for l, name in FJ:
    for s, side in SIDES:
        add(f'fj_{l}_{s}', f'{side} {name} facet joint', J, 'Dark bone edges with a thin gray to bright line of cartilage and fluid', 'The joint between the superior articular process of the lower vertebra, which lies in front and to the side, and the inferior process of the upper vertebra.',
            'Osteoarthritis enlarges the joint and narrows the lateral recess and the foramen. A wide joint full of fluid suggests instability; check standing radiographs. The label is a band along the joint and thicker than the joint space.')
for l in ('T11', 'T12') + LUMBAR:
    for s, side in SIDES:
        add(f'{l.lower()}_ped_{s}', f'{side} {l} pedicle', P, MARROW, f'The short bridge between body and arch. The {l} nerve passes under it.',
            'Count the levels at the pedicles. Metastases often destroy a pedicle; compare both sides on sagittal slices beside the canal.' + (' Edema here can be the earliest sign of a stress reaction of the pars.' if l == 'L5' else ''))
    for s, side in SIDES:
        add(f'{l.lower()}_lam_{s}', f'{side} {l} lamina', P, MARROW, 'The plate of bone that closes the canal at the back, from the articular processes to the spinous process.',
            'The pars interarticularis lies at its upper outer end. A defect there (spondylolysis) is most common at this level.' if l == 'L5' else 'After laminectomy this bone is missing. Look for scar, fluid or recurrent narrowing in the gap.')
for l in ('T11', 'T12') + LUMBAR:
    k = l.lower()
    add(f'{k}_spin', f'{l} spinous process', P, MARROW, 'The plate of bone that points backward in the midline.' + (' At L5 it is small.' if l == 'L5' else ' In the lumbar spine it is broad and nearly horizontal.' if l[0] == 'L' else ' It is shorter than in the middle of the thoracic spine.'),
        'Look for fractures after trauma and for contact with the neighbouring process (Baastrup disease).')
for l in LUMBAR:
    for s, side in SIDES:
        add(f'{l.lower()}_tp_{s}', f'{side} {l} transverse process', P, MARROW, 'Points to the side from the junction of pedicle and lamina. The psoas lies in front of it, the quadratus lumborum at its tip and the erector spinae behind it.' if l != 'L5' else 'Short and thick. The iliolumbar ligament runs from it to the iliac crest.',
            'Fractures are easy to miss on MRI; CT shows them better, and they can come with kidney injury.' if l != 'L5' else 'A large process that forms a joint with the sacrum or fuses with it is a transitional vertebra. Number the levels with care.')
for l in LUMBAR + ('S1',):
    for s, side in SIDES:
        add(f'{l.lower()}_sap_{s}', f'{side} {l} superior articular process', P, MARROW, 'Reaches up to the inferior process of the vertebra above. It forms the back wall of the foramen and of the lateral recess.',
            'When it enlarges or moves up as the disc loses height, it narrows the foramen and the lateral recess.' + (' This label was outlined by hand and is approximate.' if l == 'S1' else ''))
for l in LUMBAR:
    for s, side in SIDES:
        add(f'{l.lower()}_iap_{s}', f'{side} {l} inferior articular process', P, MARROW, 'Reaches down to the superior process of the vertebra below. On axial slices it lies behind and medial to it.',
            'With degenerative slip, the two processes no longer face each other and the canal narrows from behind.')
for l in ('T12', 'T11'):
    for s, side in SIDES:
        add(f'{l.lower()}_art_{s}', f'{side} {l} articular processes', P, MARROW, 'Superior and inferior articular process in one label, with the short transverse process.',
            'The facet joints change from a nearly coronal to a sagittal position near this junction, one reason why it is prone to injury.')
add('t10_post', 'T10 posterior elements', P, MARROW, 'Pedicles, laminae, articular and spinous processes in one label.', 'Only partly inside the scan. Epidural metastases often start in the posterior elements or the back of the body.')
# ---- bodies
BODY = {'L5': 'The lowest lumbar body, taller in front than behind.', 'L4': 'The aorta divides in front of it.', 'L3': 'In the middle of the lumbar curve.', 'L2': 'The lumbar part of the diaphragm reaches down to this level.',
        'L1': 'The conus usually ends at its lower edge or at the disc below.', 'T12': 'The last thoracic body.', 'T11': 'The cord behind it holds part of the lumbar enlargement.', 'T10': 'At the upper edge of the scan.'}
for l, tip in BODY.items():
    add(f'{l.lower()}_body', f'{l} vertebral body', B, MARROW, tip + ' In a young adult, red marrow makes the bodies rather dark.' + (' Levels were counted up from the sacrum, since the scan does not show all ribs.' if l in ('T12', 'L1') else ''),
        'Marrow darker than disc and muscle on T1-weighted images is suspicious; T2 alone is not enough. ' + {'L1': 'L1 and T12 are the most common sites of compression fractures.', 'T12': 'T12 and L1 are the most common sites of compression fractures.'}.get(l, 'A round bright area with coarse dark dots is usually a hemangioma.'))
add('bvv', 'Basivertebral veins', B, 'Brighter than marrow', 'Veins that drain the marrow and leave the body at the middle of its back wall into the epidural veins.',
    'The gap in the back wall is normal and not a fracture. Fractures and metastases often start near this entry of vessels.')
# ---- sacrum
add('s1_body', 'S1 vertebral body', G, MARROW, 'The first sacral segment. Its front upper edge is the promontory.', 'The slope of its end plate decides how strongly the lumbar spine curves.')
add('s2_body', 'S2 vertebral body', G, MARROW, 'The second sacral segment. The thecal sac usually ends behind it.', 'Bright cysts behind it are usually Tarlov cysts.')
add('s3_body', 'S3 vertebral body', G, MARROW, 'The third sacral segment, at the lower edge of the scan.', 'Chordoma typically starts in the lower sacrum near the midline, so look at the last slices again.')
for s, side in SIDES:
    add(f'ala_{s}', f'{side} sacral ala', G, MARROW, 'The wing of the sacrum, which carries the weight to the pelvis. The L5 nerve runs over its front.',
        'Insufficiency fractures run vertically through the ala, beside the foramina. They show as bright bands on fat-suppressed images and are often missed on lumbar MRI. No line marks its border to the sacral bodies, so that border was drawn by hand.')
add('ilium_left', 'Left ilium', G, MARROW, 'Only the back part is inside the scan. The right ilium is cut off and not labeled.', 'Check the visible marrow for metastases.')
add('sil_left', 'Left interosseous sacroiliac ligament', G, 'Dark strands with bright fat between them', 'Short, strong strands that fill the space behind the sacroiliac joint.', 'Do not mistake the fat between the strands for edema. Fat-suppressed images settle it.')
add('sij_left', 'Left sacroiliac joint', G, 'Dark bone edges with a thin gray line', 'Synovial in the lower front part, fibrous in the upper back part. Only a small part is visible.',
    'Marrow edema on both sides of the joint suggests sacroiliitis. It needs dedicated oblique sequences. The label is approximate.')
# ---- epidural space
add('efat_post', 'Posterior epidural fat', E, BRIGHTFAT, 'Fat behind the sac, in the angle between the two halves of the ligamentum flavum. On sagittal slices it forms a triangle at each level.',
    'Too much fat that squeezes the sac is epidural lipomatosis. Epidural abscess and hematoma often lie here.')
add('efat_ant', 'Anterior epidural fat', E, BRIGHTFAT, 'Fat with veins between the bodies and the sac. It is thickest at L5–S1.',
    'A fragment of disc replaces the fat. At L5–S1 a herniation can lie in thick fat without touching the sac.')
add('sfat', 'Fat of the sacral canal', E, BRIGHTFAT, 'Fills the canal below the end of the sac, around the lower sacral nerves.', 'Tarlov cysts and tumors of the sacral nerves show up well against this fat.')
FOR = (('l1l2', 'L1–L2', 'L1'), ('l2l3', 'L2–L3', 'L2'), ('l3l4', 'L3–L4', 'L3'), ('l4l5', 'L4–L5', 'L4'), ('l5s1', 'L5–S1', 'L5'))
for k, l, n in FOR:
    for s, side in SIDES:
        add(f'nf_{k}_{s}', f'{side} {l} foramen (fat and vessels)', E, BRIGHTFAT, f'On sagittal slices the foramen looks like a keyhole. The {n} nerve lies in its wide upper part, the disc borders its narrow lower part, and the facet joint lies behind it.',
            'Loss of the fat around the nerve is the key sign of foraminal stenosis. Check front and back, then above and below the nerve, on sagittal slices of both sides.')
for k, n in (('s1', 'first'), ('s2', 'second')):
    for s, side in SIDES:
        add(f'sf_{k}_{s}', f'{side} {k.upper()} sacral foramen (fat)', E, BRIGHTFAT, f'The {n} sacral foramen, filled with fat around the {k.upper()} nerve.',
            'Fractures of the sacral ala often run beside the foramina. Compare the fat of both sides.')
add('epiv', 'Epidural veins and septa', E, 'Gray to dark strands between the fat', 'The internal vertebral venous plexus lies mostly in front of the sac, behind the bodies. This label also includes thin membranes.',
    'Wide veins can imitate a herniation. They are seen with low CSF pressure and with a blocked vena cava.')
# ---- vessels
add('aorta', 'Abdominal aorta', V, 'Black: flowing blood gives no signal', 'Runs in front and slightly to the left of the spine and divides at L4.', 'Measure it on every lumbar MRI: 3 cm or more is an aneurysm, which can also cause back pain.')
add('ivc', 'Inferior vena cava', V, 'Dark to gray, depending on flow', 'Runs on the right side of the aorta. It forms at about L5 behind the right common iliac artery.', 'Slow flow makes it gray, which can look like thrombus on a single sequence.')
for s, side in SIDES:
    add(f'cia_{s}', f'{side} common iliac artery', V, 'Black: flowing blood gives no signal', 'Branch of the aorta that starts at L4 and divides in front of the sacroiliac joint.' + (' It crosses in front of the left common iliac vein.' if s == 'right' else ' The label may include the start of the external iliac artery.'),
        'Narrowing here can cause leg pain on walking, which imitates spinal stenosis.')
for s, side in SIDES:
    add(f'civ_{s}', f'{side} common iliac vein', V, 'Gray, because the flow is slow', 'Joins the vein of the other side at about L5 to form the inferior vena cava.' + (' It passes between the right common iliac artery and the spine and is flat there.' if s == 'left' else ''),
        'Compression of the left vein by the right artery (May–Thurner) favors thrombosis.' if s == 'left' else 'It lies close to the L5–S1 disc and is at risk in anterior surgery.')
# ---- muscles
for s, side in SIDES:
    add(f'mfat_{s}', f'{side} fat between the back muscles', F, BRIGHTFAT, 'Fat beside the spinous processes and in the planes between the multifidus and the erector spinae.',
        'Some fat between multifidus and lamina is normal. Compare both sides: fat inside the muscle itself means atrophy.')
MUSC = {'mf': ('multifidus muscle', 'The deepest and most medial of the large back muscles, beside the spinous processes. It is thickest at L4 to S1. In the thoracic part, this label includes the semispinalis and rotator muscles.', 'Fat replacement starts here and is most common at L4–L5 and L5–S1. A small amount of fat between muscle and lamina is normal.'),
        'lg': ('longissimus muscle', 'The middle column of the erector spinae, lateral to the multifidus. A plane of fat separates the two and is used in the Wiltse approach.', 'The border to the iliocostalis is hard to see at the lower levels and is approximate here.'),
        'il': ('iliocostalis muscle', 'The lateral column of the erector spinae. In the lumbar region its fibers lie beside and behind the quadratus lumborum.', 'It leaves the scan at the side. Its border to the longissimus and the muscles of the chest wall is approximate.'),
        'ql': ('quadratus lumborum muscle', 'Runs from the iliac crest to the 12th rib and the transverse processes, behind the psoas. Only its medial part is in the scan.', 'The plane around it is used for nerve blocks. The label is approximate at its lateral end.'),
        'psoas': ('psoas major muscle', 'Runs beside the lumbar bodies to the hip. The lumbar plexus lies inside its back part.', 'Compare both sides: an abscess after infection of a disc or a hematoma makes the muscle wide and bright.'),
        'crus': ('crus of the diaphragm', 'Tendon and muscle that hold the diaphragm to the upper lumbar bodies. The right crus is longer and thicker.', 'Its nodular parts can imitate lymph nodes. Follow them from slice to slice.')}
for k, (name, tip, path) in MUSC.items():
    for s, side in SIDES:
        add(f'{k}_{s}', f'{side} {name}' if k != 'psoas' else f'{side} {name}', M, MUS if k not in ('crus',) else 'Black to dark gray', tip, path)
# ---- organs, fascia, fat
for s, side in SIDES:
    add(f'kidney_{s}', f'{side} kidney', O, 'Intermediate; urine and simple cysts are bright', 'Beside the psoas at T12 to L3. Only the medial part is in the scan.', 'Look at the kidneys on every spine MRI: hydronephrosis, stones and tumors can cause back pain. The outline is approximate.')
    add(f'sinus_{s}', f'{side} renal sinus', O, 'Bright fat with darker vessels', 'Fat, vessels and collecting system at the hilum of the kidney.', 'A wide, fluid-bright collecting system means hydronephrosis. A cyst beside the pelvis can look alike.')
add('liver', 'Liver', O, 'Dark gray', 'The part next to the spine is visible on the right side.', 'Far from the coil the image is noisy, so small lesions cannot be excluded here.')
add('spleen', 'Spleen', O, 'Dark gray in this scan', 'Visible on the left side of the upper slices.', 'Its borders are approximate, and the signal is weak so far from the midline.')
add('tlf', 'Thoracolumbar fascia', F, BLACK, 'The strong layer over the back muscles. The latissimus dorsi and the abdominal wall attach to it.', 'Edema in the fat just behind the fascia is common in people who lie for long and in obesity. After surgery, a collection that crosses the fascia needs attention.')
add('subq', 'Subcutaneous fat', F, 'Very bright, especially close to the coil', 'Fat between fascia and skin.', 'A bright layer of fluid behind the lower lumbar spine is often edema from lying. A dimple with a tract toward the canal suggests a dermal sinus.')
