"""Names and teaching notes for the cervical spine MRI atlas. Structures are listed by system; k is the key used in the label map.

Both sequences come from one visit: T2 = 3D turbo spin echo (SPACE), T1 = MPRAGE. hu says how a structure looks on each, since MRI has no
Hounsfield units. MASK gives the name used by the segmentation scripts when it differs from en.
"""
SYSTEMS = {'Cord & nerve roots': '#f2ec7a', 'Fluid spaces': '#7cc4ff', 'Discs': '#4fd8d0', 'Ligaments': '#ffc46b', 'Joints & foramina': '#ffd0e6', 'Vertebrae': '#c5ccd6',
           'Brain & skull base': '#c49bff', 'Vessels': '#ff6b78', 'Back of the neck': '#ff9d7a', 'Suboccipital muscles': '#ffb08a', 'Front and side of the neck': '#e3b98f',
           'Airway & glands': '#8fd9c4', 'Chewing muscles & tongue': '#d9a38f', 'Fat': '#a9b3a0'}
N, C, D, L, J, V, B, A, M, O, F, T, H, S = SYSTEMS
STRUCTURES, NUMBER, MASK = [], {}, {}


def add(k, en, sys, hu, tip, path, mask=None):
    NUMBER[k] = len(STRUCTURES) + 1
    MASK[k] = mask or en
    STRUCTURES.append(dict(k=k, en=en, sys=sys, hu=hu, tip=tip, path=path))


def pair(k, name, *rest, mask=None):
    for s, side in (('right', 'Right'), ('left', 'Left')):
        add(f'{k}_{s}', f'{side} {name}', *rest, mask=f'{side} {mask or name}')


MUS = 'T2: dark. T1: intermediate gray, with thin dark fascia between muscles'
MARROW = 'T2: dark to intermediate gray. T1: dark on this MPRAGE; a routine T1 spin echo shows normal marrow brighter than disc'
FLUID = 'T2: the brightest tissue. T1: dark'
LIG = 'Dark on T2; dark on T1'
ART = 'T2: mostly dark, because blood flows (flow void). T1: often bright, because fresh blood flows into the slab'
VEIN = 'T2: variable. T1: gray to dark'
GLAND = 'T1: darker than muscle on this MPRAGE'

# ---- cord and rootlets
add('cord', 'Spinal cord and medulla oblongata', N, 'T2: gray, with faintly brighter gray matter inside. T1: bright against dark fluid', 'The medulla becomes the spinal cord at the foramen magnum. No visible line marks the border, so they share one label. The cervical enlargement, at about C4 to T1, gives off the roots for the arm.',
    'On T2 look for a bright spot inside the cord, on two planes: compression, multiple sclerosis, myelitis or infarct. Measure compression on axial slices, not only on the midline sagittal slice.', 'Spinal cord')
ROOT = {'C2': ('Its dorsal root supplies the back of the scalp (greater occipital nerve).', 'Pain at the back of the head can come from the C2 root or ganglion.'),
        'C3': ('It leaves the canal through the C2–C3 foramen.', 'A C3 root problem is uncommon and causes neck and suboccipital pain without arm weakness.'),
        'C4': ('It leaves through the C3–C4 foramen and contributes to the phrenic nerve (C3 to C5).', 'Pain runs to the shoulder top; there is no arm weakness.'),
        'C5': ('It leaves through the C4–C5 foramen.', 'Weak deltoid and biceps. Shoulder disease can look similar.'),
        'C6': ('It leaves through the C5–C6 foramen.', 'One of the two roots most often compressed. Thumb-side numbness, weak wrist extension, reduced biceps reflex.'),
        'C7': ('It leaves through the C6–C7 foramen.', 'One of the two roots most often compressed. Middle finger numbness, weak triceps, reduced triceps reflex.'),
        'C8': ('It leaves through the C7–T1 foramen. There is a C8 root but no C8 vertebra.', 'Weak finger flexion and hand muscles. Also think of the lung apex and the ulnar nerve.'),
        'T1': ('It leaves below the T1 vertebra. From here down, roots carry the number of the vertebra above the foramen.', 'A T1 root problem is rare. Horner syndrome with hand weakness suggests a lung apex tumor.')}
for r, (tip, path) in ROOT.items():
    pair(r.lower(), f'{r} nerve rootlets', N, 'T2: thin gray lines in bright fluid', 'Front and back rootlets between the cord and the exit of the root. ' + tip, path)
for r, (tip, path) in ROOT.items():
    if r != 'T1':
        pair('nr_' + r.lower(), f'{r} nerve root and ganglion', N, 'T2: gray, between bright fat and veins', ('It lies behind the lateral joint of C1 and C2, not in a bony foramen like the roots below.' if r == 'C2' else tip) + ' The label covers the root and the dorsal root ganglion in the foramen.', path if r != 'C2' else 'Pain at the back of the head can come from this ganglion. A long screw in the lateral mass of C1 can hurt it.')

pair('bp', 'brachial plexus roots and trunks', N, 'T1: dark to gray bundles between the two scalene muscles, with fat around them', 'The C5 to T1 roots join between the anterior and middle scalene. The label covers the space with the nerves and the small vessels beside them, not each nerve alone.', 'Look here for a mass, for stretched nerves after trauma, and for a tumor that grows up from the lung apex.')

# ---- fluid
add('csf', 'Cerebrospinal fluid: cervical canal and cisterns', C, FLUID, 'The subarachnoid space around the cord and the brainstem. The cisterna magna lies behind the medulla, the premedullary and prepontine cisterns in front of the brainstem; they are open to each other, so all share one label. In this person the sac measures about 12 to 14 mm from front to back between C3 and C7.',
    'Loss of the bright rim in front of and behind the cord is an early sign of canal stenosis. Dark streaks in the fluid are often flow, not disease. Crowding of the cisterna magna by low tonsils suggests a Chiari I malformation.', 'Cerebrospinal fluid (subarachnoid space)')
add('v4', 'Fourth ventricle', C, FLUID, 'It lies between the pons and the cerebellum and opens into the cisterna magna.', 'A mass in the posterior fossa can narrow it and cause hydrocephalus.', 'Fourth ventricle')

# ---- discs
DISC = {'C2–C3': ('The highest disc. There is no disc between the skull, C1 and C2.', 'It degenerates least often. Count the levels from here: C2 has the dens.'),
        'C3–C4': ('It lies in front of the exit of the C4 roots.', 'A herniation here presses on the C4 root or the cord.'),
        'C4–C5': ('It lies in front of the exit of the C5 roots.', 'A herniation here presses on the C5 root or the cord.'),
        'C5–C6': ('It lies in front of the exit of the C6 roots.', 'One of the two levels that degenerate most often. A herniation here presses on the C6 root.'),
        'C6–C7': ('It lies in front of the exit of the C7 roots.', 'One of the two levels that degenerate most often. A herniation here presses on the C7 root.'),
        'C7–T1': ('The transition from the cervical to the thoracic spine.', 'Make sure that this level is on the images: injuries here are easily missed. A herniation presses on the C8 root.')}
for d, (tip, path) in DISC.items():
    add('d' + d.replace('–', '').lower(), d + ' disc', D, 'T2: intermediate in the center, dark at the edge. T1: brighter than marrow on this MPRAGE', tip, path, 'C7-T1 disc' if d == 'C7–T1' else d.replace('–C', '-') + ' disc')

# ---- vertebrae
add('c1_ant', 'C1 anterior arch', V, MARROW, 'The front of the atlas ring. C1 has no body and no spinous process.', 'The gap between this arch and the dens is normally less than 3 mm in adults on radiographs, and less than 2 mm on CT. A wider gap means instability.', 'C1 anterior arch')
pair('c1_lat', 'C1 lateral mass', V, MARROW, 'It carries the occipital condyle above and rests on C2 below.', 'In a burst fracture of C1 (Jefferson fracture) both lateral masses move outward.')
add('c1_post', 'C1 posterior arch', V, MARROW, 'The vertebral artery crosses its upper surface on each side.', 'It can be split or partly missing as a normal variant, with smooth edges. A fracture has sharp edges.')
add('c2_body', 'C2 body and dens (odontoid process)', V, MARROW, 'The dens points up from the body of C2 behind the front arch of C1. The head turns around it. No visible line separates the two in an adult, so they share one label.', 'Most dens fractures cross its base. In rheumatoid arthritis look for erosion of the dens and a soft tissue mass (pannus) around it.', 'C2 vertebral body and dens (odontoid process)')
BODY = {'C3': 'The first of the typical cervical vertebrae.', 'C4': 'It lies at about the level of the upper edge of the thyroid cartilage.', 'C5': 'It lies at the middle of the cervical curve.', 'C6': 'It lies at about the level of the cricoid cartilage, where the larynx becomes the trachea.', 'C7': 'The largest cervical body, with small or no uncinate processes.', 'T1': 'The first vertebra that carries a rib.'}
for v, tip in BODY.items():
    add(v.lower() + '_body', v + ' vertebral body', V, MARROW, tip + (' Its raised side edges, the uncinate processes, hug the disc above.' if v in ('C3', 'C4', 'C5', 'C6') else ''),
        'Check the height, the alignment of the front and back edges and the marrow signal. ' + ('Bone spurs of the uncinate process narrow the foramen from the front.' if v in ('C3', 'C4', 'C5', 'C6') else 'Edema after trauma is best seen on STIR or fat-suppressed T2, which this data does not have.'))
for v in ('C2', 'C3', 'C4', 'C5', 'C6', 'C7'):
    pair(v.lower() + '_unc', f'{v} uncinate process', V, MARROW, 'The raised side edge on top of the vertebral body. With the vertebra above it forms the uncovertebral joint.', 'Bone spurs here narrow the foramen from the front and are a common cause of arm pain.') if v != 'C2' else None
    pair(v.lower() + '_pil', f'{v} articular pillar', V, MARROW, 'The column of bone between the upper and lower joint surfaces, with the pedicle. The border with the body and the lamina is not a visible line, so it is approximate.',
         'On sagittal slices the pillars overlap like roof tiles. One that has slipped forward, with an empty joint, is a dislocated facet.')
pair('t1_pil', 'T1 articular and transverse processes', V, MARROW, 'The transverse process of T1 points out and back and carries the first rib.', 'A long C7 transverse process or a cervical rib above it can press on the brachial plexus.')
SPIN = {'C2': ('The thickest spinous process of the upper neck, split at its tip. Deep neck muscles attach to it.', 'A fracture through both sides of the C2 arch is a hangman fracture.'), 'C7': ('The long spinous process that you can feel at the base of the neck.', 'A pulled-off tip of C7 or T1 is a clay-shoveler fracture and is stable.'),
        'T1': ('Often as prominent as C7.', 'Do not use the most prominent process alone to count levels.')}
for v in ('C2', 'C3', 'C4', 'C5', 'C6', 'C7', 'T1'):
    tip, path = SPIN.get(v, ('The two laminae meet in a short spinous process.', 'Fluid between two spinous processes after trauma suggests a ligament tear.'))
    add(v.lower() + '_spin', f'{v} laminae and spinous process', V, MARROW, tip, path)

add('t2', 'T2 vertebra', V, MARROW, 'Only its upper edge is on these images.', 'Use a thoracic spine MRI to assess it.')
pair('rib1', 'first rib', V, MARROW, 'It starts at T1 and curves around the lung apex. Only its back part is on these images.', 'The brachial plexus and the subclavian artery cross it. Follow it to T1 to check that you counted the levels correctly.')
pair('rib2', 'second rib', V, MARROW, 'The posterior scalene is attached to it. Only its back part is on these images.', 'Use the ribs to confirm the level of T1 and T2.')

# ---- joints and foramina
pair('aoj', 'atlanto-occipital joint', J, 'T1: thin bright line of cartilage between dark bones', 'The joint between the occipital condyle and the cup of the C1 lateral mass. Nodding happens here.', 'After high-energy trauma, a wide or uneven joint space suggests atlanto-occipital dissociation.')
pair('laa', 'lateral atlanto-axial joint', J, 'T1: bright line of cartilage between dark bones. T2: thin line between dark bone edges', 'The joint between C1 and C2 on each side. About half of the turning of the head happens at C1–C2.', 'It is a common and overlooked site of osteoarthritis, and causes pain at the back of the head.')
LV = (('C2', 'C3', 'C3'), ('C3', 'C4', 'C4'), ('C4', 'C5', 'C5'), ('C5', 'C6', 'C6'), ('C6', 'C7', 'C7'), ('C7', 'T1', 'C8'))
for a, b, r in LV:
    pair(f'fj_{a}{b}'.lower(), f'{a}–{b} facet joint', J, 'T2: thin gray to bright line between dark bone edges', 'It slopes down and back, so sagittal slices through the pillars show it best. The label covers the joint space and the thin bone edges.', 'Look for osteoarthritis, fluid and widening. Overgrowth narrows the foramen from behind.', mask=f'{a}-{b} facet joint')
for a, b, r in LV:
    pair(f'nf_{a}{b}'.lower(), f'{a}–{b} intervertebral foramen', J, 'T1 and T2: bright fat and veins', f'The {r} root leaves here. In the neck a root leaves above the vertebra with its number{"; C8 leaves below C7" if r == "C8" else ""}. The foramen points forward and out, so axial and oblique slices show it better than sagittal ones. The label covers the fat and veins around the nerve; its outer border is approximate.',
         'Disc or uncinate spurs narrow it from the front, the facet joint from behind.', mask=f'{a}-{b} intervertebral foramen')

# ---- ligaments
add('all', 'Anterior longitudinal ligament', L, LIG, 'It runs along the front of the bodies and discs. MRI cannot separate it from the outer disc fibers, so the label is approximate.', 'A gap in this black line after trauma, with fluid in front of the spine, suggests an extension injury.')
add('pll', 'Posterior longitudinal ligament', L, LIG, 'It runs along the back of the bodies and discs, inside the canal. It is fused with the dura on the image, so the label is approximate.', 'Ossification (OPLL) makes a thick black band behind the bodies and narrows the canal; CT confirms it.')
add('tl', 'Transverse ligament of the atlas', L, LIG, 'It holds the dens against the front arch of C1. The thin tectorial membrane behind it touches it and is not labeled.', 'A torn or lax transverse ligament lets C1 slip forward and can compress the cord. Rheumatoid arthritis and trauma are typical causes.')
for a, b, r in LV:
    add(f'lf_{a}{b}'.lower(), f'{a}–{b} ligamentum flavum', L, 'T2: dark. T1: gray to dark', 'It joins neighboring laminae and forms the back wall of the canal.', 'It thickens and buckles forward with age, most of all in extension, and then narrows the canal from behind.', f'{a}-{b} ligamentum flavum')
add('nuchal', 'Nuchal and interspinous ligaments', L, 'Dark lines with bright fat between them', 'The midline septum from the skull to C7, with the ligaments between the spinous processes. It separates the right and left neck muscles.', 'Bright T2 signal with fat suppression after trauma suggests a tear. Small ossifications are common and harmless.')

# ---- posterior fossa and skull base
add('pons', 'Pons', B, 'T2: gray. T1: bright', 'The bulge in front of the fourth ventricle. The basilar artery lies on its front surface.', 'Only its lower part is on these images. A brain MRI is needed to assess it.')
add('cbl', 'Cerebellum', B, 'T2: gray with thin bright folds. T1: bright', 'Only the lower part is covered here.', 'Look at it on every cervical spine MRI: tumors and infarcts are found here by chance.')
pair('ton', 'cerebellar tonsil', B, 'T2: gray. T1: bright', 'The lowest part of the cerebellum, on both sides of the midline. In this person both tonsils end above the foramen magnum.', 'Tonsils 5 mm or more below the foramen magnum suggest a Chiari I malformation. Then look for a syrinx in the cord.')
pair('cond', 'occipital condyle', B, MARROW, 'It sits in the cup of the C1 lateral mass. Its upper border with the rest of the skull base is not a visible line, so it is approximate.', 'Condyle fractures are hard to see on radiographs. CT shows them best.')
add('cliv', 'Clivus and basiocciput', B, 'T2: gray. T1: dark on this MPRAGE; bright on a routine adult T1 spin echo because of fatty marrow', 'The slope of bone in front of the brainstem. Its lower tip is the basion.', 'On CT the distance from the basion to the tip of the dens is under 8.5 mm in 95% of adults. Dark marrow on a routine T1 can mean metastasis or chordoma.')

# ---- vessels
pair('va', 'vertebral artery', A, ART, 'It enters the transverse foramen of C6 in about 9 of 10 people, runs up to C1, turns behind the lateral mass and enters the skull. In this person the left artery is larger, a common variant. The loops beside C1 and C2 are labeled only in part, because they could not be followed reliably.',
     'A missing flow void, or a bright crescent in the wall on fat-suppressed T1, suggests dissection. Think of it in neck pain after trauma or with a posterior stroke.')
add('bas', 'Basilar artery', A, ART, 'Both vertebral arteries join in front of the lower pons to form it.', 'A missing flow void can mean thrombosis, which is an emergency.')
pair('cca', 'common carotid artery', A, ART, 'It runs beside the trachea and thyroid and divides at about C3 to C4 in this person.', 'It lies next to the path of an anterior approach to the cervical spine.')
pair('ica', 'internal carotid artery', A, ART, 'It lies behind and lateral to the external carotid artery at first and has no branches in the neck. This label is approximate near the skull.', 'Dissection makes a bright crescent in the wall on fat-suppressed T1.')
pair('eca', 'external carotid artery', A, ART, 'The front branch of the carotid fork. It supplies the face. Only its first part is labeled, and approximately.', 'Tell it from the internal carotid artery by its branches.')
pair('ijv', 'internal jugular vein', A, VEIN, 'It lies lateral to the carotid artery. In this person the left vein is much larger; one side is often larger.', 'Slow flow can look like a clot. Check a second sequence before you call thrombosis.')
pair('ejv', 'external jugular vein', A, VEIN, 'It runs down over the sternocleidomastoid muscle under the skin. Only the parts that can be seen clearly are labeled.', 'Do not mistake its round cross-section for a lymph node; follow it up and down.')
pair('vvp', 'vertebral venous plexus', A, 'T2 and T1: bright', 'Veins and fat around the vertebral artery in the transverse foramina. They cannot be told apart here, so they share one label.', 'It shows the artery as a dark dot on T2. Do not mistake asymmetric veins for a dissection.')
add('aev', 'Anterior and lateral epidural veins and fat', A, 'T2: bright, but less than the spinal fluid. T1: bright', 'The veins and fat between the dura and the walls of the canal, in front and at the sides.', 'It is normally thin. A wider layer after a spinal tap suggests low fluid pressure; a one-sided mass suggests a herniation or hematoma.')

# ---- muscles
pair('trap', 'trapezius', M, MUS, 'The outermost muscle at the back of the neck and shoulder. It is thin above C4.', 'Shrinkage of one side suggests damage of the accessory nerve, for example after neck surgery.')
pair('spl', 'splenius capitis and cervicis', M, MUS, 'It wraps around the deeper muscles from the midline to the mastoid and the upper transverse processes. The two parts share one label.', 'It turns the head to the same side. Compare its size on both sides in torticollis.')
pair('ssc', 'semispinalis capitis and longissimus capitis', M, MUS, 'Semispinalis capitis is the large muscle under the splenius. A tendon crosses it near C2–C3. The thin longissimus capitis at its side shares the label.', 'The greater occipital nerve passes through it.')
pair('deep', 'semispinalis cervicis', M, MUS, 'It lies under the semispinalis capitis and runs from the upper thoracic transverse processes to the spinous processes of C2 to C5.', 'It holds the neck upright. Surgery that detaches it from C2 can lead to a forward-bent neck.')
pair('mult', 'multifidus', M, MUS, 'The deepest of the larger muscles, directly on the laminae and facet joints. It is separated from the semispinalis cervicis by a dark line at C4 to C7; above and below that the border is approximate.', 'Fatty change is common in long-standing neck pain and after whiplash or surgery from behind.')
pair('intsp', 'interspinal muscles', M, MUS, 'Small paired muscles between neighboring spinous processes, beside the midline.', 'Edema here after trauma suggests an injury of the ligaments between the spinous processes.')
pair('lev', 'levator scapulae', M, MUS, 'It runs from the upper transverse processes to the shoulder blade. Its border with the splenius is not always visible, so it is approximate there.', 'It forms part of the floor of the posterior triangle.')
pair('lsp', 'longissimus and iliocostalis cervicis', M, MUS, 'Thin muscles at the side of the lower neck. Their borders are hard to see, so this label is approximate.', 'They matter little for diagnosis but help to orient on axial slices.', mask='longissimus and iliocostalis cervicis')
pair('rhom', 'rhomboid minor', M, MUS, 'It lies under the trapezius at C7 to T1 and runs to the shoulder blade.', 'Only its upper part is on these images.')
pair('oci', 'obliquus capitis inferior', O, MUS, 'It runs from the spinous process of C2 to the transverse process of C1 and turns the head.', 'The greater occipital nerve curves around its lower edge.')
pair('ocs', 'obliquus capitis superior', O, MUS, 'It runs from the transverse process of C1 up to the skull. Its borders are faint here, so the label is approximate.', 'With the two muscles below it, it borders the suboccipital triangle, where the vertebral artery lies.')
pair('rcpmaj', 'rectus capitis posterior major', O, MUS, 'It runs from the spinous process of C2 to the skull.', 'The suboccipital triangle lies lateral to it.')
MASK.update(rcpmaj_right='Right rectus capitis posterior major', rcpmaj_left='Left rectus capitis posterior major')
pair('rcpmin', 'rectus capitis posterior minor', O, MUS, 'The small muscle beside the midline between the back arch of C1 and the skull.', 'It is connected to the dura and has been linked to headache that starts in the neck.')
pair('scm', 'sternocleidomastoid', F, MUS, 'It runs from the mastoid to the sternum and clavicle, and divides the neck into front and back triangles.', 'A swelling in a newborn with a tilted head suggests congenital torticollis.')
pair('sca', 'anterior scalene', F, MUS, 'It runs to the first rib. The phrenic nerve lies on its front surface.', 'The brachial plexus and subclavian artery pass between it and the middle scalene. Look here in thoracic outlet syndrome.')
pair('scm2', 'middle scalene', F, MUS, 'The largest scalene muscle, behind the brachial plexus.', 'It borders the gap through which the brachial plexus leaves the neck.')
pair('sp', 'posterior scalene', F, MUS, 'The smallest scalene, behind the middle scalene. It runs to the second rib. The border between the two is often faint.', 'It helps to tell the scalene group from the levator scapulae behind it.')
pair('lcol', 'longus colli and longus capitis', F, MUS, 'The muscles in front of the spine. Longus capitis is the bulky upper part near the skull. No continuous line separates the two on these images, so they share one label. It is approximate at C6 to T1.', 'Fluid in front of them after trauma or infection widens the prevertebral space. On CT the soft tissue here is normally up to 6 mm at C2 and 18 mm at C6.')
pair('strap', 'infrahyoid (strap) muscles', F, MUS, 'Thin muscles in front of the larynx and thyroid. The individual muscles share one label, and it is approximate near the hyoid.', 'They mark the front border of the thyroid gland.')
pair('dig', 'digastric muscle, posterior belly', F, MUS, 'It runs from the mastoid toward the hyoid. The carotid arteries and jugular vein lie deep to it.', 'It is a landmark between the parotid space and the carotid space.', mask='digastric (posterior belly)')
# ---- airway and glands
add('air', 'Airway: pharynx, larynx and trachea', T, 'Black on both sequences', 'From top to bottom: nasopharynx, oropharynx, larynx and trachea. Air is continuous and no visible line separates the parts, so they share one label. The larynx ends at the cricoid cartilage, at about C6.', 'A narrow or shifted airway suggests a mass. Swallowing blurs the images at this level.', 'Pharyngeal, laryngeal and tracheal airway')
pair('piri', 'piriform sinus', T, 'Black on both sequences', 'The pocket of the hypopharynx beside the larynx. It is labeled only where tissue separates it from the rest of the airway.', 'A common hidden site of throat cancer. The two sides often differ in how much air they hold.')
pair('phw', 'lateral pharyngeal wall and palatine tonsil', T, 'T1: similar to muscle', 'The soft tissue beside the throat. The tonsil and the muscle around it share one label.', 'Tonsils are often large in young adults. One-sided enlargement needs a look in the mouth.')
add('epi', 'Epiglottis', T, 'T1: gray, between dark air', 'The thin flap behind the tongue base.', 'Thickening suggests inflammation or a tumor.')
add('hyoid', 'Hyoid bone', T, 'T1: gray marrow with a thin dark edge', 'The U-shaped bone above the thyroid cartilage, at about C3. Only its body is labeled.', 'It is a landmark on axial slices: the submandibular glands lie above and beside it, and the larynx below it.', 'Hyoid bone')
add('peg', 'Pre-epiglottic fat', T, 'T1: bright', 'The fat in front of the epiglottis.', 'Tumor that replaces this fat changes the stage of a cancer of the larynx.')
add('lar', 'Larynx: vocal folds and soft tissue', T, 'T1: gray, with cartilage around it', 'It lies in front of C5 in this person.', 'A fixed vocal fold can come from a recurrent nerve injury, for example after surgery on the front of the spine.', 'Larynx (vocal folds and arytenoids)')
CART = 'T1: bright fatty marrow inside a dark edge where it has turned to bone; gray to dark elsewhere'
pair('tcl', 'thyroid cartilage lamina', T, CART, 'The two laminae meet in front at the Adam’s apple.', 'Uneven bone formation is normal and can look like tumor invasion.')
pair('tch', 'superior horn of the thyroid cartilage', T, 'T1: dark', 'It points up from the back edge of the lamina toward the hyoid.', 'It can break in strangulation. Do not mistake it for a foreign body or a vessel.')
add('cric', 'Cricoid cartilage', T, CART, 'The only full ring of the airway, at about C6. It marks the lower end of the larynx.', 'Cancer that destroys it usually rules out surgery that saves the voice.')
pair('aryt', 'arytenoid cartilage', T, CART, 'It sits on top of the back of the cricoid and moves the vocal fold. The label is approximate.', 'It can be dislocated by a breathing tube.')
add('hypo', 'Hypopharynx and pharyngeal constrictors', T, 'T1: similar to muscle', 'The muscular tube behind the larynx. It passes into the esophagus at about C6.', 'Swelling here is common after anterior cervical surgery.', 'Pharyngeal constrictors and hypopharynx')
add('eso', 'Esophagus', T, 'T1: similar to muscle', 'It starts at about C6 and lies behind the trachea.', 'It lies directly in front of the spine and can be hurt by a loose screw or during anterior surgery.', 'Oesophagus')
pair('thy', 'thyroid lobe', T, 'T1: slightly brighter than muscle', 'It lies beside the lower larynx and upper trachea, medial to the carotid artery.', 'Nodules are a common chance finding on cervical spine MRI. Ultrasound is the next step when one is needed.')
pair('par', 'parotid gland', T, GLAND, 'It lies behind and outside the jaw. The label covers the part that can be seen clearly.', 'Most parotid masses are benign, but every one needs a workup.')
pair('smg', 'submandibular gland', T, GLAND, 'It lies below the jaw. Its label is approximate.', 'A swollen gland that hurts at meals suggests a duct stone.')
add('pal', 'Soft palate and uvula', T, 'T1: gray to bright', 'It separates the nose from the mouth part of the throat.', 'A long, thick palate is common in snoring and sleep apnea.', 'Soft palate and uvula')
# ---- others at the edge
add('tong', 'Tongue', H, 'T1: gray, streaked with fat', 'Only the back part is shown, because the face was removed from the public data.', 'It is not the target of a spine MRI, but look for a mass at its base.')
pair('mass', 'masseter', H, MUS, 'The chewing muscle outside the jaw.', 'Enlargement on both sides is common in people who grind their teeth.')
pair('mpt', 'medial pterygoid', H, MUS, 'The chewing muscle inside the jaw.', 'Dental infection can spread into it and lock the jaw.')
pair('lpt', 'lateral pterygoid', H, MUS, 'It opens the jaw and pulls the joint disc forward.', 'Only its lower part is on these images.')
pair('tem', 'temporalis', H, MUS, 'It runs from the side of the skull to the coronoid process of the jaw. Only its lower end is on these images.', 'It closes the jaw. Shrinkage on one side suggests damage of the mandibular nerve.')
pair('mand', 'mandible', H, 'T1: dark edge with bright fatty marrow', 'The ramus and angle of the jaw, between the masseter and the medial pterygoid. The front part is not on these images.', 'Dark marrow on one side suggests infection, radiation damage or tumor.')
# ---- fat
add('efat', 'Posterior epidural and interlaminar fat', S, 'Bright on T1; bright on T2 without fat suppression', 'Fat behind the dura, between the laminae. The neck has much less than the lumbar spine.', 'Fluid or soft tissue that replaces it suggests a hematoma or abscess.')
add('subq', 'Subcutaneous fat', S, 'Bright on T1', 'Fat under the skin.', 'A thick pad at the base of the neck can be normal, or occur with steroid use.')
FAT = 'Bright on T1'
add('rpf', 'Retropharyngeal fat', S, FAT, 'A thin layer between the pharynx and the muscles in front of the spine.', 'Infection from the throat can spread down here into the chest. Look for fluid or a wide space.')
pair('ppf', 'parapharyngeal fat', S, FAT, 'The triangle of fat beside the pharynx.', 'The direction in which it is pushed shows where a mass comes from.')
pair('pgf', 'paraglottic fat', S, FAT, 'The thin fat between the vocal folds and the thyroid cartilage.', 'Cancer of the larynx can spread through it from one level to another.')
add('sof', 'Suboccipital and interspinous fat', S, FAT, 'Fat between the skull, the arches of C1 and C2 and the small muscles below the skull.', 'Edema here after trauma suggests a ligament injury.')
pair('pcf', 'posterior cervical space fat', S, FAT, 'Fat behind the sternocleidomastoid muscle, in the posterior triangle. It holds the accessory nerve and lymph nodes. Small vessels and nodes in it are not labeled one by one.', 'Look here for enlarged lymph nodes.')
