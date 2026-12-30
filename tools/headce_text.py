"""Names and teaching notes for the head CT without and with contrast. Notes that do not depend on contrast come from
head_text.py; k is the key used in the label map. Only structures with a border that can be seen on this CT are named."""
from head_text import STRUCTURES as BASE

SYSTEMS = {'Arteries': '#ff6b78', 'Veins & sinuses': '#5aa0ff', 'Dura & choroid plexus': '#ffc46b', 'Orbits & sella': '#c49bff', 'Brain': '#9ad48f', 'Ventricles & fissures': '#4fd8d0',
           'Muscles & glands': '#d9a38f', 'Skull': '#c5ccd6', 'Air spaces': '#c5ccd6'}
A, V, U, O, N, F, M, S, G = SYSTEMS
OLD = {s['k']: s for s in BASE}
STRUCTURES = []


def add(k, en, sys, hu, tip, path):
    STRUCTURES.append(dict(k=k, en=en, sys=sys, hu=hu, tip=tip, path=path))


def pair(k, en, sys, hu, tip, path):
    for side, name in (('right', 'Right'), ('left', 'Left')):
        add(f'{k}_{side}', f'{name} {en}', sys, hu, tip, path)


def old(k, sys, hu, **new):
    """A structure with the note of the head atlas; new replaces en, tip or path."""
    for q in ([k] if k in OLD else [f'{k}_right', f'{k}_left']):
        s = {**OLD[q], **new}
        add(q, s['en'], sys, hu, s['tip'], s['path'])


BLOOD = 'Blood about 35–60 HU without contrast, usually well above 100 HU with it'
DURA = 'Enhances, because the vessels of the dura have no blood–brain barrier'
BRAIN = 'Rises by only a few HU: the blood–brain barrier holds the contrast inside the vessels'
CSF = 'About 0–15 HU in both scans; it does not enhance'
MUS = 'Enhances moderately'
BONE = 'Above about 300 HU; use the bone window'
AIR = 'About −1000 HU; use the bone window'

# ---- arteries
pair('ica', 'internal carotid artery', A, BLOOD, 'Climbs through the neck and the carotid canal, bends forward through the cavernous sinus and ends above it in the anterior and middle cerebral arteries.',
     'In the cavernous sinus the artery and the vein are almost equally bright in this late scan, so the border there is approximate. For the vessels themselves use CT angiography, which is taken earlier and with thinner slices.')
pair('mca', 'middle cerebral artery', A, BLOOD, 'Runs sideways from the end of the internal carotid artery into the sylvian fissure and divides there into its branches. The label holds the first segment and the larger branches in the fissure.',
     'The hyperdense artery sign of an acute clot can be judged only without contrast: with contrast every open artery is bright. After contrast a clot is a gap in the bright line.')
add('aca', 'Anterior cerebral arteries', A, BLOOD, 'Run toward the midline above the optic chiasm, then upward side by side between the hemispheres and around the front of the corpus callosum. Both sides share one label.',
    'The anterior communicating artery between them is the most common place for an aneurysm. Blood between the hemispheres is seen best without contrast.')
add('bas', 'Basilar artery', A, BLOOD, 'Lies in front of the pons and divides into the two posterior cerebral arteries.', 'If it looks dense without contrast, think of a clot, and check the contrast scan for a gap.')
pair('pca', 'posterior cerebral artery', A, BLOOD, 'Starts at the tip of the basilar artery and curves around the midbrain. Only its first part is labeled.', 'The basal vein runs beside it around the midbrain. On a late scan both are bright.')
pair('va', 'vertebral artery, intracranial part', A, BLOOD, 'Enters through the foramen magnum and joins the other side in front of the lower brainstem. The two are often of different width.', 'A thin artery on one side is a common variant. A narrow, irregular one after neck pain can be a dissection.')
# ---- veins and sinuses
SINUS = 'Before contrast a sinus that is denser than about 70 HU can hold a clot, but thick blood after dehydration looks alike. With contrast a clot is a dark center with a bright rim (empty delta sign).'
add('iss', 'Inferior sagittal sinus', V, BLOOD, 'Runs in the free lower edge of the falx above the corpus callosum and opens into the straight sinus. It is thin and not seen in every person.', 'Do not confuse it with the pericallosal arteries, which lie directly on the corpus callosum in front.')
add('sss', 'Superior sagittal sinus', V, BLOOD, 'Runs in the upper edge of the falx from front to back. With contrast it is an evenly filled triangle on coronal slices.', SINUS)
add('conf', 'Confluence of sinuses (torcular)', V, BLOOD, 'The meeting point of the superior sagittal, straight and transverse sinuses at the back of the skull.', 'It is often not symmetric: the superior sagittal sinus usually drains mostly to one side, more often the right.')
pair('trs', 'transverse sinus', V, BLOOD, 'Runs sideways from the confluence along the edge of the tentorium.', 'One side is often narrow or partly absent. Round filling defects of the density of cerebrospinal fluid or fat are often normal arachnoid granulations.')
pair('sig', 'sigmoid sinus', V, BLOOD, 'Curves down behind the mastoid from the transverse sinus to the jugular bulb.', 'Check it when the mastoid cells are filled: infection can cause a clot here.')
pair('jug', 'jugular bulb and internal jugular vein', V, BLOOD, 'The wide start of the vein in the jugular foramen and its upper part in the neck.', 'The two sides differ in size in most people. A large bulb is a variant; a paraganglioma erodes the bone around it.')
add('strs', 'Straight sinus', V, BLOOD, 'Runs in the midline where the falx meets the tentorium, from the vein of Galen to the confluence.', 'If it is dense without contrast, look at the thalami: a clot of the deep veins harms both of them.')
add('galen', 'Vein of Galen', V, BLOOD, 'A short midline vein below and behind the splenium of the corpus callosum.', 'It receives the internal cerebral and basal veins. A clot here belongs to a deep venous thrombosis.')
add('icv', 'Internal cerebral veins', V, BLOOD, 'A pair of thin veins close to the midline in the roof of the third ventricle. Without contrast they can hardly be seen.', 'They mark the midline: when both lie to one side, there is a shift.')
pair('bvr', 'basal vein (Rosenthal)', V, BLOOD, 'Runs around the midbrain to the vein of Galen.', 'It runs beside the posterior cerebral artery and varies much from person to person.')
pair('cavs', 'cavernous sinus', V, BLOOD, 'Venous space beside the sella. With contrast it fills evenly; the nerves in its side wall show as tiny dark dots.', 'Look for a bulging outer wall, a filling defect, or a mass that grows in from the sella.')
# ---- dura and choroid plexus
add('falx', 'Falx cerebri', U, DURA, 'The fold of dura between the hemispheres: thin and hard to see without contrast, a clear line with it.', 'Even, thin enhancement is normal. Thick or nodular enhancement suggests a meningioma, a metastasis of the dura, or low pressure of the cerebrospinal fluid.')
add('tent', 'Tentorium cerebelli', U, DURA, 'The fold of dura between the cerebrum and the cerebellum. On axial slices it forms two lines that spread toward the petrous bones.', 'Without contrast a dense tentorium on one side can be a thin subdural hematoma. After contrast this can no longer be judged.')
pair('plex', 'choroid plexus', U, 'About 30–50 HU without contrast, clearly brighter with it; calcified parts above 100 HU in both', 'Makes the cerebrospinal fluid. It has no blood–brain barrier, so it always enhances. The largest part lies in the atrium of the lateral ventricle and is calcified here.',
     'Compare both scans: what is bright in both is calcium, what is bright only in the second is enhancement. Do not take the plexus for a tumor or for blood.')
add('calc', 'Calcified nodule beside the sinus', U, 'Far above 100 HU in both scans', 'A small nodule with a dense shell on the inner side of the skull, to the left of the lower superior sagittal sinus. The shell is bright in both scans, so its density is calcium and not contrast. It may be a harmless ossification of the dura or a small calcified meningioma; this scan does not decide between them.',
    'This is why the unenhanced scan comes first: on the contrast scan alone calcium, blood and enhancement look the same.')
# ---- orbits and sella
add('pit', 'Pituitary gland', O, 'Enhances strongly and early, because it has no blood–brain barrier', 'Lies in the sella between the cavernous sinuses. In this person most of the sella holds fluid and the gland looks like a thin layer on its floor (partially empty sella), a common finding that is usually harmless.', 'MRI is the method of choice for small adenomas. On CT look for a gland that bulges upward or is higher than about 10 mm.')
add('stalk', 'Pituitary stalk', O, 'Enhances, because it has no blood–brain barrier', 'A thin line from the floor of the third ventricle to the gland. It is seen well only with contrast.', 'It should be thinner than the basilar artery beside it. A thick stalk suggests inflammation, histiocytosis or a metastasis.')
old('lens', O, 'About 60–120 HU in both scans', tip='A dense biconvex disc at the front of the globe. Part of it can be missing here, because the front of the face was removed from the public scan.')
for k, h in (('globe', 'Vitreous about 0–15 HU, no enhancement'), ('on', 'Enhances little; the nerve sheath can enhance slightly')):
    old(k, O, h)
for k in 'mr lr sr ir'.split():
    old(k, O, 'Enhances clearly, more than the chewing muscles')
# ---- brain
add('cer', 'Cerebrum', N, BRAIN, 'Both hemispheres, cortex and white matter, share one label; lobes and gyri are not divided, because no line on the image separates them. Many thin bright lines in the sulci are normal arteries and veins.',
     'Any clear enhancement inside the brain is abnormal, apart from vessels: think of a metastasis, an abscess, a lymphoma, a glioma or a subacute infarct. Look closely at the border of gray and white matter, where metastases like to sit.')
for k in 'caud thal'.split():
    old(k, N, BRAIN)
pair('lent', 'lentiform nucleus', N, BRAIN, 'Putamen and globus pallidus together, between the internal and the external capsule. After contrast it stands out a little better, because gray matter holds more blood than white matter.', 'Calcium in the pallidum is common with age. Compare with the unenhanced scan before you call it enhancement.')
add('stem', 'Brainstem', N, BRAIN, 'Midbrain, pons and medulla share one label, because CT shows no border between them. Streaks between the petrous bones hide detail here.', 'Small lesions are missed easily. If the symptoms point here, MRI is needed.')
add('cbl', 'Cerebellum', N, BRAIN, 'Lies below the tentorium behind the brainstem. The label holds both hemispheres and the vermis.', 'A common site of metastases in adults, and easy to miss without contrast. Look at it slice by slice in a narrow window.')
add('pineal', 'Pineal gland', N, 'Often calcified, above 100 HU in both scans; the gland itself enhances', 'A small midline gland behind the third ventricle. Like the choroid plexus it has no blood–brain barrier.', 'A calcified part larger than about 10 mm, or a mass around it, needs MRI.')
# ---- ventricles
pair('lv', 'lateral ventricle', F, CSF, 'The fluid stays dark after contrast, so the enhancing plexus and veins in its wall stand out.', 'Enhancement along the wall suggests ventriculitis, lymphoma or tumor spread.')
add('v3', 'Third ventricle', F, CSF, OLD['v3']['tip'], 'A dense round nodule at its front upper end can be a colloid cyst; it is often dense already without contrast.')
add('v4', 'Fourth ventricle', F, CSF, OLD['v4']['tip'], 'Check that it lies in the midline. A mass in the cerebellum pushes it aside or closes it.')
pair('sylv', 'sylvian fissure', F, CSF, 'The fluid space between the temporal lobe and the frontal and parietal lobes. Branches of the middle cerebral artery run through it. In this person the two sides differ a little in width.',
     'Fresh blood here is bright without contrast. After contrast bright vessels in the fissure can hide or imitate it, so exclude bleeding first.')
# ---- muscles and glands
old('temporalis', M, MUS)
old('masseter', M, MUS, tip='Runs from the zygomatic arch to the outer surface of the mandible.')
old('latpt', M, MUS)
old('medpt', M, MUS, tip='Lies on the inner side of the mandibular ramus, below the lateral pterygoid.')
old('parotid', M, 'Enhances, but the fat in it keeps its density low', tip='Lies in front of and below the ear, behind the mandibular ramus.')
# ---- skull
add('front', 'Frontal bone', S, BONE, 'Forms the forehead and the roof of the orbits. Look at it in the bone window.', 'On a contrast scan look also at the bone: a metastasis can enhance in the marrow and in the dura beside it.')
pair('par', 'parietal bone', S, BONE, 'Forms the side and the top of the skull. Sutures separate it from the bones around it.', 'Small pits near the superior sagittal sinus are usually normal arachnoid granulations; lytic metastases have less sharp edges.')
pair('temp', 'temporal bone', S, BONE, 'Holds the ear, the mastoid cells and the carotid canal.', 'Its dense lower part causes streaks over the brainstem in both scans.')
add('occ', 'Occipital bone', S, BONE, 'Forms the back and the base of the skull around the foramen magnum.', 'The sinuses leave grooves on its inner side. Compare them with the bright sinuses.')
add('sph', 'Sphenoid bone', S, BONE, 'Lies in the middle of the skull base and carries the sella.', 'Meningiomas grow here often. They thicken the bone and enhance evenly.')
old('mand', S, BONE, tip='Only its upper part is in the scan. The condyle forms the temporomandibular joint.')
# ---- air spaces
old('fs', G, AIR)
old('eth', G, AIR, tip='Small air cells between the orbit and the nasal cavity. The paper-thin lamina papyracea separates them from the orbit.')
old('sphs', G, AIR)
old('maxs', G, AIR, tip='Lies below the orbit and beside the nasal cavity.')
old('mast', G, AIR)
