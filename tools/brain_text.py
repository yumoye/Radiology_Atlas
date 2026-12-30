"""Names and teaching notes for the brain MRI atlas. Structures are listed by system; k is the key used in the label map.

The three image types come from one healthy volunteer at 7 T: T1 = MPRAGE, T2 = turbo spin echo, T2* = gradient echo magnitude.
hu says how a structure looks on each, since MRI has no Hounsfield units. MASK gives the name used by the segmentation scripts.
"""
SYSTEMS = {'Ventricles & fluid': '#4fd8d0', 'Cerebral cortex (gray matter)': '#9ad48f', 'Deep gray matter': '#ff9d7a', 'White matter': '#f3e3bd', 'Brainstem & cerebellum': '#c49bff',
           'Pituitary & visual pathway': '#ffc46b', 'Sulci & fissures': '#7cc4ff', 'Arteries': '#ff6b78', 'Veins': '#5aa0ff', 'Dura': '#c5ccd6'}
V, C, D, W, F, P, S, A, N, M = SYSTEMS
STRUCTURES, MASK = [], {}


def add(k, mask, en, sys, hu, tip, path):
    MASK[k] = mask
    STRUCTURES.append(dict(k=k, en=en, sys=sys, hu=hu, tip=tip, path=path))


def pair(k, mask, name, *rest):
    for side, title in (('right', 'Right'), ('left', 'Left')):
        add(f'{k}_{side}', f'{mask}_{side[0]}', f'{title} {name}', *rest)


FLUID = 'T1: dark. T2: the brightest tissue. T2*: gray'
GRAY = 'T1: gray, darker than white matter. T2: brighter than white matter'
WHITE = 'T1: bright. T2: darker than gray matter'
IRON = 'T1: gray. T2 and T2*: dark, because it contains iron'
ARTERY = 'T1: bright, because fresh blood flows into the slab at 7 T. T2: dark (flow void). T2*: bright'
VEIN = 'T1: gray, partly bright. T2: dark (flow void)'
DEEPVEIN = 'T2 and T2*: dark. T1: gray to dark'
FOLIA = 'T1: gray folia with thin bright white matter inside'
DURA = 'T1: a thin gray line. T2: dark'

# ---- ventricles and fluid
pair('lv', 'lv', 'lateral ventricle', V, FLUID, 'Frontal horn, body, atrium, occipital horn and temporal horn form one space, so they share one label. It opens into the third ventricle through the foramen of Monro.',
     'Slight asymmetry is common. Early widening of the temporal horns while the sulci stay small suggests acute hydrocephalus. An Evans index above 0.3 suggests enlarged ventricles, but the index also rises with age.')
add('v3', 'v3', 'Third ventricle', V, FLUID, 'A narrow midline slit between the two thalami. It continues into the cerebral aqueduct behind.',
    'Check that it lies in the midline. A colloid cyst sits at its roof near the foramen of Monro and can cause sudden hydrocephalus.')
add('aqueduct', 'aq', 'Cerebral aqueduct', V, FLUID, 'The narrow channel through the midbrain that joins the third and fourth ventricles. The sagittal plane shows its whole course.',
    'If the lateral and third ventricles are large and the fourth is normal, suspect obstruction here. Fast flow can make it dark on T2; this is normal.')
add('v4', 'v4', 'Fourth ventricle', V, FLUID, 'Lies behind the pons and upper medulla and in front of the cerebellum.',
    'It should be in the midline and symmetric. Medulloblastoma and ependymoma are typical masses here in children.')
pair('plex', 'cp', 'choroid plexus', V, 'T1: gray inside dark fluid. T2: a gray net inside bright fluid', 'Produces cerebrospinal fluid. Its largest part, the glomus, lies in the atrium of the lateral ventricle.',
     'Small cysts in the glomus are common and harmless. The choroid plexus enhances normally after contrast.')
add('sas', 'sas', 'Subarachnoid space and cisterns', V, FLUID, 'The fluid over the brain surface and in the basal cisterns. The spaces are open to each other, so they share one label. Named sulci have their own labels where the fluid between two gyri is wide enough.',
    'Look for effaced sulci or cisterns: they suggest swelling, a mass or raised pressure. High signal in the sulci on FLAIR can mean subarachnoid blood, pus or protein.')

# ---- deep gray matter
pair('caud', 'caud', 'caudate nucleus and nucleus accumbens', D, GRAY, 'A C-shaped nucleus along the lateral ventricle. The nucleus accumbens joins it below the frontal horn; no visible line separates them, so they share one label.',
     'Atrophy of the caudate head widens the frontal horns, as in Huntington disease.')
pair('put', 'put', 'putamen', D, 'T1: gray, darker than the globus pallidus. T2 and T2*: gray, darker with age', 'The lateral part of the lentiform nucleus, between the external capsule and the globus pallidus. It is supplied mainly by the lenticulostriate arteries.',
     'A common site of hypertensive hemorrhage and lacunar infarcts. Fluid-filled spaces around the small arteries are common here and follow fluid on all sequences.')
pair('gpe', 'gpe', 'globus pallidus, external part', D, IRON, 'The lateral of the two parts of the globus pallidus. A thin sheet of white matter separates it from the internal part.',
     'Bright signal of both sides on T2 suggests carbon monoxide poisoning or another toxic or hypoxic injury.')
pair('gpi', 'gpi', 'globus pallidus, internal part', D, IRON, 'The medial part of the globus pallidus, next to the internal capsule. It is the main output of the basal ganglia to the thalamus.',
     'A target for deep brain stimulation in dystonia and Parkinson disease. High T1 signal of both sides is typical of chronic liver disease.')
pair('clau', 'claus', 'claustrum', D, 'T1: a thin gray line between two bright capsules', 'A thin sheet of gray matter between the external and extreme capsules, deep to the insula. The label covers the parts that are clearly visible.',
     'Bright T2 signal of the claustrum on both sides has been described in refractory status epilepticus, mostly after a febrile illness.')
pair('thal', 'thal', 'thalamus', D, 'T1: slightly darker than white matter. T2: gray', 'Oval gray matter beside the third ventricle, medial to the posterior limb of the internal capsule. Its single nuclei are not labeled, because their borders are not reliable here.',
     'Restricted diffusion in the medial part of both thalami suggests an artery of Percheron infarct or occlusion of the top of the basilar artery. Swelling of both suggests deep venous thrombosis, though it can be uneven.')
pair('stn', 'stn', 'subthalamic nucleus', D, IRON, 'A small lens-shaped nucleus above and lateral to the substantia nigra, below the thalamus. T2* at 7 T shows it well.',
     'A common target for deep brain stimulation in Parkinson disease. A small infarct or hemorrhage here can cause hemiballism on the opposite side, but lesions of the caudate and putamen cause it more often.')
pair('hypot', 'hyp', 'hypothalamus', D, GRAY, 'The wall and floor of the front part of the third ventricle, below the thalamus. Its outer border cannot be seen, so no line is drawn there.',
     'Symmetric bright T2 signal here suggests Wernicke encephalopathy or neuromyelitis optica. A mass suggests a glioma or a craniopharyngioma that grows up from below.')
add('mam', 'mam', 'Mammillary bodies', D, 'T1: bright. T2: gray, outlined by bright fluid', 'Two small round bodies behind the pituitary stalk, at the end of the fornix. They touch in the midline and share one label.',
    'Enhancement or bright T2 signal supports acute Wernicke encephalopathy. Small mammillary bodies are a late sign of it.')
pair('hip', 'hip', 'hippocampus', D, GRAY, 'Lies in the floor of the temporal horn. The coronal plane shows it best. Its layers are partly visible on T2 but are not labeled one by one.',
     'A small hippocampus with bright T2 signal is the sign of mesial temporal sclerosis, a cause of epilepsy. Atrophy is typical of Alzheimer disease.')
pair('amy', 'amy', 'amygdala', D, GRAY, 'Lies in front of the hippocampus and the tip of the temporal horn, under the uncus. Its upper and front borders with the nearby cortex are approximate.',
     'Swelling with bright T2 signal here suggests autoimmune limbic encephalitis or herpes encephalitis.')
add('pineal', 'pineal', 'Pineal gland', D, 'T1 and T2: gray, often with a small cyst inside', 'A small midline gland behind the third ventricle and above the superior colliculi.',
    'Small smooth cysts are a common chance finding. A mass here can block the aqueduct and limit upward gaze (Parinaud syndrome).')

# ---- white matter
pair('wm', 'wm', 'cerebral white matter', W, WHITE, 'The white matter of one hemisphere. No visible line separates the lobes inside it, so it has one label on each side.',
     'Vasogenic edema spreads through white matter and spares the cortex. Lesions next to the ventricles and the cortex suggest multiple sclerosis; patchy change in older people is usually small vessel disease.')
add('cc', 'cc', 'Corpus callosum', W, WHITE, 'The large band of white matter that joins the hemispheres: rostrum, genu, body and splenium. The sagittal plane shows its whole length. Its side borders inside the white matter cannot be seen, so no line is drawn there.',
    'Lesions on its lower surface suggest multiple sclerosis. A mass that crosses it suggests glioblastoma or lymphoma. Diffuse axonal injury often affects the splenium.')
pair('ic', 'ic', 'internal capsule', W, WHITE, 'White matter between the lentiform nucleus and the caudate nucleus and thalamus. Anterior limb, genu and posterior limb have no border between them. Its upper and lower ends continue into other white matter, so no line is drawn there.',
     'The posterior limb carries the corticospinal tract. A lacunar infarct of a few millimeters here can cause pure motor weakness of the opposite side.')
pair('excap', 'exc', 'external capsule', W, WHITE, 'A thin layer of white matter between the putamen and the claustrum.',
     'Bright T2 signal here and in the front of the temporal lobes suggests CADASIL. Putaminal hemorrhage often spreads along this layer.')
pair('xtcap', 'xtc', 'extreme capsule', W, WHITE, 'A thin layer of white matter between the claustrum and the insula.',
     'It is a landmark: medial to it lie the claustrum and the external capsule, lateral to it the insular cortex.')
add('forn', 'fornix', 'Fornix', W, WHITE, 'The main output of the hippocampus. It arches below the corpus callosum and runs down in front of the foramen of Monro toward the mammillary bodies. The label covers the body and columns; the crura are not separated from the callosum.',
    'An infarct of the front columns causes sudden loss of memory. It is small on one side in long-standing mesial temporal sclerosis.')
add('septum', 'sept', 'Septum pellucidum', W, 'T1: a thin gray line. T2: a dark line in bright fluid', 'The thin midline wall between the frontal horns.',
    'Midline shift is measured here at the level of the foramen of Monro. A fluid space between its two leaves (cavum) is a normal variant.')
add('acom_wm', 'ac', 'Anterior commissure', W, WHITE, 'A small bundle that crosses the midline in front of the columns of the fornix. It marks one end of the AC–PC line, the line used to tilt these axial images.',
    'The AC–PC line is the reference for stereotactic targets.')
add('pcom_wm', 'pc', 'Posterior commissure', W, WHITE, 'A small bundle at the back of the third ventricle, just above the opening of the aqueduct and below the pineal gland. Its label is approximate.',
    'Pressure here, for example from a pineal mass, causes loss of upward gaze.')

# ---- pituitary and visual pathway
add('pit', 'pit', 'Pituitary gland', P, 'T1: bright in this person. T2: gray, partly lost next to the sphenoid sinus', 'Lies in the sella between the cavernous parts of the internal carotid arteries. The front and back lobes are not separated here.',
    'A microadenoma is smaller than 10 mm and usually enhances later than the normal gland. In this person fluid fills the upper part of the sella and the gland is flat. This is usually a chance finding, but it can also go with raised intracranial pressure.')
add('stalk', 'stalk', 'Pituitary stalk', P, 'T1: gray in dark fluid. T2: a gray line in bright fluid', 'Runs from the floor of the third ventricle down to the pituitary gland, behind the optic chiasm.',
    'A thick stalk suggests lymphocytic hypophysitis, histiocytosis, sarcoidosis or metastasis. An adenoma can push it to the opposite side.')
add('chiasm', 'chiasm', 'Optic chiasm', P, 'T1 and T2: gray, surrounded by fluid', 'Lies above the sella in front of the pituitary stalk. Fibers from the nasal half of each retina cross here. The label includes the short ends of the optic nerves next to it.',
    'Pressure from below by a pituitary mass causes loss of the outer visual fields on both sides.')
pair('otr', 'tract', 'optic tract', P, WHITE, 'Runs from the chiasm around the cerebral peduncle to the lateral geniculate body.',
     'A lesion here causes loss of the opposite half of the visual field in both eyes.')

# ---- brainstem and cerebellum
add('mid', 'mid', 'Midbrain', F, 'T1: bright, similar to white matter. T2: gray', 'The label covers the tegmentum and the colliculi. The cerebral peduncles, substantia nigra and red nuclei have their own labels. A groove in front marks the start of the pons. Inside the brainstem no border can be seen, so no line is drawn.',
    'In uncal herniation it is compressed and rotated. Atrophy with a concave upper border suggests progressive supranuclear palsy.')
pair('ped', 'crus', 'cerebral peduncle', F, WHITE, 'The front part of the midbrain, in front of the substantia nigra. It carries the corticospinal tract from the internal capsule to the pons.',
     'A small peduncle on one side with a bright T2 streak suggests degeneration of the corticospinal tract after an old infarct.')
pair('sn', 'sn', 'substantia nigra', F, IRON, 'A dark band between the cerebral peduncle and the tegmentum. T2* shows it best.',
     'In most healthy brains a small bright spot (nigrosome 1) can be seen in its back part on SWI at high field. Loss of this spot supports Parkinson disease, but it is also missing in some healthy people.')
pair('rn', 'rn', 'red nucleus', F, IRON, 'A round nucleus in the upper midbrain, behind the substantia nigra and beside the midline.',
     'A small infarct here can cause a third nerve palsy on the same side with tremor or ataxia on the other side.')
add('pons', 'pons', 'Pons', F, 'T1: bright, similar to white matter. T2: gray', 'The bulging middle part of the brainstem, behind the prepontine cistern. Grooves mark its upper and lower borders in front. Inside the brainstem no border can be seen, so no line is drawn.',
    'Central bright T2 signal that spares the edges suggests osmotic demyelination. Infarcts often reach the front surface and stop at the midline.')
add('med', 'med', 'Medulla oblongata and upper spinal cord', F, 'T1: bright, similar to white matter. T2: gray', 'The lowest part of the brainstem. It becomes the spinal cord at the foramen magnum; no visible line marks the border, so they share one label.',
    'An infarct of its back and side part (Wallenberg syndrome) is small and easily missed; check diffusion images and the vertebral artery.')
add('cbwm', 'cbwm', 'Cerebellar white matter and middle cerebellar peduncles', F, WHITE, 'The deep white matter of the cerebellum. The middle cerebellar peduncles join it to the pons without a visible border.',
    'Bright T2 signal of both middle peduncles is seen in multiple system atrophy and fragile X-associated tremor/ataxia syndrome, but also in demyelination, toxic injury and degeneration after a pontine infarct.')
pair('dent', 'dn', 'dentate nucleus', F, IRON, 'The largest nucleus of the cerebellum, a folded band in the white matter beside the fourth ventricle. The label was drawn from the susceptibility map, and it includes the white matter between the folds.',
     'High T1 signal here can follow repeated doses of linear gadolinium contrast agents. Symmetric bright T2 signal suggests metronidazole toxicity.')
CB = {'cb14': ('lobules I–IV', 'The uppermost and front part of the cerebellum, next to the midbrain and the upper fourth ventricle.', 'Supplied by the superior cerebellar artery. Atrophy of the upper vermis is typical of chronic alcohol use.'),
      'cb5': ('lobule V', 'Lies just in front of the primary fissure, the deepest fissure of the upper surface.', 'Together with lobules I–IV it forms the anterior lobe, which controls gait and limb movement.'),
      'cb6': ('lobule VI', 'Lies behind the primary fissure on the upper surface. The label includes its part in the vermis.', 'The primary fissure in front of it is easiest to find on the midline sagittal image.')}
for k, (name, tip, path) in CB.items():
    add(k, k, f'Cerebellum, {name} (both sides)', F, FOLIA, tip + ' Right and left are continuous across the midline and share one label.', path)
CBP = {'cr1': ('crus I', 'The large upper back part of the hemisphere, above the horizontal fissure.', 'It takes part in language and thinking rather than movement, so an infarct here may cause little ataxia.'),
       'cr2': ('crus II', 'Lies just below the horizontal fissure, the deepest fissure at the back edge of the hemisphere.', 'Supplied mostly by the posterior inferior cerebellar artery.'),
       'cb7b': ('lobule VIIB', 'A thin lobule on the lower surface, between crus II and lobule VIII.', 'Its borders vary between people; the label is a model result that was fitted to the visible fissures.'),
       'cb8a': ('lobule VIIIA', 'On the lower surface behind the tonsil.', 'It holds a second map of the body, but infarcts limited to the lower lobules usually cause little ataxia; the anterior lobe and lobule VI matter more.'),
       'cb8b': ('lobule VIIIB', 'On the lower surface, just beside the tonsil.', 'Usually supplied by the posterior inferior cerebellar artery.'),
       'cb9': ('tonsil (lobule IX)', 'The rounded lower medial part of the cerebellum, behind the medulla and above the foramen magnum.', 'Check its lower tip on sagittal images. In Chiari I malformation it lies more than about 5 mm below the foramen magnum.'),
       'cb10': ('flocculus (lobule X)', 'A small lobule next to the middle cerebellar peduncle that faces the cerebellopontine angle.', 'It can look like a mass in the cerebellopontine angle, but it follows the signal of the cerebellum on every sequence.')}
for k, (name, tip, path) in CBP.items():
    pair(k, k, f'cerebellar {name}', F, FOLIA, tip, path)
add('verm7', 'verm7', 'Vermis, lobule VII', F, FOLIA, 'The small midline part between lobules VI and VIII.', 'It helps to control eye movements.')
add('verm8', 'verm8', 'Vermis, lobule VIII (pyramid)', F, FOLIA, 'The midline part between the two sides of lobule VIII.', 'Medulloblastoma in children often arises in the vermis.')
add('verm9', 'verm9', 'Vermis, lobule IX (uvula)', F, FOLIA, 'The midline part between the tonsils.', 'It forms part of the wall of the lower fourth ventricle.')
add('verm10', 'verm10', 'Vermis, lobule X (nodulus)', F, FOLIA, 'The tip of the vermis that points into the fourth ventricle.', 'A small infarct here causes vertigo that looks like an inner ear problem.')

# ---- cortex
CORTEX = {
 'sfg': ('sfg', 'superior frontal gyrus', 'Runs along the upper and medial edge of the frontal lobe. Its back part on the medial surface contains the supplementary motor area.', 'Supplied mainly by the anterior cerebral artery on its medial side. Check it for parasagittal meningioma.'),
 'mfg': ('mfg', 'middle frontal gyrus', 'Lies between the superior and inferior frontal sulci.', 'The border between the anterior and middle cerebral artery territories lies near the superior frontal sulcus, so watershed infarcts often involve this gyrus.'),
 'ifgo': ('ifg_op', 'inferior frontal gyrus, opercular part', 'Just in front of the precentral gyrus, above the sylvian fissure. In the dominant hemisphere it is part of the Broca area.', 'An infarct here in the dominant hemisphere causes non-fluent aphasia.'),
 'ifgt': ('ifg_tri', 'inferior frontal gyrus, triangular part', 'The middle, wedge-shaped part of the inferior frontal gyrus. In the dominant hemisphere it forms the Broca area together with the opercular part.', 'It is supplied by the superior division of the middle cerebral artery.'),
 'ifgr': ('ifg_orb', 'inferior frontal gyrus, orbital part', 'The lowest and most anterior part of the inferior frontal gyrus.', 'Contusions of the lower frontal lobe often involve this area.'),
 'orbg': ('orbital', 'orbital gyri', 'The gyri that rest on the orbital roof, lateral to the gyrus rectus. The label reaches up to the front edge of the lobe.', 'A typical site of contusion after a fall on the back of the head. Air in the sinus distorts the images here.'),
 'rectus': ('rectus', 'gyrus rectus', 'The most medial gyrus on the lower surface of the frontal lobe. The olfactory sulcus separates it from the orbital gyri.', 'The olfactory bulb and tract lie below it. Look for a small bulb in loss of smell.'),
 'subcall': ('subcallosal', 'subcallosal gyrus', 'Lies below the rostrum of the corpus callosum. Its border to the basal forebrain is approximate.', 'A hematoma here suggests a ruptured aneurysm of the anterior communicating artery.'),
 'cing': ('cingulate', 'cingulate gyrus', 'Curves around the corpus callosum on the medial surface, from below the genu to behind the splenium. Its front, middle and back parts have no visible border.', 'In subfalcine herniation it moves under the free edge of the falx. Early loss of volume of its back part supports Alzheimer disease.'),
 'precentral': ('precentral', 'precentral gyrus', 'The primary motor cortex, just in front of the central sulcus. On high axial slices, look for the hand knob, a bulge shaped like an inverted omega.', 'A small infarct of the hand knob can cause isolated hand weakness that looks like a nerve palsy.'),
 'postcentral': ('postcentral', 'postcentral gyrus', 'The primary sensory cortex, just behind the central sulcus. Its cortex is thinner than that of the precentral gyrus.', 'To find the central sulcus, follow the superior frontal sulcus back to the precentral sulcus; the next sulcus behind is the central sulcus.'),
 'subcentral': ('subcentral', 'subcentral gyrus', 'Joins the lower ends of the precentral and postcentral gyri, above the sylvian fissure.', 'It controls the face, tongue and throat. Damage on both sides causes loss of voluntary movement of these muscles.'),
 'paracentral': ('paracentral', 'paracentral lobule', 'The medial end of the precentral and postcentral gyri. It controls movement and sensation of the opposite leg.', 'An infarct of the anterior cerebral artery here causes weakness mainly of the leg.'),
 'spl': ('spl', 'superior parietal lobule', 'The upper part of the parietal lobe behind the postcentral sulcus, above the intraparietal sulcus.', 'It lies at the border of three arterial territories. Look for watershed infarcts here after severe low blood pressure.'),
 'smg': ('supramarginal', 'supramarginal gyrus', 'Curves around the back end of the sylvian fissure.', 'An infarct here in the dominant hemisphere can cause aphasia with poor repetition.'),
 'ang': ('angular', 'angular gyrus', 'Curves around the end of the superior temporal sulcus.', 'A lesion here in the dominant hemisphere can cause Gerstmann syndrome: trouble with writing, calculation, naming the fingers, and telling right from left.'),
 'precuneus': ('precuneus', 'precuneus', 'The medial surface of the parietal lobe, between the paracentral lobule and the parieto-occipital sulcus.', 'Early loss of volume here is seen in Alzheimer disease, above all in younger patients.'),
 'cuneus': ('cuneus', 'cuneus', 'The wedge of medial occipital cortex between the parieto-occipital and calcarine sulci. Its lower edge belongs to the primary visual cortex.', 'A lesion here causes loss of the lower quadrant of the opposite visual field.'),
 'lingual': ('lingual', 'lingual gyrus', 'The medial occipital gyrus below the calcarine sulcus, above the tentorium.', 'A lesion here causes loss of the upper quadrant of the opposite visual field.'),
 'occs': ('occ_sup', 'superior occipital gyrus', 'The upper gyrus on the lateral surface of the occipital lobe.', 'Occipital sulci vary between people, so borders between the lateral occipital gyri are less certain than those of other gyri.'),
 'occm': ('occ_mid', 'middle occipital gyrus', 'The middle of the lateral surface of the occipital lobe.', 'Symmetric swelling of the white matter below it suggests posterior reversible encephalopathy syndrome.'),
 'occi': ('occ_inf', 'inferior occipital gyrus', 'The lowest gyrus on the lateral surface of the occipital lobe, next to the transverse sinus.', 'An infarct or hemorrhage here that does not follow an arterial territory suggests venous sinus thrombosis.'),
 'fusi': ('fusiform', 'fusiform gyrus', 'On the lower surface of the temporal and occipital lobes.', 'Damage on both sides, or on the right alone, can cause inability to recognize faces.'),
 'phg': ('parahip', 'parahippocampal gyrus', 'The most medial gyrus of the temporal lobe, below the hippocampus. The label includes the uncus and entorhinal cortex.', 'The uncus can herniate over the tentorial edge and press on the third nerve. Atrophy here is an early finding in Alzheimer disease.'),
 'itg': ('itg', 'inferior temporal gyrus', 'Forms the lower lateral edge of the temporal lobe. Signal on T2 is low here at 7 T.', 'Contusions here come from the rough floor of the middle cranial fossa.'),
 'mtg': ('mtg', 'middle temporal gyrus', 'Lies between the superior and inferior temporal sulci.', 'It takes part in language. Atrophy of the front of the left temporal lobe suggests semantic dementia.'),
 'stg': ('stg', 'superior temporal gyrus', 'The highest gyrus on the lateral surface of the temporal lobe, just below the sylvian fissure. The label includes its upper surface except the Heschl gyrus.', 'The back part in the dominant hemisphere belongs to the Wernicke area. An infarct there causes fluent aphasia without weakness.'),
 'heschl': ('heschl', 'transverse temporal gyrus (Heschl)', 'A short gyrus on the upper surface of the temporal lobe, hidden in the sylvian fissure. It holds the primary auditory cortex.', 'The coronal and sagittal planes show it best.'),
 'inss': ('insula_short', 'insula, short gyri', 'The front part of the insula, in front of its central sulcus.', 'Loss of the gray insular ribbon is one of the earliest signs of middle cerebral artery infarction.'),
 'insl': ('insula_long', 'insula, long gyri', 'The back part of the insula, behind its central sulcus.', 'Bright T2 signal in the insula that stops at the putamen is typical of herpes encephalitis.')}
for k, (mask, name, tip, path) in CORTEX.items():
    pair(k, 'g_' + mask, name, C, GRAY, tip, path)

# ---- sulci
SULCI = {
 'sylv': ('sylvian', 'sylvian fissure', 'Separates the frontal and parietal lobes from the temporal lobe. The insula lies in its depth, with branches of the middle cerebral artery.', 'Compare both sides. Effacement on one side suggests swelling or mass effect.'),
 'csulc': ('central', 'central sulcus', 'Separates the precentral gyrus (motor) from the postcentral gyrus (sensory).', 'Use it to state exactly where a cortical lesion lies, and before surgery near the motor cortex.'),
 'precs': ('precentral_s', 'precentral sulcus', 'Lies in front of the precentral gyrus. The superior frontal sulcus meets it at about a right angle.', 'It is the first step to find the central sulcus, which is the next sulcus behind it.'),
 'postcs': ('postcentral_s', 'postcentral sulcus', 'Lies behind the postcentral gyrus and meets the intraparietal sulcus.', 'It is often split in two at its upper end around the marginal part of the cingulate sulcus.'),
 'sfs': ('sup_frontal_s', 'superior frontal sulcus', 'Separates the superior and middle frontal gyri.', 'Follow it back to the precentral sulcus on high axial slices. Watershed infarcts often lie along it.'),
 'mfs': ('mid_frontal_s', 'middle frontal sulcus', 'A shallow and variable sulcus inside the middle frontal gyrus.', 'It is often broken into short parts, and its shape differs from side to side.'),
 'ifs': ('inf_frontal_s', 'inferior frontal sulcus', 'Separates the middle and inferior frontal gyri.', 'It marks the upper border of the Broca area in the dominant hemisphere.'),
 'ips': ('intraparietal_s', 'intraparietal sulcus', 'Separates the superior from the inferior parietal lobule.', 'Watershed infarcts of the parietal lobe often lie along it.'),
 'sts': ('sts', 'superior temporal sulcus', 'Separates the superior and middle temporal gyri and ends in the angular gyrus.', 'Widening here is an early sign of temporal lobe atrophy.'),
 'pos': ('parocc_s', 'parieto-occipital sulcus', 'Separates the precuneus from the cuneus. The sagittal plane shows it best.', 'A wide sulcus here with small parietal and occipital gyri suggests posterior cortical atrophy.'),
 'calcs': ('calcarine_s', 'calcarine sulcus', 'Separates the cuneus from the lingual gyrus. The primary visual cortex lines it.', 'An infarct of the posterior cerebral artery along it causes loss of the opposite half of the visual field.'),
 'margs': ('marginal_s', 'marginal part of the cingulate sulcus', 'Turns up to the edge of the hemisphere just behind the paracentral lobule.', 'On high axial slices the pair looks like a bracket. The central sulcus reaches the midline just in front of it.'),
 'pcals': ('pericallosal_s', 'pericallosal sulcus', 'The cleft between the corpus callosum and the cingulate gyrus. The pericallosal arteries run in it.', 'A lipoma of the corpus callosum lies here: bright on T1 without fat suppression.'),
 'olfs': ('olfactory_s', 'olfactory sulcus', 'Separates the gyrus rectus from the orbital gyri. The olfactory tract runs below it.', 'A shallow sulcus with a small bulb suggests loss of smell from birth (Kallmann syndrome).'),
 'orbs': ('orbital_s', 'orbital sulci', 'The grooves between the orbital gyri, often in the shape of the letter H.', 'They fill with blood after contusion of the lower frontal lobe.')}
for k, (mask, name, tip, path) in SULCI.items():
    pair(k, mask, name, S, FLUID, tip + ' The label shows only the fluid between the gyri that is wide enough to be seen at 0.5 mm.', path)

# ---- arteries
pair('ica', 'ica', 'internal carotid artery', A, ARTERY, 'The label covers the visible part from the skull base through the cavernous sinus to its division above the clinoid processes.',
     'Aneurysms often arise at the origins of the ophthalmic and posterior communicating arteries. A missing flow void on T2 suggests occlusion or very slow flow.')
pair('mca', 'm1', 'middle cerebral artery, M1', A, ARTERY, 'Runs sideways from the end of the carotid artery to the sylvian fissure. The lenticulostriate arteries leave its upper side.',
     'A dark, wide segment on T2* (susceptibility vessel sign) suggests a clot, but the sign is often missing in the first hours. The first division is a frequent site of aneurysm.')
pair('m2', 'mca', 'middle cerebral artery branches', A, ARTERY, 'The branches over the insula, in the sylvian fissure and on the lateral surface. The label follows them as far as they stay clearly visible.',
     'Bright vessels on FLAIR in the sulci suggest slow flow beyond a narrow or blocked artery.')
pair('a1', 'a1', 'anterior cerebral artery, A1', A, ARTERY, 'Runs medially above the optic chiasm to the anterior communicating artery.', 'One side is often thin or absent, a normal variant that can matter before treatment of an aneurysm.')
add('acoma', 'acom', 'Anterior communicating artery', A, ARTERY, 'The short link between the two anterior cerebral arteries. The label marks the place where they meet.', 'One of the most common sites of intracranial aneurysm.')
add('aca', 'aca', 'Anterior cerebral arteries, A2 and beyond', A, ARTERY, 'Both arteries run side by side in the interhemispheric fissure around the corpus callosum. They touch in many places and share one label.', 'An infarct in this territory causes weakness mainly of the leg.')
pair('pcom', 'pcom', 'posterior communicating artery', A, ARTERY, 'Joins the internal carotid artery to the posterior cerebral artery. Its size varies widely.', 'An aneurysm at its origin can press on the third nerve and cause a painful palsy with a wide pupil.')
pair('p1', 'p1', 'posterior cerebral artery, P1', A, ARTERY, 'The first part, from the tip of the basilar artery to the posterior communicating artery.', 'Small branches from here supply the thalamus and midbrain. In the fetal type P1 is thin and the carotid artery feeds the posterior cerebral artery.')
pair('pca', 'pca', 'posterior cerebral artery, P2 and beyond', A, ARTERY, 'Runs around the midbrain to the medial surface of the temporal and occipital lobes. Thin veins next to it may be included in places.', 'An infarct of its territory causes loss of the opposite half of the visual field.')
pair('sca', 'sca', 'superior cerebellar artery', A, ARTERY, 'Leaves the basilar artery just below its tip and runs around the upper pons, below the third nerve and the tentorium. Only its first part is labeled.', 'It is the vessel that most often touches the trigeminal nerve root in trigeminal neuralgia.')
add('bas', 'ba', 'Basilar artery', A, ARTERY, 'Formed by the two vertebral arteries at the lower edge of the pons and runs up in front of it. In this person it curves to one side.', 'Occlusion is an emergency. On T2 a missing flow void in front of the pons is a warning sign.')
pair('va', 'va', 'vertebral artery, intracranial part', A, ARTERY, 'Enters the skull through the foramen magnum and joins the other side to form the basilar artery. One side is often larger. On the left the label includes the start of the posterior inferior cerebellar artery.', 'Dissection shows as a crescent of high T1 signal in the wall on fat-suppressed images.')
add('pica_right', 'pica_r', 'Right posterior inferior cerebellar artery', A, ARTERY, 'A branch of the vertebral artery that loops around the medulla to the lower cerebellum. Only a short part is clear enough to label.', 'Its occlusion, or that of the vertebral artery, causes the lateral medullary syndrome.')

# ---- veins
add('sss', 'sss', 'Superior sagittal sinus', N, VEIN, 'Runs in the upper edge of the falx from front to back. On coronal slices it is a triangle under the skull.', 'Thrombosis: the flow void is lost and T1 may be bright. After contrast the clot stays dark inside an enhancing wall (empty delta sign).')
add('strs', 'straight', 'Straight sinus', N, VEIN, 'Runs in the line where the falx meets the tentorium and drains the great cerebral vein.', 'Its thrombosis can cause swelling of both thalami.')
pair('trs', 'trans', 'transverse sinus', N, VEIN, 'Runs in the outer edge of the tentorium toward the sigmoid sinus. The label is approximate where slow flow blurs its edge.', 'One side is often smaller or absent. Round filling defects that follow fluid are usually normal arachnoid granulations.')
pair('sig', 'sig', 'sigmoid sinus', N, VEIN, 'Curves down behind the mastoid to the jugular bulb. The label is approximate at its outer wall.', 'It can clot next to an infected mastoid.')
add('icv', 'icv', 'Internal cerebral veins', N, DEEPVEIN, 'Two veins that run back above the third ventricle to the great cerebral vein. The label includes the ends of the thalamostriate veins near the foramen of Monro.', 'They mark the midline. Thrombosis causes edema or hemorrhage in both thalami.')
add('galen', 'galen', 'Great cerebral vein (Galen)', N, DEEPVEIN, 'A short midline vein that curves around the splenium into the straight sinus.', 'It is very wide in the vein of Galen malformation of newborns.')
pair('bvr', 'basalv', 'basal vein (Rosenthal)', N, DEEPVEIN, 'Runs around the midbrain to the great cerebral vein. Only its back part is labeled.', 'It lies beside the posterior cerebral artery; T2* helps to tell them apart: the vein is dark and the artery bright.')

# ---- dura
add('falx', 'falx', 'Falx cerebri', M, DURA, 'The fold of dura between the hemispheres. The label shows the parts that can be seen as a separate line.', 'Meningioma often starts here. A thin layer of subdural blood can lie along it.')
add('tent', 'tent', 'Tentorium cerebelli', M, DURA, 'The tent of dura between the occipital lobes and the cerebellum. The label shows the parts that can be seen as a separate layer.', 'It divides lesions above and below: this changes the list of likely causes and the approach for surgery.')
