"""Names and teaching notes for the head atlas. Structures are listed by system; k is the key used in the label map."""
SYSTEMS = {'Ventricles & cisterns': '#4fd8d0', 'Cerebral cortex (gray matter)': '#9ad48f', 'Deep gray matter': '#ff9d7a', 'White matter': '#f3e3bd', 'Brainstem & cerebellum': '#c49bff',
           'Vessels': '#ff6b78', 'Orbits & sella': '#c49bff', 'Ear': '#ffc46b', 'Skull base canals': '#ffc46b', 'Muscles & glands': '#d9a38f',
           'Skull': '#c5ccd6', 'Air spaces': '#c5ccd6'}
STRUCTURES = []


def add(k, en, sys, hu, tip, path):
    STRUCTURES.append(dict(k=k, en=en, sys=sys, hu=hu, tip=tip, path=path))


def pair(k, en, sys, hu, tip, path):
    for side, name in (('right', 'Right'), ('left', 'Left')):
        add(f'{k}_{side}', f'{name} {en}', sys, hu, tip.replace('{side}', side), path)


CS, C, D, W, F, V, O, E, H, M, S, A = SYSTEMS
CSF = 'About 0–15 HU'
GRAY = 'Gray matter, about 30–40 HU'
WHITE = 'White matter, about 25–35 HU, slightly lower than gray matter'
MIXED = 'Cortex about 30–40 HU, white matter about 25–35 HU'
BLOOD = 'Flowing blood about 30–70 HU, higher with a high hematocrit'
BONE = 'Above about 300 HU, dense cortex above 1000 HU; use the bone window'
MUSCLE = 'About 40–65 HU'
CANAL = 'Soft tissue inside bone; use the bone window'
ON_MRI = 'Not separable from its surroundings on CT; the label was placed on the contrast-enhanced MRI of the same person'
BY_RULE = 'Not visible on CT or on this MRI; the label shows the expected position only'
FACIAL = 'Soft tissue in a canal about 1 mm wide; use the bone window'
INNER = 'Fluid inside very dense bone; use the bone window'
AIR = 'About −1000 HU; use the bone window'

pair('lvf', 'lateral ventricle, frontal horn', CS, CSF, 'In front of the foramen of Monro. The head of the caudate nucleus indents its lateral wall, the septum pellucidum forms its medial wall and the genu of the corpus callosum lies in front.',
     'An Evans index (greatest width of both frontal horns divided by the greatest inner width of the skull) above 0.3 suggests enlarged ventricles. Loss of the caudate bulge suggests caudate atrophy.')
pair('lvb', 'lateral ventricle, body', CS, CSF, 'Runs from the foramen of Monro back to the atrium, under the body of the corpus callosum. The caudate body and thalamus lie below and lateral to it.',
     'Compare the two sides: slight asymmetry is common, but a shift of the septum pellucidum from the midline suggests mass effect.')
pair('lva', 'lateral ventricle, atrium', CS, CSF, 'The triangular meeting point of the body, occipital horn and temporal horn. It holds the largest part of the choroid plexus (glomus).',
     'Calcification of the choroid plexus here is usually physiological. When the patient lies supine, small amounts of ventricular blood settle in the atria and occipital horns.')
pair('lvo', 'lateral ventricle, occipital horn', CS, CSF, 'Extends back from the atrium into the occipital lobe. Its size varies greatly and it is often asymmetric.',
     'Look for a blood–CSF level: this is the lowest part of the ventricles when the patient lies supine, and may be the only sign of intraventricular hemorrhage.')
pair('lvt', 'lateral ventricle, temporal horn', CS, CSF, 'Curves forward into the temporal lobe, with the hippocampus in its floor. In young adults it is normally a thin slit.',
     'Early widening of the temporal horns, while the sulci stay small, is a sensitive sign of acute hydrocephalus.')
add('v3', 'Third ventricle', CS, CSF, 'A narrow midline slit between the two thalami. It connects with the lateral ventricles through the foramina of Monro and with the fourth ventricle through the aqueduct.',
    'Check that it lies in the midline. A colloid cyst sits at its roof near the foramen of Monro, is often hyperdense and can cause sudden hydrocephalus.')
add('v4', 'Fourth ventricle', CS, CSF, 'Lies behind the pons and upper medulla and in front of the cerebellum. On axial slices it is shaped like a horseshoe or a small tent.',
    'It should be in the midline and symmetric. Displacement or effacement may be the only clear sign of a posterior fossa mass, infarct or hemorrhage.')
pair('sylv', 'sylvian fissure', CS, CSF, 'Separates the frontal and parietal lobes from the temporal lobe. The insula lies in its depth, and it contains the branches of the middle cerebral artery.',
     'Compare both sides. Unilateral effacement suggests swelling or mass effect; hyperdense CSF suggests subarachnoid hemorrhage, typically from a middle cerebral artery aneurysm.')
add('csupra', 'Suprasellar cistern', CS, CSF, 'The star-shaped space above the sella. It contains the optic chiasm, the pituitary stalk and parts of the circle of Willis.',
    'Hyperdense blood here is the classic sign of aneurysmal subarachnoid hemorrhage. Effacement suggests raised pressure; the uncus moves into it in uncal herniation.')
add('cinter', 'Interpeduncular cistern', CS, CSF, 'The small space between the cerebral peduncles. It contains the tip of the basilar artery and the oculomotor nerves.',
    'A small amount of subarachnoid blood may be visible only here, so check it on every scan for headache or trauma.')
pair('camb', 'ambient cistern', CS, CSF, 'CSF beside the midbrain, between it and the medial temporal lobe. It contains the posterior cerebral and superior cerebellar arteries, the basal vein and the trochlear nerve.',
     'Compare both sides. Compression on one side is a sign of uncal herniation; loss on both sides indicates raised intracranial pressure.')
add('cquad', 'Quadrigeminal cistern', CS, CSF, 'CSF behind the quadrigeminal plate, shaped like a smile on axial slices. The vein of Galen lies in its upper part and the pineal gland at its upper front edge.',
    'The smile should be symmetric. Its loss is an important sign of transtentorial herniation, and it may hold a thin layer of subarachnoid blood.')
add('csupcb', 'Superior cerebellar cistern', CS, CSF, 'CSF between the upper surface of the cerebellum and the tentorium. It continues forward into the quadrigeminal cistern.',
    'It is wide when the upper vermis is atrophic. In upward transtentorial herniation it is effaced together with the quadrigeminal cistern.')
add('cprep', 'Prepontine cistern', CS, CSF, 'CSF between the clivus and the pons. It contains the basilar artery and the abducens nerves.',
    'Blood limited to this cistern and the cisterns around the midbrain suggests perimesencephalic hemorrhage, but an aneurysm still has to be excluded with angiography.')
pair('cpa', 'cerebellopontine angle cistern', CS, CSF, 'CSF between the pons, the cerebellum and the petrous bone. The facial and vestibulocochlear nerves cross it to reach the internal auditory canal.',
     'Vestibular schwannoma, meningioma and epidermoid cyst are the typical masses here. Bone artifact hides small ones on CT, so MRI is needed.')
add('cpmed', 'Premedullary cistern', CS, CSF, 'CSF in front of and beside the medulla. It contains the vertebral arteries and the lower cranial nerves.',
    'Look for blood here at the foramen magnum. An aneurysm of the posterior inferior cerebellar artery can bleed mainly into this space.')
add('ihf', 'Interhemispheric fissure', CS, CSF, 'The midline cleft between the hemispheres. It contains the falx and the anterior cerebral arteries.',
    'Blood in its front part suggests rupture of an anterior communicating artery aneurysm. A dense layer along one side of the falx suggests a subdural hematoma.')
pair('csulc', 'central sulcus', CS, CSF, 'Separates the precentral gyrus (motor) from the postcentral gyrus (sensory). On high axial slices it curves around the hand knob and usually does not reach the midline surface as a long cleft.',
     'Use it to state exactly where a cortical lesion lies. Blood in a single sulcus near the vertex may come from trauma, cortical vein thrombosis or amyloid angiopathy.')
pair('sulci', 'cortical sulci', CS, CSF, 'CSF over the surface of the hemisphere and between the gyri. Its width depends on age. The label shows only the spaces that are wide enough to be seen at 0.5 mm.',
     'Compare both sides: effaced sulci on one side suggest swelling or an isodense subdural hematoma. In this person the left posterior parietal sulcus is wide, which is a normal variant.')
add('cmagna', 'Cisterna magna', CS, CSF, 'Lies behind the medulla and below the cerebellum, just above the foramen magnum. Its size varies widely.',
    'A large cisterna magna is a common normal variant. It differs from an arachnoid cyst in that it does not compress the cerebellum. If it is effaced, look for tonsillar herniation.')

pair('caud', 'caudate nucleus', D, GRAY, 'C-shaped nucleus along the lateral ventricle. Its head bulges into the lateral wall of the frontal horn, medial to the anterior limb of the internal capsule.',
     'Loss of its outline can be an early sign of infarction. Atrophy of the caudate head widens the frontal horns, as in Huntington disease.')
pair('put', 'putamen', D, GRAY, 'The lateral part of the lentiform nucleus, between the external capsule and the globus pallidus. It is supplied mainly by the lenticulostriate branches of the middle cerebral artery.',
     'The putamen and the thalamus are the most common sites of hypertensive hemorrhage. A blurred lentiform nucleus is an early sign of middle cerebral artery infarction; use a narrow window.')
pair('pall', 'globus pallidus', D, GRAY, 'The medial part of the lentiform nucleus, between the putamen and the posterior limb of the internal capsule.',
     'Fine symmetric calcification is common with age. Symmetric low density suggests a hypoxic or toxic injury such as carbon monoxide poisoning.')
pair('thal', 'thalamus', D, GRAY, 'Oval gray matter beside the third ventricle, medial to the posterior limb of the internal capsule.',
     'A common site of hypertensive hemorrhage, which often breaks into the third ventricle. Low density in both thalami suggests top-of-basilar occlusion or deep venous thrombosis.')
pair('accu', 'nucleus accumbens', D, GRAY, 'Gray matter below the frontal horn, where the caudate head and the putamen join. Its border is not visible on CT; the label comes from the MRI of the same person.',
     'It lies in the territory of the recurrent artery of Heubner. A small low-density area here with an involved caudate head suggests an infarct of that artery.')
pair('vdc', 'subthalamic region', D, MIXED, 'The tissue below the thalamus and above the midbrain. It includes the subthalamic nucleus, the hypothalamus and nearby tracts (called ventral diencephalon in MRI segmentation).',
     'A small hemorrhage or lacunar infarct in the subthalamic nucleus can cause hemiballism on the opposite side. CT does not separate the nuclei.')
pair('icant', 'internal capsule, anterior limb', W, WHITE, 'White matter between the head of the caudate nucleus and the lentiform nucleus.',
     'A dark line here should be compared with the other side. Lacunar infarcts and perivascular spaces are both common in this region.')
pair('icg', 'internal capsule, genu', W, WHITE, 'The bend of the internal capsule, level with the foramen of Monro. It points medially. Corticobulbar fibers pass near it.',
     'A small infarct here can cause facial and tongue weakness or sudden change in behavior, with little weakness of the limbs.')
pair('icpost', 'internal capsule, posterior limb', W, WHITE, 'White matter between the thalamus and the lentiform nucleus. It carries the corticospinal tract.',
     'A lacunar infarct of a few millimeters here can cause pure motor hemiparesis. It is often invisible on early CT.')
pair('excap', 'external and extreme capsules', W, WHITE, 'Two thin layers of white matter between the putamen and the insula. The external capsule lies medial to the claustrum and the extreme capsule lateral to it.',
     'Hypertensive putaminal hemorrhage often spreads along this layer. After such a hemorrhage is absorbed, a slit-like cavity may remain here.')
pair('cso', 'centrum semiovale', W, WHITE, 'The large area of white matter above the level of the lateral ventricles.',
     'Patchy low density here in older people usually reflects small vessel disease. In young adults, think of demyelination and other causes.')
pair('cr', 'corona radiata', W, WHITE, 'White matter beside the body of the lateral ventricle, where fibers fan out from the internal capsule to the cortex. The front and back limits of the label are approximate.',
     'A typical site of lacunar infarcts. Low density around the ventricles may be small vessel disease or, with enlarged ventricles, movement of CSF into the tissue.')
pair('wmf', 'frontal lobe white matter', W, WHITE, 'The white matter of the frontal lobe, with the thin branches that run into each gyrus.',
     'Vasogenic edema spreads through white matter and spares the cortex, forming finger-like dark areas. It should prompt a search for a tumor or abscess.')
pair('wmp', 'parietal lobe white matter', W, WHITE, 'The white matter of the parietal lobe below and beside the centrum semiovale, with the thin branches that run into each gyrus.',
     'Metastases and abscesses are often found at the border of gray and white matter. Edema out of proportion to a small lesion suggests a metastasis.')
pair('wmt', 'temporal lobe white matter', W, WHITE, 'The deep white matter around the temporal horn. It contains part of the optic radiation.',
     'Low density in the temporal lobe on one side, with fever or confusion, suggests herpes encephalitis. A temporal lobe abscess may come from middle ear infection.')
pair('wmo', 'occipital lobe white matter', W, WHITE, 'The deep white matter around the occipital horn. It contains the end of the optic radiation.',
     'Symmetric low density here suggests posterior reversible encephalopathy syndrome, especially with high blood pressure, eclampsia or immunosuppressive drugs.')
add('septum', 'Septum pellucidum and fornix', W, WHITE, 'The thin midline wall between the frontal horns, with the fornix along its lower edge.',
    'Midline shift is measured at the septum pellucidum at the level of the foramen of Monro. A CSF space between its two leaves (cavum septi pellucidi) is a normal variant.')
add('cc', 'Corpus callosum', W, WHITE, 'The large band of white matter that joins the hemispheres, above the lateral ventricles. The genu lies in front of the frontal horns and the splenium behind the third ventricle. The sagittal plane shows its whole length.',
    'A mass that crosses the corpus callosum suggests glioblastoma or lymphoma. Diffuse axonal injury often affects the splenium, but CT is insensitive to it.')
pair('hip', 'hippocampus', D, GRAY, 'Lies in the floor of the temporal horn, in the medial temporal lobe. The coronal plane shows it best.',
     'Atrophy widens the temporal horn and is seen in Alzheimer disease. Bone artifact limits CT here; MRI is needed for hippocampal sclerosis and early encephalitis.')
pair('amy', 'amygdala', D, GRAY, 'Lies in front of the hippocampus and the tip of the temporal horn, under the uncus. Its borders are not visible on CT; the label comes from the MRI of the same person.',
     'The uncus next to it is the first part to herniate over the edge of the tentorium. Low density in the medial temporal lobe suggests herpes encephalitis.')
pair('plex', 'choroid plexus', CS, 'About 30–50 HU; calcified parts above 100 HU', 'Produces CSF. On CT the largest part, the glomus, is seen in the atrium of the lateral ventricle.',
     'Calcification is common and usually physiological; it is less common in children. Do not mistake it for hemorrhage: blood settles in the lowest part of the ventricle.')
add('pineal', 'Pineal gland', D, 'Often calcified, above 100 HU', 'A small midline gland behind the third ventricle and above the quadrigeminal plate.',
    'Calcification is physiological and very common in adults. Its displacement from the midline indicates mass effect. Suspect a pineal tumor if the calcified area is larger than about 1 cm.')
pair('sfg', 'superior frontal gyrus', C, GRAY, 'Runs along the upper and medial edge of the frontal lobe, beside the interhemispheric fissure. Its back part on the medial surface contains the supplementary motor area.',
     'Supplied mainly by the anterior cerebral artery on its medial side. Check it for parasagittal meningioma and for small hemorrhage near the vertex.')
pair('mfg', 'middle frontal gyrus', C, GRAY, 'Lies between the superior and inferior frontal sulci, on the lateral surface of the frontal lobe.',
     'The cortex between the anterior and middle cerebral artery territories lies near the superior frontal sulcus, so watershed infarcts often involve this gyrus.')
pair('ifgo', 'inferior frontal gyrus, opercular part', C, GRAY, 'The part just in front of the precentral gyrus, above the sylvian fissure. In the dominant hemisphere it is part of the Broca area.',
     'A cortical infarct here in the dominant hemisphere causes non-fluent aphasia. It is supplied by the superior division of the middle cerebral artery.')
pair('ifgt', 'inferior frontal gyrus, triangular part', C, GRAY, 'The middle, wedge-shaped part of the inferior frontal gyrus. In the dominant hemisphere it forms the Broca area together with the opercular part.',
     'Compare the gray–white border and the nearby sylvian fissure on both sides when the patient has aphasia.')
pair('ifgr', 'inferior frontal gyrus, orbital part', C, GRAY, 'The lowest and most anterior part of the inferior frontal gyrus, above the lateral orbital roof.',
     'Contusions of the inferior frontal lobe often involve this area. Coronal images separate it from the orbital roof.')
pair('orbg', 'orbital gyri', C, GRAY, 'The gyri that rest on the orbital roof, lateral to the gyrus rectus.',
     'The most common site of frontal contusion. Partial volume with the bone hides small ones on axial slices, so use the coronal plane.')
pair('rectus', 'gyrus rectus and medial orbital gyrus', C, GRAY, 'The most medial gyri on the lower surface of the frontal lobe. The olfactory bulb and tract lie below them.',
     'A hematoma in the gyrus rectus together with subarachnoid blood suggests a ruptured anterior communicating artery aneurysm.')
pair('acg', 'anterior cingulate gyrus', C, GRAY, 'Curves around the genu and the front half of the corpus callosum on the medial surface.',
     'In subfalcine herniation this gyrus moves under the free edge of the falx. The pericallosal artery can be compressed, causing an infarct.')
pair('paracentral', 'paracentral lobule', C, GRAY, 'The medial end of the precentral and postcentral gyri. It controls movement and sensation of the opposite leg.',
     'An infarct of the anterior cerebral artery here causes weakness mainly of the leg. A parasagittal meningioma can cause the same signs slowly.')
pair('spl', 'superior parietal lobule', C, GRAY, 'The upper part of the parietal lobe behind the postcentral gyrus, above the intraparietal sulcus.',
     'It lies at the border of the anterior, middle and posterior cerebral artery territories. Look for watershed infarcts here after severe low blood pressure.')
pair('smg', 'supramarginal gyrus', C, GRAY, 'Curves around the back end of the sylvian fissure. It is the front part of the inferior parietal lobule.',
     'An infarct here in the dominant hemisphere can cause aphasia with poor repetition.')
pair('ang', 'angular gyrus', C, GRAY, 'The back part of the inferior parietal lobule. It curves around the end of the superior temporal sulcus. The label (inferior parietal parcel of the DKT atlas) also includes nearby cortex.',
     'A lesion here in the dominant hemisphere can cause difficulty with reading, writing and calculation (Gerstmann syndrome).')
pair('precuneus', 'precuneus', C, GRAY, 'The medial surface of the parietal lobe, between the paracentral lobule and the parieto-occipital sulcus.',
     'Early loss of volume here is typical of posterior cortical atrophy and some forms of Alzheimer disease.')
pair('pcg', 'posterior cingulate gyrus', C, GRAY, 'The back half of the cingulate gyrus, above and behind the splenium. The label includes the isthmus.',
     'Volume loss here widens the sulci around it and is a feature of Alzheimer disease. The sagittal plane shows it best.')
pair('stg', 'superior temporal gyrus', C, GRAY, 'The highest gyrus on the lateral surface of the temporal lobe, just below the sylvian fissure. Its back part in the dominant hemisphere belongs to the Wernicke area.',
     'An infarct of the inferior division of the middle cerebral artery here in the dominant hemisphere causes fluent aphasia without weakness, so it is easily mistaken for confusion.')
pair('heschl', 'transverse temporal gyrus (Heschl)', C, GRAY, 'A short gyrus on the upper surface of the temporal lobe, hidden in the sylvian fissure. It holds the primary auditory cortex.',
     'The coronal and sagittal planes show it best. It is also a landmark for the back part of the insula.')
pair('mtg', 'middle temporal gyrus', C, GRAY, 'Lies between the superior and inferior temporal sulci on the lateral surface.',
     'Contusions of the lateral temporal lobe are often opposite the side of the blow. Check for a thin subdural hematoma next to it.')
pair('itg', 'inferior temporal gyrus', C, GRAY, 'Forms the lower lateral edge of the temporal lobe, on the floor of the middle cranial fossa.',
     'Partial volume with the petrous bone can look like hemorrhage. Confirm on coronal images.')
pair('fusi', 'fusiform gyrus', C, GRAY, 'On the lower surface of the temporal and occipital lobes, between the inferior temporal gyrus and the parahippocampal or lingual gyrus.',
     'Supplied by the posterior cerebral artery. Damage on both sides, or on the right alone, can cause inability to recognize faces.')
pair('phg', 'parahippocampal gyrus', C, GRAY, 'The most medial gyrus of the temporal lobe, below the hippocampus. The label includes the entorhinal cortex; the uncus is at its front end.',
     'This is the part that herniates over the tentorial edge. Atrophy here is an early finding in Alzheimer disease.')
pair('locc', 'lateral occipital gyri', C, GRAY, 'The gyri on the lateral surface of the occipital lobe.',
     'Next to the transverse sinus and torcular: an infarct or hemorrhage here that crosses arterial territories suggests venous sinus thrombosis.')
pair('cuneus', 'cuneus', C, GRAY, 'The wedge of medial occipital cortex between the parieto-occipital and calcarine sulci. It receives the lower visual field.',
     'A lesion here causes loss of the lower quadrant of the opposite visual field.')
pair('lingual', 'lingual gyrus', C, GRAY, 'The medial occipital gyrus below the calcarine sulcus, above the tentorium. It receives the upper visual field.',
     'A lesion here causes loss of the upper quadrant of the opposite visual field. The sagittal and coronal planes separate it from the cuneus.')
pair('calc', 'pericalcarine cortex', C, GRAY, 'The cortex along the calcarine sulcus. It is the primary visual cortex.',
     'An infarct of the posterior cerebral artery here causes loss of the opposite half of the visual field, often with sparing of the center.')

pair('precentral', 'precentral gyrus', C, GRAY, 'The primary motor cortex, just in front of the central sulcus. On high axial slices, look for the hand knob, a rounded bulge shaped like an inverted omega.',
     'A small cortical infarct of the hand knob can cause isolated hand weakness that looks like a peripheral nerve palsy.')
pair('postcentral', 'postcentral gyrus', C, GRAY, 'The primary sensory cortex, just behind the central sulcus. It is thinner from front to back than the precentral gyrus.',
     'To find the central sulcus, follow the superior frontal sulcus back to the precentral sulcus; the next sulcus behind is the central sulcus.')
pair('insula', 'insula', C, GRAY, 'Cortex in the depth of the sylvian fissure, lateral to the external capsule and putamen. The thin gray stripe is called the insular ribbon.',
     'Loss of the insular ribbon is one of the earliest signs of middle cerebral artery infarction. Compare both sides with a narrow window (width about 40 HU).')

add('mid', 'Midbrain tegmentum', F, 'About 30–40 HU', 'The middle layer of the midbrain, between the cerebral peduncles in front and the aqueduct and colliculi behind. It contains the nuclei of the third and fourth cranial nerves.',
    'In uncal herniation it is compressed and rotated. Small hemorrhages in the midbrain and pons after herniation are called Duret hemorrhages.')
pair('ped', 'cerebral peduncle', F, WHITE, 'The front part of the midbrain. It carries the corticospinal tract from the internal capsule to the pons.',
     'In uncal herniation the opposite peduncle can be pressed against the tentorium, causing weakness on the same side as the mass. A small peduncle on one side suggests an old hemispheric infarct.')
pair('sn', 'substantia nigra', F, BY_RULE, 'A dark band on special MRI sequences, between the cerebral peduncle in front and the midbrain tegmentum behind. The label is an estimate from the shape of the midbrain.',
     'Loss of its dopamine cells causes Parkinson disease. CT does not show this; it is done only to exclude other causes.')
pair('rn', 'red nucleus', F, BY_RULE, 'A round nucleus in the upper midbrain tegmentum, behind the substantia nigra and beside the midline. The label is an estimate from the shape of the midbrain.',
     'A small infarct here can cause a third nerve palsy on the same side with tremor or ataxia on the other side.')
add('tectum', 'Quadrigeminal plate', F, 'About 30–40 HU', 'The back of the midbrain, behind the aqueduct, with the superior and inferior colliculi. It borders the quadrigeminal cistern.',
    'A tectal glioma is small, often isodense, and may show only as hydrocephalus with a normal fourth ventricle. A pineal mass can compress the plate and limit upward gaze.')
pair('colls', 'superior colliculus', F, 'About 30–40 HU', 'The upper of the two rounded bumps on each side of the quadrigeminal plate. It helps to direct the eyes. The dark cistern behind it outlines it.',
     'Pressure on this area, for example from a pineal mass or hydrocephalus, causes loss of upward gaze (Parinaud syndrome).')
pair('colli', 'inferior colliculus', F, 'About 30–40 HU', 'The lower bump on each side of the quadrigeminal plate, a relay of the hearing pathway. The trochlear nerve leaves the brainstem just below it.',
     'A lesion on one side rarely causes deafness, because the hearing pathway crosses at several levels.')
add('aqueduct', 'Cerebral aqueduct', F, CSF, 'The narrow channel through the midbrain that joins the third and fourth ventricles. On CT it is a dark dot of 1–2 mm in front of the quadrigeminal plate.',
    'If the lateral and third ventricles are large and the fourth is normal, suspect obstruction here.')
add('pons', 'Pons, basilar part', F, 'About 30–40 HU', 'The large front part of the pons, behind the prepontine cistern. It carries the corticospinal tracts and the crossing fibers to the middle cerebellar peduncles.',
    'Horizontal dark streaks between the petrous bones are beam hardening, not infarction. The pons is a typical site of hypertensive hemorrhage. A dense basilar artery in front of it suggests thrombosis.')
add('ponst', 'Pontine tegmentum', F, 'About 30–40 HU', 'The thin back part of the pons, in front of the fourth ventricle. It contains the nuclei of the fifth to eighth cranial nerves. CT does not show its front border, so the label border is an estimate.',
    'Infarcts and hemorrhages here cause cranial nerve palsies on one side with weakness on the other. Bone artifact hides many small lesions on CT.')
pair('cn5', 'trigeminal nerve, cisternal part', F, ON_MRI, 'Leaves the side of the mid pons and runs forward over the tip of the petrous bone into Meckel cave.',
     'MRI is needed to look for a vessel that presses on the nerve root in trigeminal neuralgia.')
pair('cn78', 'facial and vestibulocochlear nerves', F, ON_MRI, 'Run together from the lower edge of the pons through the cerebellopontine angle cistern to the internal auditory canal.',
     'Vestibular schwannoma grows from the eighth nerve. On CT it may show only as a wide internal auditory canal.')
add('med', 'Medulla oblongata, central part', F, 'About 30–40 HU', 'The lowest part of the brainstem. It continues as the spinal cord at the foramen magnum.',
    'CT shows it poorly. If the CSF around it is effaced at the foramen magnum, consider tonsillar herniation. Lateral medullary infarction needs MRI.')
pair('pyr', 'pyramid of the medulla', F, 'About 30–40 HU', 'A ridge on the front of the medulla beside the midline. It carries the corticospinal tract, which crosses at its lower end. Only its front surface is visible; the back border is an estimate.',
     'An infarct here weakens the arm and leg of the opposite side and spares the face.')
pair('olive', 'olive', F, 'About 30–40 HU', 'An oval bulge on the side of the upper medulla, lateral to the pyramid. It contains the inferior olivary nucleus. The label border is an estimate.',
     'The hypoglossal nerve leaves the medulla in the groove between pyramid and olive. The ninth and tenth nerves leave behind the olive.')
pair('mcp', 'middle cerebellar peduncle', F, WHITE, 'The thick bundle of white matter between the pons and the cerebellar hemisphere, beside the fourth ventricle.',
     'A typical site of demyelination and of infarcts of the anterior inferior cerebellar artery. Artifact from the petrous bone is strongest here.')
pair('scp', 'superior cerebellar peduncle', F, WHITE, 'A narrow bundle beside the upper fourth ventricle that carries most output of the cerebellum to the midbrain, where it crosses. The ventricle marks its inner side; the outer border is an estimate.',
     'Its thinning on MRI supports progressive supranuclear palsy. CT rarely shows this.')
pair('icp', 'inferior cerebellar peduncle', F, WHITE, 'The bundle at the back and side of the upper medulla that leads to the cerebellum. The label border is an estimate.',
     'It is often involved in an infarct of the lateral medulla (Wallenberg syndrome), which CT usually misses.')
pair('cbl', 'cerebellar hemisphere', F, MIXED, 'Lies below the tentorium, behind the brainstem. Fine folia make its cortex look denser than the cerebral white matter.',
     'Early infarcts are easily missed because of bone artifact. A swollen cerebellar infarct or hemorrhage can block the fourth ventricle and cause hydrocephalus.')
pair('cbant', 'cerebellar anterior lobe', F, MIXED, 'The upper part of the cerebellum in front of the primary fissure (lobules I–V), just below the tentorium.',
     'Supplied by the superior cerebellar artery. Atrophy here and in the upper vermis is typical of chronic alcohol use.')
pair('tonsil', 'cerebellar tonsil', F, MIXED, 'The rounded lower medial part of the cerebellum (lobule IX), behind the medulla and just above the foramen magnum.',
     'Check its lower edge on sagittal images. In raised posterior fossa pressure it moves through the foramen magnum; in Chiari I malformation it lies more than about 5 mm below it.')
pair('floc', 'flocculus', F, MIXED, 'A small lobule beside the pons and medulla, below the middle cerebellar peduncle, facing the cerebellopontine angle.',
     'It can look like a mass in the cerebellopontine angle. It is symmetric and has the same density as the cerebellum.')
pair('cbwm', 'cerebellar white matter', F, WHITE, 'The deep white matter of the cerebellar hemisphere. The dentate nucleus lies in it but is not visible on normal CT unless it is calcified.',
     'Hypertensive cerebellar hemorrhage usually starts near the dentate nucleus. Symmetric calcification of the dentate nuclei may be age related or due to abnormal calcium metabolism.')
add('verm', 'Cerebellar vermis', F, MIXED, 'The midline part of the cerebellum between the hemispheres, behind the fourth ventricle.',
    'In children, a midline mass here is typical of medulloblastoma. Its upper part atrophies with chronic alcohol use.')

pair('icap', 'internal carotid artery, petrous part', V, BLOOD, 'Runs up, then forward and medially through the carotid canal of the petrous bone. In the bone window the canal is easy to follow.',
     'A fracture through the carotid canal needs CT angiography to look for dissection. Do not mistake the canal for a fracture or a mass.')
pair('icac', 'internal carotid artery, cavernous part', V, BLOOD, 'The part beside the sella, inside the cavernous sinus. It runs up and then forward along the side of the sphenoid sinus.',
     'Calcified walls are common with age and can hide or imitate an aneurysm. Aneurysms here press on the nerves to the eye muscles.')
pair('icag', 'internal carotid artery, anterior bend', V, BLOOD, 'The front knee of the carotid siphon. The artery turns up and back here, medial to the anterior clinoid process, and leaves the cavernous sinus.',
     'Calcified plaque is very common at this bend. An aneurysm here can wear away the anterior clinoid process.')
pair('icas', 'internal carotid artery, supraclinoid part', V, BLOOD, 'The last part, above the anterior clinoid process, up to the division into the anterior and middle cerebral arteries. The ophthalmic and posterior communicating arteries start here or just below.',
     'A dense end of the carotid artery suggests thrombus at the division (carotid T occlusion). The origin of the posterior communicating artery is a common site of aneurysm.')
pair('pcom', 'posterior communicating artery', V, ON_MRI, 'Joins the internal carotid artery to the posterior cerebral artery beside the suprasellar cistern. Its size differs greatly between people; in this case it is clearly seen on the left and thin on the right.',
     'An aneurysm at its origin is a classic cause of a painful third nerve palsy with a wide pupil, and of subarachnoid hemorrhage.')
pair('mca', 'middle cerebral artery, M1', V, BLOOD, 'Runs laterally from the end of the internal carotid artery into the sylvian fissure. The label follows the vessel on the contrast-enhanced MRI of the same person.',
     'A dense M1 on one side suggests acute thrombus. Attenuation above 43 HU and a ratio above 1.2 to the other side have been proposed as criteria. A high hematocrit makes both sides dense.')
pair('m2', 'middle cerebral artery branches (M2–M3)', V, BLOOD, 'Branches that run over the insula in the sylvian fissure. On unenhanced CT they are small dots of slightly higher density than the CSF. Small veins may be included.',
     'A single bright dot in the sylvian fissure (the MCA dot sign) suggests thrombus in a branch. Compare with the other side.')
pair('a1', 'anterior cerebral artery, A1', V, BLOOD, 'Runs medially from the end of the internal carotid artery, above the optic nerve, to the anterior communicating artery. In this person the right side is thinner than the left, a common variant.',
     'Usually not visible as a separate dense vessel on CT. A difference in size matters because the larger side may supply both hemispheres.')
add('aca', 'Anterior cerebral arteries, A2 and pericallosal', V, BLOOD, 'Both arteries run upward in the interhemispheric fissure and curve around the genu of the corpus callosum. The two sides share one label because they lie side by side.',
    'A dense dot in front of the genu suggests thrombus. Subarachnoid blood centered here suggests an aneurysm of the anterior communicating or pericallosal artery.')
add('bas', 'Basilar artery', V, BLOOD, 'Lies in the midline in front of the pons and divides into the posterior cerebral arteries in the interpeduncular cistern.',
    'A dense basilar artery in a patient with reduced consciousness suggests basilar thrombosis. This is a well-known blind spot, so check the vessel on every scan.')
pair('pca', 'posterior cerebral artery', V, BLOOD, 'Starts at the tip of the basilar artery and curves around the midbrain through the ambient cistern to the occipital lobe. The label covers the first part (P1–P2).',
     'A dense vessel beside the midbrain suggests thrombus. The infarct involves the medial occipital lobe and sometimes the thalamus and hippocampus.')
pair('va', 'vertebral artery, intracranial part', V, BLOOD, 'Enters through the foramen magnum and runs up in front of the medulla to join the other side at the lower edge of the pons. In this person the left artery curves across to the right before the junction, a normal variant.',
     'Tortuous vessels are easily mistaken for a mass or a bulge of blood on CT. A dense vertebral artery with neck pain suggests dissection.')
add('sss', 'Superior sagittal sinus', V, BLOOD, 'Runs in the upper edge of the falx from front to back and drains into the confluence of the sinuses. It is triangular on coronal slices.',
    'Attenuation above 70 HU suggests thrombosis and needs CT or MR venography; a normal value does not exclude it. Compare with the arteries, since a high hematocrit makes all vessels dense.')
add('strs', 'Straight sinus', V, BLOOD, 'Runs in the midline where the falx meets the tentorium, from the vein of Galen to the confluence of the sinuses.',
    'A dense straight sinus with low density in both thalami suggests deep venous thrombosis.')
add('galen', 'Vein of Galen', V, BLOOD, 'A short midline vein below and behind the splenium of the corpus callosum. It receives the internal cerebral and basal veins and drains into the straight sinus.',
    'High density in this vein, the straight sinus and the internal cerebral veins suggests deep venous thrombosis. Look for swelling of both thalami.')
add('icv', 'Internal cerebral veins', V, BLOOD, 'A pair of veins close to the midline in the roof of the third ventricle. They run back from the foramina of Monro to the vein of Galen.',
    'They are normally slightly denser than the brain. If they are clearly dense on both sides, compare them with the other vessels and consider thrombosis.')
pair('bvr', 'basal vein (Rosenthal)', V, BLOOD, 'Runs from the base of the brain around the midbrain, through the ambient cistern, to the vein of Galen.',
     'It lies beside the posterior cerebral artery. On CT angiography the two are easily confused.')
add('conf', 'Confluence of sinuses (torcular)', V, BLOOD, 'The meeting point of the superior sagittal, straight and transverse sinuses, at the internal occipital protuberance.',
    'It is often asymmetric. A thin epidural hematoma under an occipital fracture can lift the sinus away from the bone.')
pair('trs', 'transverse sinus', V, BLOOD, 'Runs laterally from the confluence along the attachment of the tentorium to the occipital bone.',
     'The two sides are often unequal, and the left is more often small. Do not mistake the dense normal sinus for a subdural hematoma on the tentorium.')
pair('sig', 'sigmoid sinus', V, BLOOD, 'Curves down behind the mastoid from the end of the transverse sinus to the jugular bulb.',
     'Mastoiditis and fractures of the temporal bone can cause thrombosis here. Look for high density and for gas next to it.')
pair('jug', 'jugular bulb', V, BLOOD, 'The wide start of the internal jugular vein in the jugular foramen, below the floor of the middle ear. In this person the right bulb is larger and higher than the left, a common variant.',
     'A high bulb with smooth bony walls is normal. Irregular, moth-eaten bone around the jugular foramen suggests a paraganglioma.')
pair('cavs', 'cavernous sinus', V, BLOOD, 'Venous space beside the sella. The internal carotid artery and the nerves to the eye muscles pass through it.',
     'Compare the outer borders: they should be straight or concave. Bulging, or a wide superior ophthalmic vein, suggests thrombosis, a fistula or a mass.')
add('falx', 'Falx cerebri', V, 'About 40–60 HU; higher if calcified', 'The fold of dura between the two hemispheres. Its upper edge holds the superior sagittal sinus. It is listed with the vessels because the sinuses run in its edges.',
    'A normal falx is thin and even. Uneven thickening on one side suggests a subdural hematoma. Calcified spots are common and harmless.')
add('tent', 'Tentorium cerebelli', V, 'About 40–60 HU', 'The fold of dura between the cerebrum and the cerebellum. On axial slices it forms two lines that diverge toward the petrous bones.',
    'A dense sheet along one side only suggests a subdural hematoma. The coronal plane shows it clearly. Always compare both sides.')

pair('globe', 'globe', O, 'Vitreous about 0–15 HU', 'The eyeball, including the vitreous. The wall is a thin dense line.', 'After trauma, check its shape, the position of the lens and any gas or foreign body. The orbit is a common blind spot on head CT.')
pair('lens', 'lens', O, 'About 60–120 HU', 'A dense biconvex disc at the front of the globe. The lower part of the left lens was removed from this public scan together with the front of the face.', 'Compare both sides: a lens out of position suggests dislocation. After cataract surgery the lens is thin or replaced by an implant.')
pair('on', 'optic nerve', O, 'About 30–40 HU', 'Runs from the back of the globe through the orbital fat to the optic canal.', 'A widened nerve sheath suggests raised intracranial pressure. Its course is slightly curved, so one slice may show only part of it.')
pair('mr', 'medial rectus muscle', O, MUSCLE, 'Lies along the medial wall of the orbit, next to the lamina papyracea.',
     'In a fracture of the medial wall, fat or this muscle can move into the ethmoid cells. It is often enlarged in thyroid eye disease, together with the inferior rectus.')
pair('lr', 'lateral rectus muscle', O, MUSCLE, 'Lies along the lateral wall of the orbit. It is supplied by the abducens nerve.',
     'Isolated enlargement of the lateral rectus is unusual in thyroid eye disease; consider inflammation, lymphoma or metastasis.')
pair('sr', 'superior rectus and levator muscles', O, MUSCLE, 'Two muscles that lie together under the orbital roof. The levator, which lifts the eyelid, is on top.',
     'The coronal plane shows them best. The superior ophthalmic vein crosses just below; if it is wide, look at the cavernous sinus.')
pair('ir', 'inferior rectus muscle', O, MUSCLE, 'Lies on the orbital floor.',
     'In an orbital floor fracture, check whether it is displaced or trapped. It is one of the muscles most often enlarged in thyroid eye disease.')
pair('so', 'superior oblique muscle', O, MUSCLE, 'Runs along the upper medial wall of the orbit to the trochlea, a small pulley near the front. It is supplied by the trochlear nerve.',
     'Calcification of the trochlea is a normal finding and should not be reported as a foreign body.')
pair('io', 'inferior oblique muscle', O, MUSCLE, 'Crosses below the globe from the front medial floor of the orbit to the lateral side. It is the only eye muscle that does not start at the orbital apex. The scan shows only part of it.',
     'Best seen on coronal and sagittal images. On axial slices it can look like a mass below the globe.')
pair('ofat', 'orbital fat', O, 'About −100 HU', 'Fills the space around the optic nerve and the muscles. Its low density outlines the other structures.',
     'Streaks or higher density in the fat suggest infection, inflammation or hemorrhage. After trauma, a dense area behind the globe with a displaced eye is an emergency.')
add('chiasm', 'Optic chiasm', O, 'About 30–40 HU', 'The crossing of the optic nerves in the suprasellar cistern, in front of the pituitary stalk. It is outlined by the dark CSF.',
    'A mass that grows upward from the sella presses on it and causes loss of both lateral visual fields.')
pair('onc', 'optic nerve, intracranial part', O, 'About 30–40 HU', 'The short part of the nerve between the optic canal and the chiasm, medial to the anterior clinoid process and above the carotid artery. The label was placed on the MRI.',
     'A lesion here affects only the eye of the same side. Meningioma and carotid aneurysm can press on it from below or from the side.')
pair('otr', 'optic tract', O, ON_MRI, 'Runs from the chiasm back and to the side, around the cerebral peduncle, to the lateral geniculate body of the thalamus.',
     'A lesion causes loss of the opposite half of the visual field in both eyes.')
pair('meckel', 'Meckel cave (trigeminal cave)', O, CSF, 'A small pocket of CSF behind and below the cavernous sinus, at the tip of the petrous bone. It holds the trigeminal ganglion. The label was placed on the MRI; on CT it is only slightly darker than its surroundings.',
     'Look here in a patient with numbness of the face. Tumor that spreads along the mandibular nerve through the foramen ovale reaches this space.')
add('stalk', 'Pituitary stalk', O, 'About 30–40 HU', 'The thin connection between the hypothalamus and the pituitary gland, behind the optic chiasm.',
    'It may be displaced by a pituitary mass. Unenhanced CT shows it only when the suprasellar cistern is wide enough.')
add('pit', 'Pituitary gland', O, 'About 40–60 HU', 'Lies in the sella turcica, above the sphenoid sinus and between the cavernous sinuses. The sagittal plane shows it best.',
    'The dataset lists this person as a patient with a pituitary tumor. The gland is not enlarged, but on the MRI an area of about 6 mm in its center takes up less contrast; it may be the tumor, and no radiologist has confirmed this. Unenhanced CT misses most small adenomas; MRI is the method of choice.')
pair('eac', 'external auditory canal', E, AIR, 'The air-filled canal from the outer ear to the eardrum. The inner two thirds have bony walls.',
     'After trauma, look for a fracture of the front wall, which can come from the mandibular condyle. Soft tissue with bone erosion suggests cholesteatoma or cancer; earwax contains gas and leaves the bone intact.')
pair('mea', 'middle ear, mesotympanum', E, AIR, 'The middle part of the middle ear, at the level of the eardrum. The promontory over the basal turn of the cochlea forms its inner wall.',
     'Fluid after head trauma suggests a temporal bone fracture. Soft tissue beside the ossicles with erosion of the scutum suggests cholesteatoma.')
pair('epi', 'middle ear, epitympanum (attic)', E, AIR, 'The upper part of the middle ear, above the level of the eardrum. It holds the head of the malleus and the body of the incus and opens backward into the mastoid antrum.',
     'Cholesteatoma of the upper eardrum starts in the space lateral to the ossicles. Look for a blunted scutum and a thin or missing roof (tegmen).')
pair('hypot', 'middle ear, hypotympanum', E, AIR, 'The lowest part of the middle ear, below the level of the eardrum. A thin plate of bone separates it from the jugular bulb.',
     'If this plate is missing, the jugular bulb can bulge into the middle ear and look like a mass behind the eardrum.')
pair('antrum', 'mastoid antrum', E, AIR, 'The largest air space of the mastoid. A short passage (aditus) joins it to the epitympanum. The label separates it from the smaller cells by size and position.',
     'Fluid here without bone destruction is common and often harmless. Loss of the bony walls between the cells suggests coalescent mastoiditis.')
pair('et', 'eustachian tube, bony part', E, AIR, 'Runs forward and medially from the middle ear toward the nasopharynx, just lateral to the petrous carotid canal.',
     'Blockage at its lower end by a mass in the nasopharynx can cause fluid in the middle ear on one side in an adult.')
pair('ttm', 'tensor tympani muscle', E, MUSCLE + '; use the bone window', 'A thin muscle in a bony channel directly above the eustachian tube. Its tendon turns to the malleus.',
     'Do not mistake it for the tympanic part of the facial nerve, which runs higher and farther back.')
pair('ossi', 'ossicles (malleus and incus)', E, BONE, 'In the epitympanum, the head of the malleus and the body of the incus look like an ice cream cone on axial slices. The stapes is too small to be labeled here.',
     'After trauma, check that the ice cream still sits on the cone. A gap means dislocation. Thin temporal bone CT is needed to confirm.')
pair('mal', 'malleus', E, BONE, 'The most lateral ossicle. Its head lies in the epitympanum and forms the ice cream on the cone on axial slices; its handle runs down in the eardrum.',
     'The joint between malleus and incus should be a thin line. A wide gap after trauma means a dislocation.')
pair('inc', 'incus', E, BONE, 'The middle ossicle. Its body and short process form the cone on axial slices; the long process runs down to the stapes, which is too small to be labeled here.',
     'It is the ossicle most often displaced by trauma, and its long process is the part most often eroded by chronic inflammation.')
pair('coch', 'cochlea', E, INNER, 'The spiral of the inner ear, medial to the middle ear and in front of the internal auditory canal.',
     'Dense new bone inside the cochlea may follow meningitis. A fracture line through it causes sensorineural hearing loss.')
pair('cochb', 'cochlea, basal turn', E, INNER, 'The widest and lowest turn. It bulges into the middle ear as the promontory and ends at the round window.',
     'Lucency in the bone just in front of the oval window or around this turn suggests otosclerosis. Cochlear implants are placed through this turn.')
pair('cocha', 'cochlea, middle and apical turns', E, INNER, 'The upper turns of the spiral, in front of the outer end of the internal auditory canal.',
     'The cochlea should show about two and a half turns. A single space instead of separate turns is a malformation.')
pair('rwn', 'round window niche', E, AIR, 'A small air-filled hollow below and behind the promontory that leads to the round window at the end of the basal turn.',
     'Soft tissue or bone that fills the niche matters before cochlear implantation.')
pair('vest', 'vestibule', E, INNER, 'The central chamber of the inner ear, between the cochlea and the semicircular canals.',
     'Gas in the vestibule or cochlea after trauma (pneumolabyrinth) proves a fracture or a leak at the oval or round window.')
pair('scc', 'semicircular canals', E, INNER, 'Three thin curved canals behind and above the vestibule. The lateral canal is seen as a ring on axial slices.',
     'A missing bony roof over the superior canal can cause dizziness from sound. Cholesteatoma most often erodes the lateral canal.')
pair('sccl', 'lateral semicircular canal', E, INNER, 'Lies almost flat and bulges into the inner wall of the epitympanum. On axial slices it forms a ring behind the vestibule.',
     'It is the canal most often opened by cholesteatoma. Check that a layer of bone separates it from the middle ear.')
pair('sccs', 'superior semicircular canal', E, INNER, 'The highest canal, upright and at right angles to the long axis of the petrous bone. Its back limb joins the posterior canal to form the common crus. Only its limbs are seen on axial slices.',
     'If the bone above it is missing, sound or pressure can cause dizziness (superior canal dehiscence). Thin images in the plane of the canal are needed.')
pair('sccp', 'posterior semicircular canal', E, INNER, 'Upright and parallel to the back surface of the petrous bone. The common crus is included in the label of the superior canal.',
     'It lies close to the posterior fossa and is a landmark in operations through the mastoid.')
pair('vaq', 'vestibular aqueduct', E, INNER, 'A very thin channel behind the vestibule that opens on the back surface of the petrous bone. It holds the endolymphatic duct.',
     'A width above 0.9 mm at its midpoint is above the normal range on CT. A wide aqueduct is a common finding in children with hearing loss.')
pair('iac', 'internal auditory canal', H, CANAL, 'The canal through the petrous bone for the facial and vestibulocochlear nerves. It opens toward the cerebellopontine angle.',
     'Compare both sides. A wide, funnel-shaped canal on one side suggests vestibular schwannoma, which needs MRI with contrast.')
pair('fnl', 'facial nerve canal, labyrinthine part', H, FACIAL, 'The first and narrowest part of the canal, from the outer end of the internal auditory canal to the geniculate ganglion, above the cochlea.',
     'Because it is so narrow, swelling of the nerve here is thought to play a part in Bell palsy.')
pair('fng', 'facial nerve canal, geniculate ganglion', H, FACIAL, 'The first bend of the canal, where the nerve turns sharply backward.',
     'The most common site of nerve injury in temporal bone fractures. Follow every fracture line to this point.')
pair('fnt', 'facial nerve canal, tympanic part', H, FACIAL, 'Runs back along the inner wall of the middle ear, below the lateral semicircular canal and above the oval window.',
     'Its bony cover may be incomplete, which matters before ear surgery and in cholesteatoma.')
pair('fnm', 'facial nerve canal, mastoid part', H, FACIAL, 'Runs down through the mastoid from the second bend to the stylomastoid foramen.',
     'Follow it down to the stylomastoid foramen when a parotid tumor could spread along the nerve.')
pair('opt', 'optic canal', H, CANAL, 'Carries the optic nerve and the ophthalmic artery. It lies medial to the anterior clinoid process.',
     'A fracture through it can cause sudden loss of vision. Look here in any patient with facial trauma and reduced vision.')
pair('sof', 'superior orbital fissure', H, CANAL, 'The gap between the greater and lesser wings of the sphenoid. The nerves to the eye muscles, the ophthalmic nerve and the superior ophthalmic vein pass through it.',
     'A lesion here causes loss of eye movement and numbness of the forehead with preserved vision; if vision is also affected, look at the orbital apex.')
pair('frot', 'foramen rotundum', H, CANAL, 'A short canal below the superior orbital fissure for the maxillary nerve (V2). It leads to the pterygopalatine fossa. The coronal plane shows it best.',
     'Widening or eroded edges suggest spread of a facial or nasal tumor along the nerve.')
pair('vid', 'vidian (pterygoid) canal', H, CANAL, 'A thin canal in the base of the pterygoid process, below and medial to the foramen rotundum.',
     'It leads from the pterygopalatine fossa to the petrous carotid artery, so it is a landmark in surgery and a path for tumor spread.')
pair('fov', 'foramen ovale', H, CANAL, 'An oval opening in the greater wing of the sphenoid for the mandibular nerve (V3).',
     'Its size often differs between sides. A wide foramen with irregular edges suggests tumor spread along the nerve, for example from the nasopharynx or parotid gland.')
pair('fsp', 'foramen spinosum', H, CANAL, 'A small round opening behind and lateral to the foramen ovale. The middle meningeal artery passes through it.',
     'From here the artery runs up inside the temporal bone. Its groove can look like a fracture, but it is less sharp, branches and has dense edges.')
pair('hypo', 'hypoglossal canal', H, CANAL, 'A short canal above the occipital condyle for the hypoglossal nerve (XII).',
     'Fractures of the occipital condyle can reach it. Erosion suggests metastasis or a tumor of the jugular foramen region.')
pair('temporalis', 'temporalis muscle', M, MUSCLE, 'A broad muscle on the outside of the temporal bone. It passes under the zygomatic arch to the mandible.',
     'Swelling on one side marks the site of a blow; look at the bone and brain under it. Thinning is a sign of muscle loss.')
pair('masseter', 'masseter muscle', M, MUSCLE, 'Runs from the zygomatic arch to the outer surface of the mandible. Only the upper part is in the scan.',
     'Swelling with fever suggests spread of a dental infection. Enlargement of both muscles is usually harmless.')
pair('latpt', 'lateral pterygoid muscle', M, MUSCLE, 'Runs from the pterygoid process and the greater wing to the neck of the mandible.',
     'After a fracture of the mandibular neck it pulls the condyle forward and medially.')
pair('medpt', 'medial pterygoid muscle', M, MUSCLE, 'Lies on the inner side of the mandibular ramus, below the lateral pterygoid. Only its upper part is in the scan.',
     'The fat beside it should be clear. If this fat is lost on one side, look for a tumor or abscess of the pharynx.')
pair('parotid', 'parotid gland', M, 'Variable, often −20 to 40 HU, lower with more fat', 'Lies in front of and below the ear, behind the mandibular ramus. Only the upper part is in the scan.',
     'Head CT often includes its upper part. Report a mass if you see one, since many are found by chance.')
add('scalp', 'Scalp', M, 'Fat about −100 HU, other layers about 20–60 HU', 'The skin, fat and connective tissue outside the skull. The label starts above the ears.',
    'Start here in trauma: swelling shows where the blow was. Then check the bone under it and the brain on the opposite side.')

add('front', 'Frontal bone', S, BONE, 'Forms the forehead, the roof of the orbits and the front of the skull vault, up to the coronal suture.', 'Look for fractures through the walls of the frontal sinus. A fracture of the inner wall can cause a CSF leak or intracranial air.')
pair('oroof', 'orbital roof', S, BONE, 'The thin part of the frontal bone between the orbit and the frontal lobe.', 'Its uneven upper surface is why the inferior frontal lobe is often bruised in trauma. Fractures here are missed on axial slices, so use the coronal plane.')
add('scor', 'Coronal suture', S, BONE, 'Joins the frontal bone and the two parietal bones. The label shows a narrow band along the suture.', 'A suture is zigzag with dense edges, and is similar on both sides. A fracture is straight, sharp and dark.')
add('ssag', 'Sagittal suture', S, BONE, 'Joins the two parietal bones in the midline, above the superior sagittal sinus.', 'A widened suture after trauma means that the bones have separated (diastatic fracture). The sinus below it can be injured.')
add('slam', 'Lambdoid suture', S, BONE, 'Joins the parietal bones and the occipital bone.', 'Small extra bones within it (wormian bones) are common and must not be mistaken for fracture fragments.')
pair('ssqu', 'squamous suture', S, BONE, 'Joins the squamous part of the temporal bone and the parietal bone. The two bones overlap at an angle.', 'The overlap can look like a fracture on axial slices. Compare with the other side and check the coronal plane.')
pair('par', 'parietal bone', S, BONE, 'Forms the side and roof of the vault, between the coronal and lambdoid sutures. The two bones meet at the sagittal suture.', 'Sutures have irregular, dense edges and typical positions; fractures are straight, sharp and dark. Fractures in the plane of the slice are missed on axial images, so check the other planes.')
pair('temp', 'temporal bone, squamous part', S, BONE, 'The thin plate at the side of the skull, above the ear canal.', 'A fracture here can tear the middle meningeal artery and cause an epidural hematoma, which has a biconvex shape.')
pair('petrous', 'temporal bone, petrous part', S, BONE, 'A dense pyramid between the middle and posterior cranial fossae. It holds the inner ear, the carotid canal and the facial nerve.', 'Look for fracture lines along or across the pyramid. Fractures that cross the inner ear more often cause deafness and facial palsy. Opacified air cells are the indirect sign.')
pair('mastb', 'mastoid process and tympanic bone', S, BONE, 'The part behind and below the ear canal, filled with air cells.', 'Bruising behind the ear suggests a fracture here. Thinned or missing walls between the air cells suggest coalescent mastoiditis.')
add('occ', 'Occipital bone', S, BONE, 'Forms the back of the skull and most of the posterior fossa, and surrounds the foramen magnum.', 'A fracture that crosses a venous sinus carries a risk of sinus thrombosis and venous epidural hematoma.')
pair('ocon', 'occipital condyle', S, BONE, 'The joint surface beside the foramen magnum. It rests on the lateral mass of C1.', 'Condyle fractures are easily missed. Check coronal and sagittal images after high-energy trauma.')
add('clivus', 'Clivus', S, BONE, 'The sloping bone between the dorsum sellae and the foramen magnum, formed by the sphenoid and occipital bones. The sagittal plane shows it best.', 'Look for bone destruction from metastasis or chordoma. A thin dense layer behind it after trauma suggests an epidural hematoma of the clivus.')
add('sphb', 'Sphenoid body', S, BONE, 'The central part of the sphenoid bone around the sphenoid sinus.', 'Check the walls of the sphenoid sinus in the bone window. A fluid level in the sinus after trauma points to a fracture here.')
add('sella', 'Sella turcica, floor', S, BONE, 'The thin floor and front wall of the hollow that holds the pituitary gland. It is also the roof of the sphenoid sinus.', 'An enlarged sella or a thin, sloping floor suggests a slow-growing mass. Compare with the gland in the brain window.')
add('dors', 'Dorsum sellae', S, BONE, 'The plate of bone that forms the back wall of the sella. It continues down into the clivus.', 'Long-standing raised intracranial pressure thins and erodes it.')
pair('pcp', 'posterior clinoid process', S, BONE, 'The upper outer corner of the dorsum sellae. The tentorium is attached to it.', 'The third nerve passes close to it. Its shape differs between people and often between sides.')
add('tubs', 'Tuberculum sellae', S, BONE, 'The small ridge at the front edge of the sella, behind the shallow groove in front of the optic chiasm.', 'Meningioma of this area lifts the optic nerves and chiasm. Look for thickened bone.')
add('plan', 'Planum sphenoidale', S, BONE, 'The flat roof of the sphenoid sinus in front of the sella, at the back of the anterior cranial fossa.', 'The bone is thin. A fracture through it can cause a leak of CSF into the nose.')
pair('lw', 'lesser wing of the sphenoid', S, BONE, 'Forms the back edge of the anterior cranial fossa and the roof of the superior orbital fissure.', 'A common site of meningioma, which often thickens the bone.')
pair('acp', 'anterior clinoid process', S, BONE, 'The pointed inner end of the lesser wing. The optic canal lies medial to it and the internal carotid artery passes just behind and below.', 'An air-filled process is a normal variant that matters before surgery. Look for destruction by an aneurysm and thickening from meningioma.')
pair('gw', 'greater wing of the sphenoid', S, BONE, 'Forms the front of the middle cranial fossa and the lateral wall of the orbit.', 'Thickened bone with an outward displaced eye suggests meningioma. Fibrous dysplasia also thickens it, with a ground-glass pattern.')
pair('pter', 'pterygoid process', S, BONE, 'Two plates that point down from the sphenoid behind the maxilla. The chewing muscles start from them.', 'A fracture of the pterygoid plates is present in Le Fort fractures, so check them in every facial injury.')
add('ethb', 'Ethmoid bone', S, BONE, 'Thin bone between the orbits: the cribriform plate, the crista galli, the walls of the ethmoid cells and the upper nasal septum. The nasal bones may be partly included.', 'A fracture of the cribriform plate can cause a CSF leak through the nose. Coronal images show it best.')
add('maxb', 'Maxilla and palatine bones', S, BONE, 'The bone around the maxillary sinuses and the lower nasal cavity, including the nasal conchae. The front of the face was removed from the public data to protect privacy.', 'Head CT covers the face only partly. Request a dedicated facial CT if a facial fracture is suspected.')
pair('zyg', 'zygomatic bone and lateral orbital rim', S, BONE, 'The cheekbone. It forms the lateral wall and lower lateral edge of the orbit together with the frontal bone, the maxilla and the sphenoid.', 'A blow to the cheek often breaks its connections to several bones at once. Compare the contour of both sides.')
pair('arch', 'zygomatic arch', S, BONE, 'The thin bridge of bone in front of the ear, over the temporalis muscle.', 'It often breaks in three places and bends inward, which can block the opening of the mouth.')
add('mand', 'Mandible', S, BONE, 'Only the condylar process, the tip of the coronoid process and the upper ramus are in the scan. The condyle forms the temporomandibular joint.', 'Check the condyles after facial trauma; fractures here are easily missed on head CT.')
add('c1', 'Atlas (C1)', S, BONE, 'The first cervical vertebra, at the lower edge of the scan. The occipital condyles rest on the lateral masses of C1.', 'Do not skip the last slices: fractures of the craniocervical junction may be visible only here.')

add('fs', 'Frontal sinus', A, AIR, 'Air spaces in the frontal bone above the orbits. Size varies greatly, and the sinus may be absent on one or both sides.', 'An air–fluid level suggests acute sinusitis or, after trauma, a fracture.')
pair('eth', 'ethmoid air cells', A, AIR, 'Small air cells between the orbit and the nasal cavity. The paper-thin lamina papyracea separates them from the orbit. On the right side some cells are filled with soft tissue in this person.', 'Infection can spread through the lamina papyracea into the orbit. Fluid here after trauma suggests a fracture of the medial orbital wall.')
add('nasal', 'Nasal cavity', A, AIR, 'The air space on both sides of the nasal septum, with the conchae on its lateral walls.', 'A bent septum is common. A mass on one side only should be reported.')
add('naso', 'Nasopharynx', A, AIR, 'The air space behind the nasal cavity, below the sphenoid sinus and the clivus.', 'Look at its symmetry on the last slices. A mass here in an adult, or fluid in the mastoid cells on one side, should raise concern for nasopharyngeal carcinoma.')
add('sphs', 'Sphenoid sinus', A, AIR, 'Lies in the body of the sphenoid, below the sella and between the cavernous sinuses.', 'An air–fluid level after trauma suggests a skull base fracture. It may also be seen in intubated patients.')
pair('maxs', 'maxillary sinus', A, AIR, 'Lies below the orbit. Only its upper part is in the scan.', 'Fluid after trauma suggests a fracture of the orbital floor or the face. Fluid of high density is blood or thick mucus.')
pair('mast', 'mastoid air cells', A, AIR, 'Air cells behind and above the ear canal, connected with the middle ear.', 'Fluid here suggests mastoiditis or, after trauma, a temporal bone fracture. Mastoiditis can cause thrombosis of the nearby sigmoid sinus.')
pair('claus', 'claustrum', D, GRAY, 'A thin sheet of gray matter between the putamen and the insula, with the external capsule on its medial side and the extreme capsule on its lateral side.',
     'CT does not show it as a separate structure. Its label is placed halfway between the putamen and the insular cortex, so its borders are approximate.')
