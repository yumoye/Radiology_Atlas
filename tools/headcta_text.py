"""Names and teaching notes for the CT angiogram of the head. Structures are listed by system; k is the key used in the label map."""
SYSTEMS = {'Internal carotid artery': '#ff6b78', 'Anterior cerebral artery': '#ffb86b', 'Middle cerebral artery': '#f2ec7a', 'Posterior cerebral artery': '#9ad48f',
           'Vertebral & basilar arteries': '#e58bff', 'External carotid branches': '#ff9d7a', 'Veins & sinuses': '#5aa0ff', 'Calcification': '#c5ccd6'}
STRUCTURES = []


def add(k, en, sys, hu, tip, path):
    STRUCTURES.append(dict(k=k, en=en, sys=sys, hu=hu, tip=tip, path=path))


def pair(k, en, sys, hu, tip, path):
    for side, name in (('right', 'Right'), ('left', 'Left')):
        add(f'{k}_{side}', f'{name} {en}', sys, hu, tip, path)


I, A, M, P, V, X, N, K = SYSTEMS
BIG = 'About 250–350 HU in the arterial phase'
MID = 'About 150–300 HU in the arterial phase; lower where the vessel is thin'
THIN = 'About 100–200 HU here: a vessel of 1–2 mm is averaged with its surroundings and looks less dense than a large one'
VEIN = 'About 90–160 HU here: this scan was made early, so veins and sinuses are only partly filled'
# ---- internal carotid artery
pair('icac', 'internal carotid artery, cervical part (C1)', I, BIG, 'Runs up to the carotid canal in front of the internal jugular vein and gives off no branches in the neck.',
     'Look for a flap, a tapering lumen or a wall thickened by blood just below the skull base: this is a common site of dissection. The images start at C1, so the carotid bifurcation is not shown.')
pair('icap', 'internal carotid artery, petrous part (C2–C3)', I, BIG, 'Climbs into the carotid canal, turns forward and inward, and leaves the bone above the foramen lacerum.',
     'Use the bone window: dense bone hides the wall on a narrow window. An artery that runs through the middle ear is a rare variant that must not be biopsied. The change to the cavernous part has no visible border, so no line is drawn there.')
pair('icav', 'internal carotid artery, cavernous part (C4)', I, BIG, 'The S-shaped part beside the sella (carotid siphon). It lies inside the cavernous sinus.',
     'Wall calcium is common here and can hide or imitate a narrowing; widen the window before judging the lumen. Early filling of the cavernous sinus around the artery suggests a carotid–cavernous fistula.')
pair('icas', 'internal carotid artery, upper part (C5–C7)', I, BIG, 'Passes the anterior clinoid process, gives off the ophthalmic, posterior communicating and anterior choroidal arteries, and divides into the anterior and middle cerebral arteries.',
     'About 30% of saccular aneurysms arise from this part, most of all at the origin of the posterior communicating artery. A clot at the top of the artery (carotid T) blocks both the A1 and the M1 segment.')
pair('oph', 'ophthalmic artery', I, THIN, 'The first large branch above the cavernous sinus. It enters the orbit through the optic canal, below the optic nerve.',
     'In a severe narrowing of the internal carotid artery, blood can flow backward through it from branches of the external carotid artery. The front of the orbits was cut away from the public data.')
add('acha_left', 'Left anterior choroidal artery', I, THIN, 'A thin branch of the internal carotid artery just above the posterior communicating artery. It runs back around the cerebral peduncle beside the optic tract.',
    'It supplies the posterior limb of the internal capsule, so a small infarct can cause weakness, loss of sensation and a visual field defect. On this scan only the left one can be followed; a missing one on CT angiography does not mean that it is blocked.')
# ---- anterior cerebral artery
pair('aca', 'anterior cerebral artery, A1–A2', A, MID, 'A1 runs above the optic chiasm to the midline; beyond the anterior communicating artery, A2 climbs in front of the corpus callosum.',
     'Compare both A1 segments: one is often thin or missing, and the other then feeds both sides. On this scan both A2 segments meet in front of the corpus callosum, look like one trunk for about 1 cm and divide again. CT cannot show whether they join or only touch.')
add('acom', 'Anterior communicating artery', A, MID, 'The short bridge between the right and left anterior cerebral arteries, above the optic chiasm.',
    'The anterior communicating artery and its neighborhood hold about 30–40% of saccular aneurysms. Check it on thin slices in all three planes, because overlapping loops can look like an aneurysm on a thick projection.')
add('a2m', 'Median artery of the corpus callosum, A2', A, MID, 'An additional third A2 that arises from the anterior communicating artery and climbs between the two others.',
    'A normal variant, found in about 3% of people on CT angiography. Mention it before surgery on an aneurysm of the anterior communicating artery.')
add('a3m', 'Median artery of the corpus callosum, A3', A, THIN, 'The third artery continues around the front of the corpus callosum, behind the two main trunks.', 'Belongs to the same variant as the third A2 on this scan.')
pair('a3', 'anterior cerebral artery, A3', A, MID, 'Curves around the front (genu) of the corpus callosum.',
     'Aneurysms of this part sit where the callosomarginal artery leaves, away from the circle of Willis, and are easily missed. The two trunks lie side by side here and the sides were given by position; the start of the left one from its own A2 cannot be shown on this scan.')
add('acad', 'Anterior cerebral arteries, branches beyond A3', A, THIN, 'Branches above the corpus callosum on the inner surface of the hemispheres. They supply the leg area of the motor and sensory cortex.',
    'The sagittal plane with the 10 mm projection shows them best. Only the main branch close to the midline is labeled; it cannot be assigned safely to one side.')
# ---- middle cerebral artery
pair('m1', 'middle cerebral artery, M1', M, MID, 'Runs outward from the end of the internal carotid artery to its division at the insula. Small perforating arteries to the basal ganglia arise from it but are too thin for CT angiography.',
     'The most important segment in acute stroke: look for an abrupt cutoff and compare both sides. The division at its end holds about 20–30% of saccular aneurysms.')
pair('m2', 'middle cerebral artery, M2', M, MID, 'Branches that climb over the insula, deep in the sylvian fissure.',
     'Blocked M2 branches are missed more often than an M1 occlusion. Use the 10 mm projection in the axial and sagittal planes and compare the number and density of the branches on both sides.')
pair('m3', 'middle cerebral artery, M3', M, THIN, 'Branches that leave the insula and run under the frontal, parietal and temporal lids of the fissure to the surface.',
     'The labels end where the branches reach the surface of the brain; the cortical branches beyond (M4) are visible but not labeled. The change from M2 to M3 is a convention and has no visible border.')
# ---- posterior cerebral artery
pair('pca', 'posterior cerebral artery, P1–P2', P, MID, 'Arises from the top of the basilar artery and curves around the midbrain. P1 becomes P2 where the posterior communicating artery joins.',
     'No posterior communicating artery is visible on either side of this scan, which is common: it is often too thin for CT. In the opposite variant, the fetal type, the artery is fed mainly by the internal carotid artery; reports range from 3 to 36% of people.')
pair('ptemp', 'posterior cerebral artery, temporal branches', P, THIN, 'Large branches that run outward and back under the temporal lobe.',
     'On the right the artery divides early, and this branch is wider than the one that continues around the midbrain. Follow it along the edge of the tentorium; it is not a vein.')
pair('p3', 'posterior cerebral artery, P3–P4', P, THIN, 'Runs behind the midbrain to the occipital lobe and divides into the branches beside the parieto-occipital and calcarine sulci.',
     'An occlusion causes loss of half of the visual field. The symptoms can be mild, so check these branches on purpose.')
# ---- vertebral and basilar arteries
pair('va', 'vertebral artery, V3–V4', V, BIG, 'V3 winds around the upper surface of the atlas; V4 passes through the dura and the foramen magnum and joins its partner in front of the lower pons.',
     'Both are of similar size here, but one is often clearly thinner in healthy people. The loop at the atlas and axis is a common site of dissection. An evenly thin artery is a variant; a sudden taper or an irregular lumen is not.')
add('ba', 'Basilar artery', V, BIG, 'Runs up in front of the pons and ends by dividing into the two posterior cerebral arteries.',
    'Follow it slice by slice in every patient with reduced consciousness: an occlusion is easily missed and often fatal. About 10% of saccular aneurysms belong to the posterior circulation, many of them at the top of this artery.')
pair('sca', 'superior cerebellar artery', V, THIN, 'Leaves the basilar artery just below its end and runs back around the brainstem, below the tentorium.',
     'The oculomotor nerve passes between this artery and the posterior cerebral artery. A loop that touches the trigeminal nerve can cause trigeminal neuralgia.')
pair('aica', 'anterior inferior cerebellar artery', V, THIN, 'Leaves the lower basilar artery and runs toward the internal auditory canal.',
     'It usually feeds the inner ear, so an infarct can begin with sudden deafness and vertigo. Its size varies in inverse relation to the posterior inferior cerebellar artery.')
add('pica_right', 'Right posterior inferior cerebellar artery', V, THIN, 'The largest branch of the vertebral artery. It loops around the medulla to the lower surface of the cerebellum.',
    'On this scan it arises high, close to the basilar artery. No left one can be followed; its area is then usually supplied by a neighboring artery. A blocked vertebral artery or PICA can cause a lateral medullary infarct.')
# ---- external carotid branches
pair('max', 'maxillary artery', X, MID, 'Arises behind the neck of the mandible, loops forward beside the pterygoid muscles and ends in the pterygopalatine fossa.',
     'It gives off the middle meningeal artery, which can tear with a fracture of the temporal bone and cause an epidural hematoma. Its last part supplies most of the nose, so it is a target in severe nosebleeds.')
pair('sta', 'external carotid and superficial temporal artery', X, MID, 'The end of the external carotid artery lies in the parotid gland; the superficial temporal artery continues upward in front of the ear.',
     'Wall thickening here suggests giant cell arteritis. Surgeons can connect it to a branch of the middle cerebral artery (bypass). The label ends where the artery becomes too thin or leaves the images.')
# ---- veins
add('sss', 'Superior sagittal sinus', N, VEIN, 'Runs along the midline under the skull vault from front to back and collects the veins of the upper surface of the brain.',
    'Do not read a poorly filled sinus on an arterial scan as thrombosis. When thrombosis is the question, a CT venogram with a later start is needed. The transverse and sigmoid sinuses are hardly filled here, so they are not labeled.')
add('strs', 'Straight sinus', N, VEIN, 'Runs down and back in the midline, where the falx meets the tentorium, from the vein of Galen to the confluence of sinuses.', 'Together with the internal cerebral veins it is the key to deep venous thrombosis: check it on the sagittal plane.')
add('vog', 'Vein of Galen', N, VEIN, 'A short, wide vein behind the splenium of the corpus callosum. It receives the internal cerebral veins and the basal veins.', 'If it is as bright as the arteries, think of a fistula or an arteriovenous malformation.')
add('icv', 'Internal cerebral veins', N, VEIN, 'Two veins side by side in the roof of the third ventricle. They run back to the vein of Galen.', 'They mark the midline on axial images. If they are dense on a CT without contrast or do not fill on a venogram, think of deep venous thrombosis.')
add('bvr_right', 'Right basal vein (Rosenthal)', N, VEIN, 'Runs back around the midbrain, beside and above the posterior cerebral artery, to the vein of Galen.',
    'It is easily confused with the posterior cerebral artery. Follow it backward: the vein ends in the vein of Galen. The left one is hardly filled on this scan and has no label.')
pair('chor', 'choroid plexus calcification', K, 'Above about 130 HU, also without contrast', 'Calcium in the choroid plexus at the back of the lateral ventricle. It is normal in adults.',
     'It looks as bright as a vessel on a CT angiogram. Compare with the CT without contrast before calling a bright spot a vessel, an aneurysm or bleeding.')
