"""Names and teaching notes for the neck atlas. Structures are listed by system; k is the key used in the label map."""
SYSTEMS = {'Pharynx & larynx': '#4fd8d0', 'Laryngeal skeleton': '#ffc46b', 'Glands': '#c49bff', 'Arteries': '#ff6b78', 'Veins': '#5aa0ff',
           'Node levels': '#9ad48f', 'Deep neck spaces': '#ff9d7a', 'Muscles': '#d9a38f', 'Nervous system': '#c49bff', 'Spine': '#c5ccd6',
           'Bones & chest': '#c5ccd6'}
STRUCTURES = []


def add(k, en, sys, hu, tip, path):
    STRUCTURES.append(dict(k=k, en=en, sys=sys, hu=hu, tip=tip, path=path))


def pair(k, en, sys, hu, tip, path):
    for side, other, name in (('right', 'left', 'Right'), ('left', 'right', 'Left')):
        add(f'{k}_{side}', f'{name} {en}', sys, hu, tip.replace('{side}', side).replace('{other}', other), path)


P, L, G, A, V, N, S, M, C, B, O = SYSTEMS
AIR = 'About −1000 HU'
WALL = 'Soft tissue about 40–80 HU; the mucosa enhances'
MUSCLE = 'About 50–70 HU after contrast'
ARTERY = 'About 250–400 HU in the arterial phase'
VEIN = 'About 150–250 HU in the venous phase; denser near the injected arm'
FAT = 'Fat, about −100 HU'
CART = 'Ossified rim above 300 HU, marrow fat inside, non-ossified parts about 70–100 HU; use the bone window'
BONE = 'Above about 300 HU; use the bone window'

# ---- airway and mucosa
add('naso', 'Nasopharynx', P, AIR, 'The airway behind the nasal cavity, from the skull base down to the soft palate. The clivus and the C1 arch lie behind it. The opening of the auditory tube is on its side wall.',
    'Carcinoma often starts in the lateral recess (fossa of Rosenmüller) behind the tubal opening. Look for asymmetry here, and check the mastoid on the same side for fluid.')
add('softp', 'Soft palate & uvula', P, WALL, 'The muscular flap between the nasopharynx and the oropharynx. The uvula hangs from its free edge.',
    'Best seen on sagittal images. Tumors of the soft palate are thin and easily missed on axial slices.')
add('oro', 'Oropharynx', P, AIR, 'The airway from the soft palate to the hyoid bone. Its walls are the tongue base in front, the palatine tonsils at the sides and the pharyngeal constrictors behind.',
    'Compare both tonsils and both halves of the tongue base. A cystic level II node in an adult should prompt a search for a tonsil or tongue base carcinoma.')
pair('tonsil', 'palatine tonsil', P, WALL, 'Lies in the side wall of the oropharynx between the two palatal arches. The superior constrictor and the parapharyngeal fat lie lateral to it.',
     'A peritonsillar abscess is a rim-enhancing collection beside the tonsil that pushes it toward the midline. Some asymmetry in tonsil size is common.')
add('tongue', 'Oral tongue', P, 'Muscle about 50–70 HU with fat between the fibers', 'The tongue muscles fill the oral cavity. The midline septum contains fat. The tongue base is labeled separately. The front of the oral cavity was removed from this scan.',
    'Dental metal often hides the oral tongue on CT. Check whether a tumor crosses the midline septum or reaches the lingual artery on both sides.')
add('epi', 'Epiglottis', P, WALL, 'A leaf-shaped flap of elastic cartilage behind the tongue base and hyoid. Its upper part stands free in the airway; its stalk is attached to the inner surface of the thyroid cartilage.',
    'Swelling in epiglottitis turns it into a thick, rounded structure and can close the airway, so do not lay a distressed patient flat just for a scan.')
add('vallec', 'Valleculae', P, AIR, 'Two small air pockets between the tongue base and the epiglottis, separated by the median glossoepiglottic fold.',
    'Saliva or collapse can imitate a mass. Look for a cyst, a tumor of the tongue base or a foreign body.')
add('hypo', 'Hypopharynx, posterior wall', P, 'Collapsed soft tissue, or air', 'The lowest part of the pharynx, from the hyoid to the lower edge of the cricoid, where it becomes the esophagus. Its three parts are the piriform sinuses, the postcricoid region and the posterior wall. This label shows the posterior wall and the parts that belong to no other label.',
    'Cancer here often shows itself late, as a neck node. Check the mucosa behind the cricoid and the fat in front of the prevertebral muscles.')
pair('piri', 'piriform sinus', P, 'Air, or collapsed soft tissue', 'The pocket of the hypopharynx beside the larynx, between the aryepiglottic fold and the thyroid cartilage. Its lowest point (apex) lies at the level of the true vocal cords.',
     'In this scan the right sinus holds air and the left is collapsed. One collapsed sinus is a common normal finding, but it can hide a small tumor. Endoscopy decides.')
add('supra', 'Supraglottic airway', P, AIR, 'The laryngeal airway from the epiglottis to the ventricles. The aryepiglottic folds and false cords form its walls. It is almost closed in this scan because the patient held the breath.',
    'Narrowing during a breath-hold is normal and symmetric. Fixed or one-sided narrowing needs endoscopy.')
pair('aef', 'aryepiglottic fold', P, WALL, 'The fold runs from the side of the epiglottis to the arytenoid and separates the laryngeal airway from the piriform sinus. The false cord continues it downward.',
     'Supraglottic cancer thickens the fold. Fat between the false cord and the thyroid cartilage should look the same on both sides.')
pair('cord', 'true vocal cord', P, 'Muscle about 50–70 HU', 'The slice at the level of the cords shows the cricoid and both arytenoids with the vocal process pointing forward. The cord consists mainly of the thyroarytenoid muscle and, unlike the false cord, contains no fat.',
     'A paralyzed cord lies near the midline, the arytenoid turns inward and the ventricle and piriform sinus on that side widen. Then follow the vagus and recurrent laryngeal nerve: to the aortic arch on the left, to the subclavian artery on the right.')
add('glot', 'Glottic airway', P, AIR, 'The slit between the true vocal cords. The cords meet in front at the anterior commissure.',
    'The anterior commissure should be no thicker than about 1–2 mm. Cancer spreads from here to the opposite cord or into the thyroid cartilage.')
add('subg', 'Subglottic airway', P, AIR, 'From below the true cords to the lower edge of the cricoid. The cricoid ring surrounds it, so the airway is round or oval.',
    'There should be no visible soft tissue between the airway and the cricoid ring. Any thickening suggests tumor, edema or stenosis.')
add('trach', 'Trachea', P, AIR, 'Starts at the lower edge of the cricoid. The front and side walls contain C-shaped cartilage; the back wall is a flat membrane next to the esophagus.',
    'A goiter can narrow it or push it to the side. Report the narrowest diameter before anesthesia.')
add('eso', 'Esophagus, neck & upper chest', P, WALL, 'Begins at the lower edge of the cricoid, behind the trachea and usually slightly to the left. The small gas bubbles on the left of this esophagus lie in or beside its lumen.',
    'A Zenker diverticulum bulges backward just above the upper sphincter. An outpouching on the front or left side just below the cricopharyngeus is a Killian–Jamieson diverticulum and can look like a thyroid nodule.')
for k, name, text in (('scon', 'Superior', 'Forms the side and back wall of the nasopharynx and oropharynx. It starts from the pterygoid plate, the pterygomandibular raphe and the mandible.'),
                      ('mcon', 'Middle', 'Fans out backward from the hyoid bone and overlaps the superior constrictor.'),
                      ('icon', 'Inferior', 'Arises from the thyroid and cricoid cartilages and surrounds the hypopharynx. Its lowest fibers form the cricopharyngeus, the upper esophageal sphincter.')):
    add(k, f'{name} pharyngeal constrictor', P, MUSCLE, text,
        {'scon': 'Tumor that crosses this muscle enters the parapharyngeal fat. Compare the fat on both sides.',
         'mcon': 'Swelling after radiotherapy thickens the constrictors on both sides and causes difficulty in swallowing.',
         'icon': 'A Zenker diverticulum passes through the weak point between its oblique and horizontal fibers (Killian dehiscence).'}[k])

# ---- laryngeal skeleton and fat
add('hyoid', 'Hyoid bone, body', L, BONE, 'The U-shaped bone above the larynx, at about C3. Its lower edge separates node level II from level III.',
    'A thyroglossal duct cyst lies in or near the midline close to the hyoid, often embedded in the strap muscles. A fracture suggests strangulation or direct trauma.')
add('thyc', 'Thyroid cartilage', L, CART, 'Two plates that meet in front. The upper horns reach toward the hyoid; the lower horns form joints with the cricoid.',
    'Ossification is patchy and often asymmetric, so a gap alone does not prove invasion. Tumor on the outer side of the cartilage is a much more reliable sign.')
add('cric', 'Cricoid arch', L, CART, 'The low front and side part of the cricoid, the only complete ring of the airway. Its lower edge marks the change from larynx to trachea, from pharynx to esophagus, and from node level III to IV.',
    'Invasion of the cricoid is important because the ring is needed to keep the airway open after a partial laryngectomy.')
pair('aryt', 'arytenoid cartilage', L, CART, 'A small pyramid on the upper edge of the cricoid plate. The vocal process, which points forward, marks the level of the true vocal cord.',
     'Dislocation after intubation tilts it forward and inward. Sclerosis on one side may accompany cancer but is also common in normal people.')
add('pre', 'Pre-epiglottic space', L, FAT, 'A fat-filled space between the hyoid and thyroid cartilage in front and the epiglottis behind. It continues to the sides into the paraglottic space. Best seen on sagittal images.',
    'Soft tissue replacing the fat means tumor extension that endoscopy cannot see, and raises the stage of a supraglottic cancer to at least T3.')
pair('paragl', 'paraglottic space', L, FAT, 'A thin fat plane between the mucosa of the larynx and the thyroid cartilage. It connects the supraglottic, glottic and subglottic levels.',
     'Tumor can spread up or down here under normal mucosa. Loss of the fat on one side is the key sign.')

# ---- glands
pair('par', 'parotid gland, superficial lobe', G, 'Contains fat, so usually lower than muscle, and lower with age', 'Lies behind and over the mandibular ramus. The retromandibular vein marks the plane of the facial nerve and separates the superficial from the deep lobe.',
     'Lymph nodes inside the gland are normal. Most parotid tumors are benign, usually pleomorphic adenoma. Search the skin of the scalp and face when a node here is enlarged.')
pair('smg', 'submandibular gland', G, 'Denser than the parotid; enhances to about 80–120 HU', 'Wraps around the back edge of the mylohyoid. The facial vein crosses its outer surface and the facial artery grooves it. Its back edge separates node level I from level II.',
     'Most salivary stones occur here. Look along the duct in the floor of the mouth. A thin non-contrast series shows small stones best.')
pair('sling', 'sublingual gland & space', G, 'Gland about 80–120 HU with fat around it', 'Lies in the floor of the mouth above the mylohyoid and beside the genioglossus. It contains the sublingual gland, the submandibular duct, and the lingual vessels and nerves.',
     'A ranula is a thin-walled fluid collection here. A plunging ranula passes behind or through the mylohyoid into the submandibular space.')
pair('thy', 'thyroid lobe', G, 'About 80–120 HU without contrast because of iodine; higher after contrast', 'Lies beside the trachea and larynx, inside the carotid artery. The strap muscles cover it and the recurrent laryngeal nerve runs in the groove behind it.',
     'ACR advice for an incidental nodule on CT: ultrasound from 1 cm below age 35 and from 1.5 cm at 35 or older, or at any size with suspicious nodes or invasion. Iodinated contrast delays radioiodine treatment.')
add('isth', 'Thyroid isthmus', G, 'Same as the thyroid lobes', 'Connects the two lobes in front of the upper tracheal rings. It lies low in this patient, just above the sternum. A pyramidal lobe may extend up from it.',
    'Its position matters before a tracheostomy.')

# ---- arteries
add('arch', 'Aortic arch', A, ARTERY, 'Only its top lies in this scan. Its branches supply the neck, head and arms.',
    'Check the origin and order of the branches before an endovascular procedure.')
add('bct', 'Brachiocephalic trunk', A, ARTERY, 'The first and largest branch of the arch. It divides behind the right sternoclavicular joint into the right common carotid and right subclavian arteries.',
    'In this patient it shares its origin with the left common carotid artery. This common variant is often called a bovine arch and is found in roughly 13% of people.')
pair('cca', 'common carotid artery', A, ARTERY, 'Runs up in the carotid sheath, medial to the internal jugular vein, with the vagus nerve behind and between them. It usually divides near the upper edge of the thyroid cartilage, at C3–C4.',
     'Its medial edge separates the central compartment (level VI) from the lateral neck. Contact between tumor and artery of 270° or more suggests encasement.')
pair('ica', 'internal carotid artery', A, ARTERY, 'Begins with a widening, the carotid bulb, and usually lies behind and lateral to the external carotid artery at first. It has no branches in the neck and enters the carotid canal of the skull base.',
     'Measure stenosis against the normal artery beyond the bulb (NASCET); 70–99% counts as severe. Dissection typically starts above the bulb and shows a crescent in the wall or a tapering lumen.')
pair('eca', 'external carotid artery', A, ARTERY, 'Lies in front of the internal carotid artery at first and gives branches to the thyroid, tongue, face and scalp. It ends in the parotid gland as the maxillary and superficial temporal arteries.',
     'Branches in the neck identify it. A paraganglioma in the bifurcation (carotid body tumor) enhances strongly and pushes the two arteries apart.')
pair('sta', 'superior thyroid artery', A, ARTERY, 'Usually the first branch of the external carotid artery. It turns down to the upper pole of the thyroid.',
     'It is the main supply of the upper pole and a target in embolization for bleeding after thyroid surgery.')
pair('linga', 'lingual artery', A, ARTERY, 'Leaves the external carotid artery near the greater horn of the hyoid and passes deep to the hyoglossus into the tongue.',
     'Report when a tongue tumor reaches the artery on both sides, because at least one must be kept to save tongue tissue.')
pair('faca', 'facial artery', A, ARTERY, 'Loops over or through the submandibular gland, then crosses the lower edge of the mandible in front of the masseter.',
     'It can share a common trunk with the lingual artery. Its course matters for submental and buccal flaps.')
pair('va', 'vertebral artery', A, ARTERY, 'The first branch of the subclavian artery. It usually enters the transverse foramen at C6, runs up through the foramina to C1 and passes through the dura at the foramen magnum.',
     'The two sides often differ in size, and the left is more often larger. Fractures through a transverse foramen and dislocations require CT angiography.')
pair('sca', 'subclavian artery', A, ARTERY, 'Passes behind the anterior scalene muscle and over the first rib, where it becomes the axillary artery. On the left it arises directly from the arch.',
     'A stenosis before the vertebral origin can cause subclavian steal. An aberrant right subclavian artery passes behind the esophagus; the right laryngeal nerve is then non-recurrent.')
pair('tct', 'thyrocervical trunk & branches', A, ARTERY, 'A short trunk from the first part of the subclavian artery. Its inferior thyroid branch arches behind the carotid artery to the lower pole of the thyroid.',
     'The inferior thyroid artery usually supplies the parathyroid glands. A parathyroid adenoma may show an enlarged feeding branch.')

# ---- veins
pair('ijv', 'internal jugular vein', V, VEIN, 'Runs from the jugular foramen to the subclavian vein, lateral to the carotid artery. Most deep cervical nodes lie along it.',
     'The two sides often differ in size; the right is more often larger. Mixing of blood can imitate thrombus. A true thrombus persists in the venous phase and often widens the vein.')
pair('ejv', 'external jugular vein', V, VEIN, 'Forms near the angle of the mandible, crosses the outer surface of the sternocleidomastoid and enters the subclavian vein.',
     'It lies directly under the platysma. Do not mistake it for a superficial node on a single slice: scroll to see that it continues.')
pair('ajv', 'anterior jugular vein', V, VEIN, 'A small superficial vein near the midline in front of the strap muscles. It joins the external jugular or subclavian vein.',
     'Variable and often asymmetric. It matters in tracheostomy.')
pair('facv', 'facial vein', V, VEIN, 'Crosses the submandibular gland on its outer side, usually joins the anterior branch of the retromandibular vein and drains into the internal jugular vein. In this person the left one joins the external jugular vein instead.',
     'It helps in the submandibular space: a mass inside the gland lies deep to the vein, while a node lies beside it.')
pair('rmv', 'retromandibular vein', V, VEIN, 'Runs down inside the parotid gland behind the mandible.',
     'It stands in for the facial nerve, which CT does not show. Say whether a parotid mass lies superficial or deep to it.')
pair('bcv', 'brachiocephalic vein', V, VEIN, 'Formed behind the sternoclavicular joint by the internal jugular and subclavian veins. The left vein crosses in front of the arch branches.',
     'Very dense contrast from the injected arm causes streaks that can hide nodes. In this scan the injection was on the left. A high left vein is at risk in tracheostomy.')
pair('scv', 'subclavian vein', V, VEIN, 'Runs in front of the anterior scalene muscle, between the clavicle and the first rib; the artery runs behind the muscle.',
     'Narrowing between clavicle and first rib causes venous thoracic outlet syndrome. Contrast in many small shoulder veins, as on the left here, may only reflect arm position or a fast injection.')

# ---- lymph node levels, painted on the fat between the labeled organs
NODES = 'Fat about −100 HU; normal nodes enhance evenly to about 80–110 HU'
add('n1a', 'Level IA: submental', N, NODES, 'Between the front bellies of both digastric muscles, below the mylohyoid and above the hyoid. Drains the lower lip, chin, floor of the mouth and tip of the tongue.',
    'Reactive nodes are common because of the teeth. Nodes over 10 mm in the short axis are usually called enlarged, but shape and necrosis matter more than size alone.')
pair('n1b', 'level IB: submandibular', N, NODES, 'Lateral to the front belly of the digastric and in front of the back edge of the submandibular gland, below the mylohyoid and above the hyoid. Drains the oral cavity, face and gland.',
     'Common site of spread from oral cavity cancer. The nodes lie outside the gland; there are no nodes within it.')
pair('n2a', 'level IIA: upper jugular', N, NODES, 'From the skull base to the lower edge of the hyoid, in front of, beside, or touching the internal jugular vein. It contains the jugulodigastric node.',
     'The usual first station for the oropharynx. The jugulodigastric node is often the largest normal node, and a short axis of 11 mm is a common limit, against 10 mm elsewhere. A cystic node here suggests HPV-related or papillary thyroid cancer.')
pair('n2b', 'level IIB: upper jugular, posterior', N, NODES, 'Behind the internal jugular vein and separated from it by fat, from the skull base to the lower edge of the hyoid. The accessory nerve crosses here.',
     'Often involved in nasopharyngeal cancer. Surgeons may leave it when IIA is clear, to protect the accessory nerve.')
pair('n3', 'level III: middle jugular', N, NODES, 'Along the internal jugular vein from the lower edge of the hyoid to the lower edge of the cricoid, in front of the back edge of the sternocleidomastoid.',
     'Drains the larynx, hypopharynx, oropharynx and thyroid. Small calcifications, cystic change or bright enhancement in a node suggest papillary thyroid cancer.')
pair('n4', 'level IV: lower jugular', N, NODES, 'Along the internal jugular vein from the lower edge of the cricoid to the clavicle, lateral to the common carotid artery.',
     'An enlarged node on the left (Virchow node) may come from a cancer in the abdomen or chest. The thoracic duct ends on this side; surgical injury causes a chyle leak.')
pair('n5a', 'level VA: upper posterior triangle', N, NODES, 'Behind the sternocleidomastoid and in front of the trapezius, above the lower edge of the cricoid. The accessory nerve runs through it.',
     'Typical for nasopharyngeal and skin cancer, lymphoma and tuberculosis. Isolated disease here is unusual for cancer of the mouth or larynx.')
pair('n5b', 'level VB: lower posterior triangle', N, NODES, 'Behind the sternocleidomastoid and in front of the trapezius, from the lower edge of the cricoid to the clavicle. It contains the transverse cervical vessels.',
     'Nodes here often come from the thyroid, lung, breast or esophagus. Include the lung apices in the search.')
pair('node', 'level II lymph node (normal)', N, 'Enhances evenly, about 80–110 HU, less than the veins', 'An oval node beside the internal jugular vein below the back belly of the digastric. This is the usual place of the jugulodigastric node.',
     'Signs of metastasis are central necrosis, a round shape, a ragged border and a short axis above 11 mm here. Scroll up and down to tell a node from a vein: a vein continues.')
add('n6', 'Level VI: central compartment', N, NODES, 'Between the two common carotid arteries, from the lower edge of the hyoid to the top of the sternum. It includes the prelaryngeal, pretracheal and paratracheal nodes.',
    'First station for thyroid cancer. Small nodes behind the thyroid are hard to see with ultrasound, so CT adds information. A parathyroid adenoma may also lie here.')
add('n7', 'Level VII: superior mediastinum', N, NODES, 'Continues level VI below the top of the sternum, between the carotid arteries, down to the brachiocephalic vessels.',
    'Look here in thyroid cancer and in cancer of the lower larynx or esophagus. Neck ultrasound cannot see this region well.')

# ---- fat spaces
pair('pps', 'parapharyngeal space', S, FAT, 'A triangle of fat between the pharynx, the pterygoid muscles, the parotid gland and the carotid sheath, from the skull base to the hyoid.',
     'The direction in which the fat is pushed shows where a mass started: a deep parotid mass pushes it medially, a mucosal mass laterally, a masticator mass backward and a carotid space mass forward.')
add('rps', 'Retropharyngeal space', S, 'A thin layer of fat, about −100 HU', 'Lies between the pharynx and the prevertebral muscles. Together with the danger space behind it, it connects the neck with the mediastinum.',
    'Fluid without a wall is usually edema; a bulging collection with a rim suggests an abscess. On sagittal CT in adults the soft tissue in front of the spine is normally no thicker than about 6 mm at C2 and 18 mm at C6.')
pair('buc', 'buccal & masticator fat', S, FAT, 'Fat between the chewing muscles, the mandible and the cheek. The parotid duct crosses it at the front edge of the masseter.',
     'Infection from the lower molars often spreads here first. Loss of the fat may be the earliest CT sign.')

# ---- muscles
pair('scm', 'sternocleidomastoid muscle', M, MUSCLE, 'Runs from the mastoid to the sternum and clavicle. Its back edge separates the jugular node levels from the posterior triangle.',
     'A second branchial cleft cyst typically lies at its front edge, lateral to the carotid vessels and behind the submandibular gland. In an adult, exclude a cystic metastasis.')
pair('trap', 'trapezius muscle', M, MUSCLE, 'The large superficial muscle at the back of the neck. Its front edge forms the back border of the posterior triangle.',
     'Wasting on one side suggests damage to the accessory nerve, often after neck surgery. The levator scapulae then may enlarge and imitate a mass.')
pair('lev', 'levator scapulae muscle', M, MUSCLE, 'Runs from the transverse processes of C1–C4 to the upper corner of the scapula. It forms part of the floor of the posterior triangle.',
     'It may enlarge when the trapezius is paralyzed and be felt as a mass.')
pair('asc', 'anterior scalene muscle', M, MUSCLE, 'Runs from C3–C6 to the first rib. The phrenic nerve lies on its front. The subclavian vein passes in front of it and the artery behind it.',
     'The brachial plexus leaves between the anterior and middle scalene, so this muscle is the guide to finding it.')
pair('msc', 'middle scalene muscle', M, MUSCLE, 'The largest scalene muscle, inserting on the first rib behind the groove for the subclavian artery.',
     'The roots of the brachial plexus appear as small dots between it and the anterior scalene. Fat around them should be clear.')
pair('psc', 'posterior scalene muscle', M, MUSCLE, 'The smallest scalene muscle, inserting on the second rib. It often blends with the middle scalene.',
     'It helps to identify the second rib in the thoracic inlet.')
pair('strap', 'strap muscles', M, MUSCLE, 'Sternohyoid, sternothyroid and omohyoid: thin muscles in front of the thyroid and larynx that pull the hyoid and larynx down. They are drawn together here.',
     'Clear extension of thyroid cancer into these muscles raises the stage (T3b). Their asymmetry after surgery is common.')
pair('thyh', 'thyrohyoid muscle', M, MUSCLE, 'A short muscle from the thyroid cartilage to the hyoid. The membrane beneath it is pierced by the superior laryngeal vessels and nerve.',
     'An external laryngocele passes through this membrane and appears as an air- or fluid-filled sac beside the hyoid.')
pair('dig', 'digastric muscle', M, MUSCLE, 'The front belly runs from the chin to the hyoid; the back belly runs from the mastoid to the hyoid and crosses in front of the carotid vessels. Only the front belly is labeled here.',
     'The front bellies mark the border between levels IA and IB. Wasting of one front belly suggests damage to the mandibular nerve.')
add('mylo', 'Mylohyoid', M, MUSCLE, 'The mylohyoid is a muscular sling between both sides of the mandible. It separates the sublingual space above from the submandibular space below; the geniohyoid lies on top of it.',
    'Infection from the second and third lower molars starts below this muscle, because their roots reach below its attachment. Infection on both sides (Ludwig angina) can quickly close the airway.')
pair('plat', 'platysma', M, MUSCLE, 'A very thin sheet of muscle in the subcutaneous fat, from the chest to the lower face.',
     'Thickening together with streaky fat suggests cellulitis or radiotherapy. In neck trauma, a wound through the platysma counts as penetrating.')
pair('mass', 'masseter muscle', M, MUSCLE, 'Covers the outer surface of the mandibular ramus.',
     'Enlargement on both sides usually comes from clenching the teeth. An enlarged muscle beside a decayed molar suggests infection.')
pair('mpt', 'medial pterygoid muscle', M, MUSCLE, 'Lies on the inner surface of the mandibular ramus, opposite the masseter.',
     'Its medial surface borders the parapharyngeal fat. Invasion by an oropharyngeal cancer causes trismus.')
pair('lpt', 'lateral pterygoid muscle', M, MUSCLE, 'Runs almost horizontally from the pterygoid plate to the neck and joint of the mandible.',
     'Check it when a tumor may spread along the mandibular nerve to the oval foramen.')
pair('tem', 'temporalis muscle', M, MUSCLE, 'Fills the temporal fossa and inserts on the coronoid process of the mandible. Only its lower end lies in this scan.',
     'Wasting of all chewing muscles on one side suggests a lesion of the mandibular nerve.')
pair('prev', 'longus colli muscle', M, MUSCLE, 'Lies directly in front of the vertebrae from C1 to T3, medial to and below the longus capitis. The border between the two is approximate.',
     'Calcification in front of C1–C2 with fluid in the retropharyngeal space suggests acute calcific tendinitis of the longus colli, which imitates an abscess.')
pair('deep', 'other deep neck & back muscles', M, MUSCLE, 'The longissimus and iliocostalis, and lower down all deep back muscles, where the planes between them are not visible on this scan.',
     'Fatty change is common with age and after whiplash or posterior surgery.')
pair('pec', 'other shoulder muscles', M, MUSCLE, 'Parts of the rhomboid, deltoid, subclavius and shoulder blade muscles that cannot be separated reliably on this scan.',
     'Compare both sides for swelling, and look for nodes in the fat below the pectoral muscles.')

# ---- nervous system
add('cord', 'Spinal cord', C, 'About 30–50 HU, only slightly denser than the fluid around it', 'Lies in the middle of the spinal canal. It is widest at about C5–C6, where the nerves for the arms arise.',
    'CT shows the cord poorly. Suspected cord compression, contusion or infection needs MRI.')
add('canal', 'Spinal canal around the cord', C, 'Mostly CSF, about 0–20 HU', 'The dural sac with CSF and, near the bone, epidural fat and veins. Epidural veins enhance on this scan.',
    'A front-to-back diameter below about 10 mm suggests stenosis. Look for dense disc material or blood in front of the cord.')
add('brain', 'Brainstem & cerebellum', C, 'About 30–45 HU', 'The lower brainstem and cerebellum lie at the top of this scan. The medulla becomes the spinal cord at the foramen magnum.',
    'The cerebellar tonsils normally end no more than about 5 mm below the foramen magnum.')

# ---- spine
BODY = {1: ('Atlas (C1)', 'A ring without a body or a spinous process. Its front arch lies just in front of the dens.', 'In adults the gap between the front arch and the dens should not exceed 3 mm. A burst (Jefferson) fracture spreads the lateral masses outward.'),
        2: ('Axis (C2)', 'Its dens projects up into the ring of C1 and is held by the transverse ligament.', 'Fractures through the base of the dens (type II) often fail to heal. A fracture through both sides of the arch is called a hangman fracture.')}
for i in range(1, 8):
    en, tip, path = BODY.get(i, (f'C{i} vertebra', f'A typical cervical vertebra with uncinate processes on the upper edge of the body and a transverse foramen on each side.', 'Check four lines on the sagittal image: the front and back of the bodies, the laminae and the tips of the spinous processes. They should form smooth curves.'))
    if i == 7:
        tip, path = 'Has the most prominent spinous process. Its transverse foramen is small and usually does not contain the vertebral artery.', 'A cervical rib arises here in under 1% of people and can compress the brachial plexus or the subclavian artery.'
    elif i == 6:
        tip = 'The vertebral artery usually enters its transverse foramen. The cricoid cartilage lies at about this level.'
    add(f'c{i}', en, B, BONE, tip, path)
for i in range(1, 5):
    add(f't{i}', f'T{i} vertebra', B, BONE, f'Thoracic vertebra; the {["first", "second", "third", "fourth"][i - 1]} rib joins it on each side.',
        'Count from C2 downward when naming levels. The shoulders cause streaks at the junction of the neck and chest, so use the sagittal bone images.')
add('disc', 'Intervertebral discs', B, 'About 70–120 HU', 'The first disc lies between C2 and C3. A cervical nerve root leaves above the vertebra of the same number; C8 leaves between C7 and T1.',
    'Mild narrowing and bony spurs are common with age, and are present here in the lower neck. A disc space that is widened in front after trauma suggests a ligament injury.')

# ---- other bones and chest
add('mand', 'Mandible, body', O, BONE, 'The body carries the teeth. The canal for the inferior alveolar nerve runs inside. The front of the bone above the chin was removed from this scan.',
    'The mandible often breaks in two places, so look for a second fracture. Check the cortex next to a mouth cancer for erosion.')
add('teeth', 'Teeth', O, 'Enamel above 2000 HU; use the bone window', 'Only the back teeth are visible; the front of the face was removed from the public images to protect privacy.',
    'Look for dark areas around the roots: a dental abscess is a common cause of infection in the floor of the mouth.')
add('skull', 'Skull base & maxilla', O, BONE, 'Occipital, temporal and sphenoid bones with the upper jaw, drawn together. The jugular foramen and carotid canal lie behind and medial to the styloid process.',
    'Follow the cranial nerve openings in cancer of the nasopharynx or parotid gland. An unusually wide or eroded jugular foramen suggests a paraganglioma or schwannoma.')
pair('sty', 'styloid process', O, BONE, 'A thin spike below the temporal bone. It separates the parapharyngeal fat in front from the carotid sheath behind.',
     'A length above about 30 mm, together with pain on swallowing or turning the head, suggests Eagle syndrome.')
pair('clav', 'clavicle', O, BONE, 'Joins the sternum at the medial end. It marks the lower limit of the neck for node levels.',
     'Backward dislocation at the sternoclavicular joint can injure the vessels and airway behind it.')
add('stern', 'Manubrium', O, BONE, 'The upper part of the sternum. Its upper edge, the suprasternal notch, is the border between node levels VI and VII.',
    'Look for retrosternal extension of a goiter behind it.')
pair('scap', 'scapula', O, BONE, 'Only the upper and medial parts lie in this scan.',
     'Fractures need strong force; look for injuries of the chest wall and lung.')
for i, w in ((1, 'first'), (2, 'second'), (3, 'third')):
    pair(f'rib{i}', f'{w} rib', O, BONE, {1: 'Short, flat and strongly curved. The anterior scalene inserts between the grooves for the subclavian vein and artery.',
                                        2: 'Longer than the first rib. The posterior scalene inserts on it.', 3: 'Follow it from the spine forward; each rib slopes down.'}[i],
         'Compare the two sides on the bone window. A mass at the lung apex may destroy the back parts of the upper ribs.')
pair('lung', 'lung apex', O, '−700 to −900 HU; use the lung window', 'The top of the upper lobe, which rises above the medial end of the clavicle into the base of the neck, behind the subclavian artery. It has no visible border with the rest of the lobe; the label ends at a plane from the upper edge of the medial clavicles to the backs of the third ribs.',
     'Always check the apices in the lung window. A Pancoast tumor here can cause arm pain and Horner syndrome.')

# ---- parts added in the second pass (neck_parts.py)
SOFT = 'Soft tissue about 40–80 HU'
AIRY = 'Air, about −1000 HU'
add('npw', 'Nasopharyngeal wall & mucosa', P, WALL, 'The enhancing lining of the nasopharynx with the adenoid tissue in the roof. The paired longus capitis muscles lie behind it.',
    'The lining should form a thin, even, enhancing line. Suspect a tumor when it is thick on one side or when the fat beside it is lost.')
pair('tvp', 'palatal muscles & auditory tube', P, SOFT, 'The levator and tensor veli palatini with the cartilage end of the auditory tube (torus tubarius), between the nasopharynx and the parapharyngeal fat.',
     'A tumor that blocks the tube causes fluid in the middle ear and mastoid on the same side.')
pair('opw', 'lateral pharyngeal wall', P, WALL, 'The side wall of the oropharynx: mucosa, the superior and middle constrictors, and the muscles of the tonsillar pillars.',
     'Compare both sides. The fat outside the constrictor is the first place where a tonsil tumor or abscess leaves the pharynx.')
add('tbase', 'Tongue base & lingual tonsil', P, WALL, 'The back third of the tongue, behind the circumvallate papillae. It belongs to the oropharynx and is covered by lymphoid tissue. The front border drawn here is approximate.',
    'Lymphoid tissue is often lumpy and slightly uneven. Growth into the deep tongue muscles suggests cancer; a hidden primary tumor is often found here or in the tonsil.')
pair('fcord', 'false vocal cord', P, 'Soft tissue mixed with fat', 'The vestibular fold, above the true cord and the laryngeal ventricle. The ventricle is closed in this scan, so the lower border is approximate.',
     'Fat beside the cord at this level tells you that you are above the true cord. A tumor that crosses the ventricle to the true cord is called transglottic.')
add('pcri', 'Postcricoid region', P, WALL, 'The front wall of the hypopharynx, behind the arytenoids and the cricoid plate, down to the start of the esophagus.',
    'The walls touch at rest, so a small tumor is easy to miss. Look for loss of the fat lines and for thickening on one side.')

pair('hyh', 'greater horn of the hyoid', L, BONE, 'Points backward from the body of the hyoid. The lingual artery passes just above it.',
     'The joint between horn and body may stay open in adults; its smooth edges distinguish it from a fracture.')
for s, name in (('right', 'Right'), ('left', 'Left')):
    add(f'thyc_{s}', f'{name} thyroid cartilage plate', L, CART, 'One of two plates that meet in front at the laryngeal prominence. The vocal cords attach to the inner surface near the midline.',
        'Ossification is patchy and often uneven, so a gap alone does not prove invasion. Tumor on the outer side of the cartilage is a much more reliable sign.')
pair('thsh', 'upper horn of the thyroid cartilage', L, CART, 'Rises from the back edge of the plate toward the greater horn of the hyoid.',
     'It can stand apart from the plate or break after strangulation. Compare its position with the other side.')
pair('thih', 'lower horn of the thyroid cartilage', L, CART, 'Descends from the back edge of the plate and forms the cricothyroid joint with the side of the cricoid.',
     'The recurrent laryngeal nerve enters the larynx just behind this joint, so it is a landmark in thyroid surgery.')
add('cricl', 'Cricoid plate (lamina)', L, CART, 'The high back part of the cricoid ring. The arytenoids sit on its upper edge, so it appears on the same slices as the vocal cords.',
    'A slice that shows the complete ring lies below the cords, in the subglottis.')

pair('pard', 'parotid gland, deep lobe', G, 'Contains fat, so usually lower than muscle', 'The part medial to the plane of the facial nerve, estimated here from the retromandibular vein and the ramus. It reaches the parapharyngeal fat.',
     'A deep-lobe tumor pushes the parapharyngeal fat medially and may pass between the styloid process and the mandible.')

pair('bulb', 'carotid bifurcation & bulb', A, ARTERY, 'Where the common carotid artery divides, with the widened first part of the internal carotid artery. The carotid body lies in the fork.',
     'Plaque forms here first. Measure stenosis against the normal internal carotid artery above the bulb. A strongly enhancing mass that spreads the fork suggests a paraganglioma.')
pair('maxa', 'maxillary artery', A, ARTERY, 'The larger end branch of the external carotid artery. It passes behind the neck of the mandible and beside the lateral pterygoid muscle.',
     'Its middle meningeal branch enters the skull through the foramen spinosum. It is a common target for embolization of nosebleeds.')
pair('occa', 'occipital artery', A, ARTERY, 'Runs backward from the external carotid artery, medial to the mastoid process, to the back of the scalp. Only a short part is labeled.',
     'It often enlarges when it feeds a dural arteriovenous fistula.')
add('bas', 'Basilar artery', A, ARTERY, 'Formed by the two vertebral arteries at the lower edge of the pons. Only its first part lies in this scan.',
    'In a drowsy patient check that it is filled with contrast; an occlusion is easy to miss.')
add('pica_left', 'Left posterior inferior cerebellar artery', A, ARTERY, 'Usually the last large branch of the vertebral artery. It loops around the medulla to the lower cerebellum.',
    'Blockage of this artery or of the vertebral artery causes the lateral medullary syndrome.')
pair('axa', 'axillary artery', A, ARTERY, 'Continues the subclavian artery from the outer edge of the first rib.',
     'Check it after a shoulder dislocation or a fracture of the upper humerus.')
add('phv_left', 'Left pharyngeal & lingual veins', V, VEIN, 'Veins from the pharynx and tongue that run down beside the pharynx and open into the internal jugular vein. The two could not be separated here.',
    'Such veins vary a lot between people. Follow them over several slices, so that they are not mistaken for nodes.')
pair('axv', 'axillary vein', V, VEIN, 'Lies in front of and below the axillary artery and becomes the subclavian vein at the outer edge of the first rib. In this scan the left side holds dense contrast and the right side almost none.',
     'Poor filling on the side that was not injected is normal and is not a sign of a clot.')
add('tcv_left', 'Left neck & shoulder veins with dense contrast', V, 'Above 500 HU from the injected arm', 'Superficial and deep veins between the shoulder and the subclavian vein, filled backward from the injected left arm.',
    'Backward filling is common after a fast injection. Many wide side branches can also mean a narrowed central vein, so follow the subclavian and brachiocephalic veins.')

pair('csp', 'carotid space', S, FAT, 'The sheath around the internal carotid artery and internal jugular vein above the hyoid, with cranial nerves IX to XII and the sympathetic chain.',
     'A mass here pushes the parapharyngeal fat forward. Paragangliomas enhance strongly; schwannomas usually enhance less.')
pair('teg', 'tracheoesophageal groove', S, FAT, 'The fat between trachea, esophagus and thyroid. The recurrent laryngeal nerve runs in or near it, and parathyroid glands and level VI nodes lie beside it.',
     'When a vocal cord is paralyzed, follow this groove down into the chest; on the left as far as the aortic arch.')

pair('spl', 'splenius & semispinalis capitis', M, MUSCLE, 'The long outer muscles of the back of the neck, under the trapezius. The splenius reaches the mastoid and the semispinalis the occipital bone. They are drawn together because the plane between them is not visible at every level.',
     'Fatty change is common with age and after surgery from behind.')
pair('smc', 'semispinalis cervicis & multifidus', M, MUSCLE, 'The deep muscles beside the spinous processes and laminae. The semispinalis cervicis inserts mainly on the spinous process of C2.',
     'An abscess after an injection or from a facet joint infection often lies here.')
pair('oci', 'inferior oblique muscle of the head', M, MUSCLE, 'Runs from the spinous process of C2 to the transverse process of C1 and turns the head. It forms the lower border of the suboccipital triangle.',
     'The greater occipital nerve curves around its lower edge; the vertebral artery lies above it on the arch of C1.')
pair('rcp', 'rectus capitis posterior major muscle', M, MUSCLE, 'Runs from the spinous process of C2 to the occipital bone and forms the medial border of the suboccipital triangle.',
     'Compare its bulk on both sides. Loss of muscle here is seen in some people with long-lasting neck pain or headache.')
pair('lcap', 'longus capitis muscle', M, MUSCLE, 'Runs from the transverse processes of C3–C6 to the skull base in front of the foramen magnum. High up it lies directly behind the nasopharynx.',
     'Two oval muscles behind the nasopharynx are normal. Cancer of the nasopharynx may grow into them.')
add('genh', 'Geniohyoid', M, MUSCLE, 'A paired muscle beside the midline, from the chin to the hyoid, just above the mylohyoid.',
    'Loss of the fat plane between the paired muscles helps to show how far a tumor in the floor of the mouth has spread.')
pair('pmaj', 'pectoralis major muscle', M, MUSCLE, 'The large front muscle of the chest wall, from the clavicle, sternum and ribs to the humerus.',
     'A missing or small muscle on one side may be congenital (Poland syndrome) or follow surgery.')
pair('pmin', 'pectoralis minor muscle', M, MUSCLE, 'Lies behind the pectoralis major, from the third to fifth ribs to the coracoid process.',
     'It divides the axillary nodes into levels: I lateral, II behind and III medial to the muscle.')
pair('serr', 'serratus anterior muscle', M, MUSCLE, 'Wraps around the ribs and passes between the chest wall and the scapula to the medial border of the scapula.',
     'Damage to the long thoracic nerve makes it thin and lets the scapula stand out (winging).')
pair('subs', 'subscapularis muscle', M, MUSCLE, 'Fills the front surface of the scapula and faces the serratus anterior.',
     'It is part of the rotator cuff. Only its upper medial part lies in this scan.')
pair('sspin', 'supraspinatus muscle', M, MUSCLE, 'Lies above the spine of the scapula and passes under the acromion to the humerus. Only a part is visible. On the left, streaks from dense contrast hide its borders.',
     'Loss of bulk or fatty change suggests an old rotator cuff tear or a lesion of the suprascapular nerve.')
pair('subc', 'subclavius muscle', M, MUSCLE, 'A small muscle from the first rib to the underside of the clavicle, in front of the subclavian vein. On the left, dense contrast hides most of it.',
    'Between this muscle, the clavicle and the first rib the subclavian vein can be squeezed when the arm is raised.')
pair('intc', 'intercostal muscles', M, MUSCLE, 'Thin layers between the ribs, just outside the pleura.',
     'At the lung apex, loss of the fat outside the pleura next to a mass suggests growth into the chest wall.')

pair('plex', 'brachial plexus, interscalene part', C, 'Nerves about 40–60 HU in fat', 'The roots of C5 to T1 pass between the anterior and middle scalene muscles, together with the subclavian artery lower down. The label marks this gap; single nerves are not outlined.',
     'CT shows mainly the fat around the nerves. Use MRI when a tumor at the lung apex or a nerve injury is suspected.')
pair('cbl', 'cerebellar hemisphere', C, 'About 35–45 HU', 'The lower part of the cerebellum in the back of the skull. The vermis in the midline is divided between both sides here.',
     'Swelling after an infarct can close the fourth ventricle and press on the brainstem.')
add('pons', 'Pons', C, 'About 30–40 HU', 'The middle part of the brainstem, behind the clivus. Only its lower part lies in this scan, and its borders are approximate.',
    'Dark streaks between the petrous bones are an artifact and often hide the pons on CT.')
add('medu', 'Medulla oblongata', C, 'About 30–40 HU', 'Joins the pons to the spinal cord and becomes the cord at the foramen magnum. Its borders are approximate.',
    'Low cerebellar tonsils beside it crowd the foramen magnum, as in a Chiari malformation.')

for key, a, b in (('dc2', 'C2', 'C3'), ('dc3', 'C3', 'C4'), ('dc4', 'C4', 'C5'), ('dc5', 'C5', 'C6'), ('dc6', 'C6', 'C7'), ('dc7', 'C7', 'T1'), ('dt1', 'T1', 'T2'), ('dt2', 'T2', 'T3'), ('dt3', 'T3', 'T4')):
    root = 'C8' if a == 'C7' else b if a[0] == 'C' else a
    add(key, f'{a}–{b} disc', B, 'About 70–120 HU', f'The disc between {a} and {b}. The {root} nerve root leaves at this level.',
        'Disc wear and bony spurs are most common at C5–C6 and C6–C7. A disc space that is widened in front after trauma suggests a ligament injury.' if a[0] == 'C'
        else 'Symptomatic disc herniation is rare in the upper thoracic spine.')
add('c1a', 'C1, anterior arch', B, BONE, 'Lies in front of the dens. The joint space between the two is narrow and even.',
    'In adults a distance to the dens of more than about 3 mm suggests a torn transverse ligament.')
add('c1p', 'C1, posterior arch', B, BONE, 'The thin back part of the ring. The vertebral arteries cross its upper surface on both sides.',
    'A gap in the midline with smooth edges is usually congenital, not a fracture.')
pair('c1m', 'lateral mass of C1', B, BONE, 'Carries the occipital condyle above and rests on C2 below. The transverse process with its opening for the vertebral artery is included.',
     'If the lateral masses overhang C2 on both sides, look for a burst fracture (Jefferson fracture).')
add('dens', 'Dens of C2', B, BONE, 'The tooth-like process of C2 that the head turns around. It lies behind the anterior arch of C1.',
    'A break through its base (type II) is the most common dens fracture and heals poorly. A horizontal fracture is easiest to see on coronal and sagittal images.')

pair('ramus', 'mandibular ramus', O, BONE, 'The upright back part of the mandible with the coronoid process in front. The masseter covers it outside and the medial pterygoid inside.',
     'The inferior alveolar nerve enters on its inner side. Follow this canal when a tumor of the oral cavity or chewing muscles may spread along the nerve.')
pair('cond', 'mandibular condyle & neck', O, BONE, 'The rounded head that forms the jaw joint with the temporal bone. Its neck is thin.',
     'The neck is a common fracture site after a blow to the chin, sometimes on both sides.')
add('occ', 'Occipital bone & clivus', O, BONE, 'Forms the floor of the back of the skull and surrounds the foramen magnum. The clivus slopes upward in front of the brainstem.',
    'The clivus should have even marrow. A destructive lesion here suggests a metastasis, chordoma or spread from the nasopharynx.')
pair('temp', 'temporal bone', O, BONE, 'The lower part with the mastoid process, the ear canal and the canals for the carotid artery and jugular vein. Borders with neighboring bones are approximate.',
     'Use thin bone images for a fracture; check whether it crosses the ear canal, middle ear or carotid canal.')
pair('pter', 'pterygoid process', O, BONE, 'Two thin plates of the sphenoid bone behind the upper jaw. The chewing muscles named after it start here.',
     'All Le Fort fractures involve the pterygoid plates. Check them first in a face injury.')
add('maxb', 'Maxilla', O, BONE, 'The upper jaw with the back teeth and the walls of the maxillary sinuses. The front was removed from the public images.',
    'Look for an infected tooth root below a sinus that is filled on one side only.')
pair('zyg', 'zygomatic bone & arch', O, BONE, 'The cheekbone with the arch that joins it to the temporal bone. Only its lowest part lies in this scan.',
     'A depressed arch can press on the temporalis muscle and limit opening of the mouth.')
add('hpal', 'Hard palate', O, BONE, 'The bony plate between mouth and nose. Its back edge carries the soft palate.',
    'Cancer of the palate can spread along the greater palatine nerve to the pterygopalatine fossa. Compare the small canals on both sides.')
pair('mast', 'mastoid air cells', O, AIRY, 'Small air spaces behind the ear canal that connect with the middle ear.',
     'Fluid is a common incidental finding. Lost bony walls between the cells mean coalescent mastoiditis.')
pair('eac', 'external ear canal', O, AIRY, 'The air-filled canal from the outer ear to the eardrum.',
     'Soft tissue with bone erosion in an older person with diabetes suggests malignant otitis externa; it can also be cancer.')
pair('maxs', 'maxillary sinus', O, AIRY, 'The air space inside the upper jaw. Only its lower part lies in this scan.',
     'Some lining thickening is common. An air-fluid level supports acute sinusitis, or bleeding after an injury.')
pair('nose', 'nasal cavity', O, AIRY, 'The airway beside the nasal septum. It opens behind into the nasopharynx through the choana.',
     'A mass on one side that widens the sphenopalatine foramen in a teenage boy suggests a juvenile angiofibroma.')
pair('turb', 'inferior turbinate', O, 'Enhancing mucosa around a thin bone', 'The largest turbinate, on the side wall of the nasal cavity.',
     'One side is normally thicker than the other and this changes over hours (nasal cycle). Do not report it as a mass.')
pair('rib4', 'fourth rib', O, BONE, 'Only the back part lies in this scan.', 'Count ribs from the first rib downward, or from the vertebra to which they are joined.')
pair('delt', 'deltoid muscle', M, MUSCLE, 'The large muscle over the shoulder. Only its front part, which starts at the outer third of the clavicle, lies in this scan.',
     'Loss of bulk with an empty space under the skin suggests damage to the axillary nerve, for example after a shoulder dislocation.')
pair('upl', 'upper lobe of the lung', O, '−700 to −900 HU; use the lung window', 'The part below the lung apex and in front of the oblique fissure. The apex belongs to the same lobe. The scan ends at the level of the aortic arch, so only the upper part is shown.',
     'Old tuberculosis often leaves scars and calcified nodules here. Most lung cancers also arise in the upper lobes.')
pair('lol', 'lower lobe of the lung', O, '−700 to −900 HU; use the lung window', 'Lies behind the oblique fissure. Its top (superior segment) reaches surprisingly high, to about T3–T4, and appears at the back of the last slices.',
     'A lesion at the back of the chest at the level of the aortic arch may already lie in the lower lobe. Find the fissure in the lung window before you name the lobe.')
