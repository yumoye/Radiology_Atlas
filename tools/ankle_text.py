"""Names and teaching notes for the ankle MRI atlas. Structures are listed by system; k is the key used in the label map.

hu holds the signal on this sequence (T2-weighted turbo spin echo without fat suppression), since MRI has no Hounsfield units.
"""
SYSTEMS = {'Ligaments': '#ffc46b', 'Tendons': '#c49bff', 'Joints': '#4fd8d0', 'Vessels': '#ff6b78', 'Nerves': '#f2ec7a', 'Bones': '#c5ccd6',
           'Leg muscles': '#ff9d7a', 'Foot muscles': '#9ad48f', 'Joint fluid': '#7cc4ff', 'Fat & skin': '#a9b3a0'}
STRUCTURES = []
# the number of a structure in the working label volume made by ankle_segmentation/segment.py
KEYS = '''tib fib tal cal nav cub cun1 cun2 cun3 mt1 mt2 mt3 mt4 mt5 c_ank c_tn c_cc c_nc c_tmt fluid aitfl pitfl atfl ptfl cfl ddel sdel spr itcl cerv lpl
ta ehl edl tp fdl fhl pl pb per ach pla m_ehl m_edl m_fdl m_fhl m_pb sol edb abh qp fdb adm pfm atv ptv fibv gsv ssv tn kager st fat skin'''.split()
NUMBER = {k: i for i, k in enumerate(KEYS, 1)}


def add(k, en, sys, hu, tip, path):
    if k not in NUMBER:
        raise KeyError(k)
    STRUCTURES.append(dict(k=k, en=en, sys=sys, hu=hu, tip=tip, path=path))


L, T, J, V, N, B, LM, FM, F, S = SYSTEMS
MARROW = 'Bright fatty marrow inside a black cortex'
JOINT = 'Dark line between two bones: cartilage and the bone plates together'
LIG = 'Dark'
STRIPED = 'Striped: dark fibers with fat between them'
TEND = 'Black'
MUS = 'Dark gray, the reference tissue here (about 200)'
VES = 'Black where blood flows fast, bright where it flows slowly'
FAT = 'Bright: fat is not suppressed on this sequence'
# ---- ligaments
add('aitfl', 'Anterior tibiofibular ligament', L, LIG, 'Runs obliquely down from the front of the tibia to the lateral malleolus. With its partner at the back it holds the two bones together (the syndesmosis).',
    'Up to 12% of ankle sprains involve the syndesmosis. Follow the ligament over several axial slices: it is made of several bundles with fat between them, and gaps between bundles are not a tear.')
add('pitfl', 'Posterior tibiofibular ligament', L, LIG, 'The strong ligament at the back of the syndesmosis, just above the joint.',
    'It often stays whole and pulls off a piece of the tibia instead (posterior malleolus fracture). Do not mistake it for the posterior talofibular ligament, which lies lower and ends on the talus.')
add('atfl', 'Anterior talofibular ligament', L, LIG, 'A short flat band from the tip region of the lateral malleolus forward to the talus. It lies almost in the axial plane.',
    'The first ligament to tear in an inversion sprain; the calcaneofibular ligament follows, and the posterior talofibular ligament comes last. Look for it at the level where the inner side of the malleolus shows its hollow (malleolar fossa).')
add('ptfl', 'Posterior talofibular ligament', L, STRIPED, 'A strong fan from the hollow on the inner side of the lateral malleolus to the back of the talus.',
    'Stripes and uneven signal are normal here, because fat lies between the bundles. A tear is rare and usually means a severe injury or dislocation.')
add('cfl', 'Calcaneofibular ligament', L, LIG, 'Runs from the tip of the lateral malleolus back and down to the outer side of the calcaneus. The peroneal tendons lie directly on it.',
    'Only the part along the calcaneus is labeled. Its course is oblique, so every axial slice shows just a short piece. Fluid in the peroneal tendon sheath after a sprain can be an indirect sign of a tear.')
add('ddel', 'Deltoid ligament, deep part', L, STRIPED, 'Runs from the medial malleolus to the inner side of the talus. The posterior tibiotalar band is the thickest and strongest part of the deltoid.',
    'Its stripes are normal. Lost stripes with bright signal mean a sprain, but the stripes also fade with age. Published widths of the posterior tibiotalar band are 6 to 11 mm.')
add('sdel', 'Deltoid ligament, superficial part', L, LIG, 'A thin sheet that fans out from the medial malleolus to the navicular, the spring ligament and the calcaneus.',
    'Its bands blend with each other, so they share one label. Where it meets the spring ligament the border is approximate.')
add('spr', 'Spring ligament, superomedial part', L, LIG, 'Runs from the sustentaculum of the calcaneus to the navicular and carries the head of the talus. The posterior tibial tendon lies on its outer side.',
    'It is 2 to 5 mm thick. Check it whenever the posterior tibial tendon is abnormal: both fail together in adult flatfoot. The two deeper bands under the talar head are not labeled, because their borders are not clear on this scan.')
add('itcl', 'Interosseous talocalcaneal ligament', L, 'Dark, with fat beside it', 'The strong ligament in the tarsal canal, between talus and calcaneus.',
    'It is the main bond of the subtalar joint. The label is approximate, because fat and small vessels lie between its fibers.')
add('cerv', 'Cervical ligament', L, 'Dark to gray', 'Stands in the front part of the sinus tarsi and joins the neck of the talus to the calcaneus.',
    'Coronal images show it best. Bright signal around it instead of fat suggests an injury or sinus tarsi syndrome.')
add('lpl', 'Long plantar ligament', L, STRIPED, 'Runs from the underside of the calcaneus forward to the cuboid. The deep fibers in front are the short plantar ligament.',
    'It roofs the groove in which the peroneus longus tendon crosses the sole. Its origin at the calcaneus blends into bone and is not labeled.')
# ---- tendons
add('ta', 'Tibialis anterior tendon', T, 'Black in the leg, gray where it turns forward', 'The largest and innermost tendon in front of the ankle. It ends at the medial cuneiform and the base of the first metatarsal.',
    'It pulls the foot up. In front of the joint it is cut obliquely and looks gray here; check thickness and signal on more than one plane before calling it abnormal.')
add('ehl', 'Extensor hallucis longus tendon', T, 'Black in the leg, gray where it turns forward', 'Lies between the tibialis anterior and the long toe extensor.',
    'The front vessels lie just beside or under it. Its last part on the foot leaves the scan and is not labeled.')
add('edl', 'Extensor digitorum longus tendon', T, TEND, 'The outermost tendon in front of the ankle. It divides into four slips for the toes; the peroneus tertius lies at its outer side.',
    'Tendon slips and peroneus tertius could not be separated reliably and share this label.')
add('tp', 'Tibialis posterior tendon', T, TEND, 'The first and largest tendon behind the medial malleolus. It holds up the arch and ends mainly at the navicular.',
    'Its diameter is normally about twice that of the flexor digitorum longus beside it. Near the navicular it widens and turns gray, as on this scan; this is normal. Thickening, thinning to the size of its neighbor, or splitting above that level is not.')
add('fdl', 'Flexor digitorum longus tendon', T, TEND, 'The second tendon behind the medial malleolus. In the sole it crosses the flexor hallucis longus.',
    'Use it as the ruler for the posterior tibial tendon. The order from front to back: tibialis Posterior, flexor Digitorum, vessels and nerve, flexor Hallucis ("Tom, Dick and Harry").')
add('fhl', 'Flexor hallucis longus tendon', T, TEND, 'Lies in a groove at the back of the talus and then under the sustentaculum of the calcaneus.',
    'A little fluid in its sheath is common, because the sheath often connects with the ankle joint. Much fluid that stops at the back of the talus suggests posterior impingement or an os trigonum. The label ends where the tendon can no longer be told from its surroundings in the sole.')
add('per', 'Peroneal tendons at the lateral malleolus', T, TEND, 'Peroneus brevis and longus run together behind the lateral malleolus. Brevis lies in front, against the bone.',
    'On these slices the two tendons touch without a visible border, so they share one label. A boomerang-shaped brevis with the longus pushed into it suggests a split tear.')
add('pb', 'Peroneus brevis tendon', T, TEND, 'Passes above the peroneal tubercle of the calcaneus and ends at the base of the fifth metatarsal.',
    'Split tears start behind the lateral malleolus. After an inversion injury check its insertion for an avulsion fracture.')
add('pl', 'Peroneus longus tendon', T, TEND, 'Passes below the peroneal tubercle, turns under the cuboid and crosses the sole to the first metatarsal and medial cuneiform.',
    'At the turns its signal can rise without disease (magic angle). A small bone in the tendon beside the cuboid, the os peroneum, is a normal variant. The part that crosses the sole is not labeled.')
add('ach', 'Achilles tendon', T, TEND, 'The common tendon of gastrocnemius and soleus. Its front surface is flat or hollow on axial slices.',
    'The average thickness is 6 mm from front to back, more in tall people, men and with age. A round shape or a bulging front surface suggests tendinopathy, except where the soleus joins. Ruptures are most common 2 to 6 cm above the insertion.')
add('pla', 'Plantaris tendon', T, TEND, 'A thin tendon along the inner edge of the Achilles tendon.',
    'It is absent in about 7% of people. In a complete Achilles rupture it can stay whole and look like remaining fibers.')
# ---- joints
add('c_ank', 'Ankle joint: cartilage and joint space', J, JOINT, 'The narrow gaps between the talus and the two malleoli.',
    'Cartilage and the bright line of fluid cannot be separated at this resolution. The roof of the joint lies in the plane of the slices and has no label. Look for osteochondral lesions on the talar dome, on coronal and sagittal images with thin slices.')
add('c_tn', 'Talonavicular joint', J, JOINT, 'The ball-and-socket joint between the head of the talus and the navicular.',
    'Together with the calcaneocuboid joint it forms the transverse tarsal (Chopart) joint. Spurs at its upper edge can follow repeated capsule strain.')
add('c_cc', 'Calcaneocuboid joint', J, JOINT, 'The outer half of the transverse tarsal joint.',
    'Small avulsion fractures here are easy to miss after a sprain.')
add('c_nc', 'Naviculocuneiform joints', J, JOINT, 'The navicular meets all three cuneiforms.', 'One continuous joint space, so there is one label.')
add('c_tmt', 'Tarsometatarsal joints', J, JOINT, 'The bases of the metatarsals meet the cuneiforms and the cuboid (Lisfranc joint).',
    'The base of the second metatarsal sits deeper than its neighbors and locks the row. The Lisfranc ligament, from the medial cuneiform to the second metatarsal, is not labeled. An ankle scan shows this region only in part; image the foot if an injury is suspected.')
# ---- vessels and nerves
add('ptv', 'Posterior tibial vessels', V, VES, 'The artery and its companion veins in the tarsal tunnel, between the tendons of flexor digitorum longus and flexor hallucis longus.',
    'Artery and veins lie too close together for separate labels. Lower down the label follows the plantar vessels.')
add('atv', 'Anterior tibial and dorsalis pedis vessels', V, VES, 'Run in front of the tibia and over the back of the foot. The deep peroneal nerve lies beside them.',
    'The label includes the small nerve, which has no visible border of its own.')
add('fibv', 'Peroneal vessels', V, VES, 'Descend behind the tibia and fibula, near the membrane between them.', 'They become small near the joint. The label holds artery, veins and some fat between them.')
add('gsv', 'Great saphenous vein', V, VES, 'Runs in front of the medial malleolus under the skin.', 'A constant landmark for venous access. The saphenous nerve runs beside it and is not labeled.')
add('ssv', 'Small saphenous vein', V, VES, 'Runs behind the lateral malleolus under the skin.', 'The sural nerve runs beside it and is easily hurt by surgery on this side.')
add('tn', 'Tibial nerve and plantar nerves', N, 'Gray bundles in bright fat', 'The tibial nerve lies behind the vessels in the tarsal tunnel. It divides into the medial and the lateral plantar nerve.',
    'On this scan it already forms two bundles above the joint. In tarsal tunnel syndrome look for a ganglion, varicose veins, an extra muscle or bone that narrows the space. The assignment of the small bundles below the joint is probable, not certain.')
# ---- bones
add('tib', 'Tibia and medial malleolus', B, MARROW, 'Carries the weight on its lower end (plafond). The medial malleolus guides the inner side of the talus.',
    'Check the plafond, the back edge (posterior malleolus) and the malleolus for fracture lines and edema. Edema needs a sequence with fat suppression; this scan has none.')
add('fib', 'Fibula and lateral malleolus', B, MARROW, 'The lateral malleolus reaches lower than the medial one and guides the outer side of the talus.',
    'The groove at its back holds the peroneal tendons. A shallow or bulging groove favors dislocation of the tendons.')
add('tal', 'Talus', B, MARROW, 'Dome, neck and head. No muscle or tendon is attached to it, and most of its surface is cartilage.',
    'The blood supply is weak, so a fracture of the neck can lead to osteonecrosis. The dome is the common place of osteochondral lesions. A separate bone at its back is an os trigonum, a normal variant that can hurt.')
add('cal', 'Calcaneus', B, MARROW, 'The heel bone. Its shelf on the inner side (sustentaculum) carries the talus.',
    'Look at the anterior process after a sprain: its fracture is easy to miss. Edema with a dark line in runners is a stress fracture. The dark patch below the sinus tarsi here is dense bone in the slice, not a lesion.')
add('nav', 'Navicular', B, MARROW, 'Between the head of the talus and the cuneiforms. Its tuberosity on the inner side takes the posterior tibial tendon.',
    'An extra bone at the tuberosity (accessory navicular) is a variant that can hurt and goes along with disease of the tendon. Stress fractures run through the middle third.')
add('cub', 'Cuboid', B, MARROW, 'The outer bone of the midfoot. A groove on its underside holds the peroneus longus tendon.', 'It can be crushed between calcaneus and metatarsals when the forefoot is forced outward (nutcracker fracture).')
add('cun1', 'Medial cuneiform', B, MARROW, 'The largest cuneiform, behind the first metatarsal.', 'Tibialis anterior ends on its inner side. It can consist of two parts (bipartite), a variant that looks like a fracture.')
add('cun2', 'Intermediate cuneiform', B, MARROW, 'The smallest cuneiform, behind the second metatarsal.', 'It is shorter than its neighbors, which makes the recess for the second metatarsal.')
add('cun3', 'Lateral cuneiform', B, MARROW, 'Between the intermediate cuneiform and the cuboid.', 'It ends in front at the third metatarsal.')
for i, name, note in ((1, 'First', 'The strongest metatarsal. Peroneus longus and tibialis anterior reach its base.'), (2, 'Second', 'Its base is locked between the cuneiforms. Stress fractures are common in this bone.'),
                      (3, 'Third', 'Its shaft is another common place of stress fractures.'), (4, 'Fourth', 'Its base meets the cuboid.'),
                      (5, 'Fifth', 'The peroneus brevis ends at the tuberosity. An avulsion there heals well; a fracture at the junction with the shaft (Jones fracture) heals badly.')):
    add(f'mt{i}', f'{name} metatarsal, base', B, MARROW, 'Only the base lies in this scan.', note)
# ---- muscles
add('m_ehl', 'Extensor hallucis longus muscle', LM, MUS, 'Its lowest fibers reach the front of the ankle.', 'The border with the long toe extensor is visible on the upper slices as a thin line.')
add('m_edl', 'Extensor digitorum longus and peroneus tertius muscles', LM, MUS, 'Lie in front of the fibula.', 'The two muscles have no visible border here and share one label.')
add('m_fdl', 'Flexor digitorum longus muscle', LM, MUS, 'Lies behind the tibia. Its tendon runs along the inner edge.', 'The muscle ends above the ankle joint.')
add('m_fhl', 'Flexor hallucis longus muscle', LM, MUS, 'The muscle that reaches lowest behind the ankle, which helps to identify it.', 'Muscle fibers down to the joint are normal. If they reach far into the tarsal tunnel, think of a variant.')
add('m_pb', 'Peroneus brevis muscle', LM, MUS, 'Lies behind the fibula and in front of the peroneus longus tendon.',
    'Its fibers normally end near the lateral malleolus. A belly that reaches lower, or an extra peroneus quartus muscle (about 11% of ankles on MRI), crowds the groove.')
add('sol', 'Soleus muscle', LM, MUS, 'Joins the Achilles tendon from the front.', 'Its lowest fibers end about at the upper edge of the fat pad. A muscle that fills the fat pad is an accessory soleus.')
add('edb', 'Extensor digitorum brevis muscle', FM, MUS, 'The muscle on the back of the foot. It starts at the calcaneus in front of the sinus tarsi and includes the short extensor of the big toe.',
    'Shrinkage of this muscle alone points to the deep peroneal nerve.')
add('abh', 'Abductor hallucis muscle', FM, MUS, 'Along the inner edge of the foot. It covers the plantar nerves where they enter the sole.', 'The nerve to the abductor digiti minimi (Baxter nerve) passes between this muscle and the quadratus plantae.')
add('qp', 'Quadratus plantae muscle', FM, MUS, 'Lies on the calcaneus, deep to the flexor digitorum brevis, and pulls on the tendon of the long toe flexor.', 'Only the part with a clear border is labeled.')
add('fdb', 'Flexor digitorum brevis muscle', FM, MUS, 'The middle muscle of the sole, directly above the plantar fascia.', 'The plantar fascia is thin and lies at the lower edge of this scan, so it has no label.')
add('adm', 'Abductor digiti minimi muscle', FM, MUS, 'Along the outer edge of the foot.', 'Fatty change of this muscle alone is a sign of Baxter nerve compression, a cause of heel pain.')
add('pfm', 'Other muscles of the sole', FM, MUS, 'Short muscles of the big toe, interossei and deep parts of the sole near the edges of this scan.', 'They touch each other without a visible border and are cut off by the scan, so they share one label.')
# ---- fluid, fat, skin
add('fluid', 'Fluid in the posterior ankle recess', F, 'The brightest tissue on this scan', 'A small amount of joint fluid behind the talus.', 'A little fluid is normal. A distended recess in front and behind means an effusion.')
add('kager', 'Fat pad in front of the Achilles tendon (Kager)', S, FAT, 'Fills the space between the Achilles tendon and the deep flexor muscles.',
    'Dark strands or fluid in it go along with Achilles tendon disease or posterior impingement. The bursa between tendon and calcaneus is normally no more than 1 mm thick from front to back.')
add('st', 'Sinus tarsi', S, 'Bright fat with small dark ligaments and vessels', 'The space on the outer side between talus and calcaneus.',
    'Normal fat should be visible here. If scar or fluid replaces it, think of sinus tarsi syndrome. The front edge of the label is approximate.')
add('fat', 'Fat, fasciae and small vessels', S, FAT, 'Fat under the skin and between the tendons, together with thin fasciae, retinacula and small vessels.', 'Everything too small or without a clear border for a label of its own is included here.')
add('skin', 'Skin', S, 'Dark gray', 'The thin outer layer.', 'Drawn with an even thickness; the true thickness varies, and it is greatest at the heel.')
