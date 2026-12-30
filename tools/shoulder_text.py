"""Names and teaching notes for the shoulder MRI atlas. Structures are listed by system; k is the key used in the label map.

hu holds the signal on this sequence (3D gradient echo with fat suppression), since MRI has no Hounsfield units.
"""
SYSTEMS = {'Labrum & ligaments': '#ffc46b', 'Cartilage': '#4fd8d0', 'Tendons': '#c49bff', 'Vessels': '#ff6b78', 'Nerves': '#f2ec7a', 'Bones': '#c5ccd6',
           'Rotator cuff muscles': '#ff9d7a', 'Shoulder girdle muscles': '#9ad48f', 'Joint fluid & bursa': '#7cc4ff', 'Fat & skin': '#a9b3a0'}
STRUCTURES = []
# the number of a structure in the working label volume made by shoulder_segmentation/segment.py
KEYS = '''humerus scapula coracoid acromion spine clavicle c_hum c_gle lab_ant lab_post lab_sup lab_inf mghl fluid biceps_l sheath deltoid pmaj pmin
subclavius cbb trapezius ssp isp tmin subscap serratus ssp_t ssp_c isp_t sub_t sub_i del_t cal ccl acj triceps interval axa axv ceph nvb ssn axn
skin bursa dfat sfat'''.split()
NUMBER = {k: i for i, k in enumerate(KEYS, 1)}


def add(k, en, sys, hu, tip, path):
    if k not in NUMBER:
        raise KeyError(k)
    STRUCTURES.append(dict(k=k, en=en, sys=sys, hu=hu, tip=tip, path=path))


L, C, T, V, N, B, RC, SG, J, F = SYSTEMS
MARROW = 'Dark on this sequence: the fat signal of the marrow is suppressed, and cortical bone is dark on every sequence'
CART = 'Bright. Joint fluid is brighter still'
LAB = 'Gray, darker than cartilage and fluid'
LIG = 'Dark to intermediate'
TEND = 'Darker than muscle'
MUS = 'Intermediate, the reference tissue here (about 400)'
FAT = 'Dark on this sequence, because fat signal is suppressed'
FLUID = 'The brightest tissue on this scan'
MIX = 'Mixed: dark fat with gray bundles inside'

# ---- labrum and ligaments
add('lab_ant', 'Anterior labrum', L, LAB, 'The front of the fibrocartilage rim that deepens the glenoid. The middle and inferior glenohumeral ligaments meet the capsule here.',
    'Detachment of the lower front part is a Bankart lesion, the typical damage after anterior dislocation. Above the 3 o’clock position a gap can be normal: a sublabral foramen (pooled 13.5% of shoulders) or an absent labrum with a cordlike middle glenohumeral ligament (Buford complex, 3%). Here soft tissue continues along the front of the glenoid neck, so the inner limit of the label is approximate.')
add('lab_post', 'Posterior labrum', L, LAB, 'The back of the rim. The infraspinatus and the posterior capsule lie directly behind it.',
    'Look for a tear after a fall on the outstretched arm, posterior dislocation or a seizure. A cyst beside it can press on the suprascapular nerve; a cyst near the labrum should prompt a search for a tear.')
add('lab_sup', 'Superior labrum', L, LAB, 'The upper rim. The long head of the biceps arises here and from the supraglenoid tubercle.',
    'Site of SLAP tears. A smooth cleft that follows the glenoid edge toward the midline is often a normal sublabral recess; a cleft that is irregular, wide or runs outward into the labrum suggests a tear. The slices of this scan run nearly parallel to this part of the rim, so the label is approximate.')
add('lab_inf', 'Inferior labrum and inferior glenohumeral ligament origin', L, LAB, 'The lower rim and the thick capsule that starts from it. The inferior glenohumeral ligament hangs like a hammock below the head and is the main restraint to anterior dislocation when the arm is raised and turned outward.',
    'Check the glenoid end (Bankart lesion), the middle and the humeral end (HAGL lesion). Labrum and ligament have no border here and share one label.')
add('mghl', 'Middle glenohumeral ligament', L, LIG, 'A band in the front of the joint, between the labrum and the subscapularis. The fluid of this case outlines it.',
    'Its size varies a lot. In axial slices it can look like a torn piece of the labrum; follow it up and down to recognize a band.')
add('cal', 'Coracoacromial ligament', L, LIG, 'Runs from the coracoid to the front of the acromion and completes the arch above the rotator cuff.',
    'Thickening or a bony spur at its acromial end can narrow the space for the supraspinatus. It is thin and best followed on sagittal slices; the label is approximate.')
add('ccl', 'Coracoclavicular ligaments', L, 'Dark strands in dark fat', 'The conoid and trapezoid ligaments hold the clavicle to the coracoid and keep it from moving upward.',
    'In acromioclavicular injuries, disruption of these ligaments separates high-grade from low-grade injury. The normal distance between coracoid and clavicle is about 11 to 13 mm on radiographs. The two parts were not separated, and the outline is approximate.')
add('acj', 'Acromioclavicular joint', L, 'Mixed: a small cleft, disc and capsule', 'The small joint between the clavicle and the acromion. The label holds the joint space with its disc and capsule.',
    'Osteoarthritis is common and often painless. Capsule thickening and marrow edema at both ends fit pain better than osteophytes alone.')
add('interval', 'Rotator interval', L, 'Mixed: gray capsule and ligaments, with fluid', 'The triangular gap between supraspinatus and subscapularis, with its base at the coracoid. The coracohumeral and superior glenohumeral ligaments and the long biceps tendon run through it.',
    'In adhesive capsulitis look for a thick coracohumeral ligament (cutoffs of 3 to 4 mm are in use), loss of the fat under the coracoid and a thick capsule in the axillary recess (4 mm or more). Use the signs together, not one alone. The biceps tendon could not be traced separately inside this label.')
# ---- cartilage
add('c_hum', 'Cartilage of the humeral head', C, CART, 'Covers the part of the head that faces the glenoid. It is thicker in the center and thinner at the edge.',
    'Cartilage and fluid lie close together, so thin defects are easy to miss. The groove without cartilage at the back of the head, next to the cuff insertion, is the normal bare area.')
add('c_gle', 'Cartilage of the glenoid', C, CART, 'Covers the shallow socket. It is thinner in the center and thicker toward the rim.',
    'A small thin spot in the center is a normal variant (bare spot). It is drawn slightly thicker than it is, because one layer is close to the pixel size.')
# ---- tendons
add('ssp_t', 'Supraspinatus tendon', T, 'Gray here, not black: see the pitfall', 'Runs over the head to the front of the greater tuberosity. Its insertion is small: on average about 13 mm from front to back.',
    'The most often torn tendon of the cuff. Check the very front fibers, just behind the biceps groove, on sagittal and coronal slices. Where the tendon curves at about 55° to the main magnetic field, short echo times make it brighter (magic angle); a real tear is also bright on images with a long echo time.')
add('ssp_c', 'Supraspinatus, central tendon', T, TEND, 'The strong tendon inside the front part of the muscle. It points to the greater tuberosity.',
    'Use it to line up oblique coronal slices. When the tendon is torn and pulled back, the central tendon moves toward the glenoid with the muscle.')
add('isp_t', 'Infraspinatus tendon', T, TEND, 'Inserts on the greater tuberosity behind and partly beside the supraspinatus. Its insertion is larger, on average about 33 mm from front to back.',
    'The two tendons fuse near the bone, so a tear of the upper tuberosity often includes infraspinatus fibers. The border between them is approximate.')
add('sub_t', 'Subscapularis tendon', T, TEND, 'Crosses the front of the joint to the lesser tuberosity. Some fibers continue over the biceps groove.',
    'Tears start most often at the top and are easy to miss on coronal slices; look at axial and sagittal ones. A biceps tendon that has moved out of its groove toward the midline should always prompt a search for a tear here.')
add('sub_i', 'Subscapularis, tendons inside the muscle', T, TEND, 'Several tendons converge inside the muscle, which gives it a feathered look.',
    'These dark stripes with normal muscle between them are not scar or fatty change.')
add('biceps_l', 'Biceps, long head tendon', T, TEND, 'Lies in the groove between the two tuberosities. It arises from the supraglenoid tubercle and the superior labrum and crosses the joint before it enters the groove.',
    'An empty groove means a tear or dislocation. The part inside the joint could not be traced on this scan and has no label of its own.')
add('triceps', 'Triceps, long head origin', T, TEND, 'Arises from the infraglenoid tubercle and runs down between teres minor and teres major.',
    'It is the inner border of the quadrilateral space. Only the uppermost part is on this scan.')
add('del_t', 'Tendon strands in the deltoid', T, TEND, 'The middle part of the deltoid is multipennate: tendon strands from the acromion run down between its muscle bundles.',
    'In axial slices they are dark dots at regular distances, not vessels, calcifications or gas.')
# ---- vessels
add('axa', 'Axillary artery (probable)', V, 'Bright here because of inflowing blood', 'The bright vessel behind the pectoralis minor, inside the nerve bundle. It becomes the brachial artery below the teres major.',
    'After dislocation or a fracture of the humeral neck, check it for a narrowed or widened segment. It was named from its position and course; this scan has no sequence made for vessels.')
add('axv', 'Axillary vein (probable)', V, 'Intermediate', 'The wider, grayer tube beside the artery, on the side of the chest wall.',
    'Look for thrombus, and compare lymph nodes along it. It was named from its position and course, and its edge toward the chest is approximate.')
add('ceph', 'Cephalic vein', V, 'Intermediate', 'Runs in the groove between deltoid and pectoralis major, then dives below the clavicle to the axillary vein.',
    'It marks the deltopectoral groove, the usual way in for shoulder surgery. Only its last part is labeled.')
# ---- nerves
add('nvb', 'Brachial plexus around the axillary artery', N, MIX, 'The cords of the brachial plexus lie around the axillary artery, behind the pectoralis minor.',
    'After dislocation or fracture, check the fat around the bundle for blood. Single nerves are not separated here, and the outline is approximate.')
add('axn', 'Quadrilateral space: axillary nerve, posterior circumflex vessels', N, MIX, 'The gap between teres minor, teres major, the long head of the triceps and the neck of the humerus. The axillary nerve and posterior circumflex humeral artery pass through it.',
    'Edema or fatty change limited to teres minor, sometimes with the deltoid, points to this nerve. The label marks the fat with nerve and vessels, not the nerve alone; the scan ends before the lower border.')
add('ssn', 'Suprascapular nerve and vessels, spinoglenoid notch', N, MIX, 'The nerve passes the suprascapular notch, supplies the supraspinatus, then turns around the scapular spine at the spinoglenoid notch to the infraspinatus.',
    'Compression at the suprascapular notch affects both muscles; at the spinoglenoid notch only the infraspinatus. The usual cause is a cyst from a labral tear. The label marks the fat with nerve and vessels.')
# ---- bones
add('humerus', 'Humerus', B, MARROW, 'The head, the two tuberosities and the upper shaft. The greater tuberosity carries supraspinatus, infraspinatus and teres minor, the lesser one the subscapularis.',
    'A dent at the back and top of the head after dislocation is a Hill-Sachs lesion; look at the upper slices, at the level of the coracoid. The head flattens normally lower down. Gray areas in the shaft are usually red marrow.')
add('scapula', 'Scapula: glenoid, neck and body', B, MARROW, 'The glenoid is the socket. Its neck continues into the thin body between subscapularis and infraspinatus.',
    'After dislocation, measure bone loss at the front lower edge on a sagittal slice seen straight on. Loss of more than about 20 to 25% of the width is called critical; as little as 13.5% may already worsen results after soft tissue repair.')
add('coracoid', 'Coracoid process', B, MARROW, 'The hook in front of the glenoid. Pectoralis minor, coracobrachialis and the short head of the biceps attach to it, as do the ligaments to the acromion and clavicle.',
    'A fracture of its base can hide behind an acromioclavicular injury. The border with the glenoid neck is a division made for teaching.')
add('acromion', 'Acromion', B, MARROW, 'The outer end of the scapular spine, the roof above the supraspinatus.',
    'A growth center that stays separate after age 25 is an os acromiale; find it on the uppermost axial slices and do not take it for the acromioclavicular joint or a fracture. The gap between acromion and humeral head is normally at least about 7 mm on radiographs.')
add('spine', 'Scapular spine', B, MARROW, 'The ridge at the back of the scapula. It separates supraspinatus from infraspinatus and ends in the acromion.',
    'On sagittal slices it forms the Y with the body and the coracoid. The border with the acromion is a division made for teaching.')
add('clavicle', 'Clavicle', B, MARROW, 'Its outer end meets the acromion.', 'Marrow edema limited to the outer end fits osteolysis from heavy lifting or an injury. Only the outer part is on this scan.')
# ---- rotator cuff muscles
add('ssp', 'Supraspinatus muscle', RC, MUS, 'Fills the fossa above the scapular spine and starts lifting the arm outward.',
    'Judge its size and fat on the sagittal slice where spine and body form a Y. Goutallier grade 3 or more (at least as much fat as muscle) speaks against a good result of repair. Fat is suppressed here; use T1-weighted images for grading.')
add('isp', 'Infraspinatus muscle', RC, MUS, 'Fills the fossa below the spine and turns the arm outward.',
    'Edema or atrophy of this muscle alone, with an intact tendon, suggests nerve compression at the spinoglenoid notch.')
add('tmin', 'Teres minor muscle', RC, MUS, 'Lies below the infraspinatus and also turns the arm outward. The axillary nerve supplies it.',
    'Fatty change of teres minor alone is not rare; think of the axillary nerve. Its border with the infraspinatus is barely visible on this scan and was placed along the dark tendon strands.')
add('subscap', 'Subscapularis muscle', RC, MUS, 'Covers the front of the scapula and turns the arm inward. It is the largest muscle of the cuff.',
    'Fatty change that affects only the upper part fits an old tear of the upper tendon.')
# ---- other muscles
add('deltoid', 'Deltoid muscle', SG, MUS, 'Wraps the shoulder from the clavicle, acromion and scapular spine to the outer humerus.',
    'The thin curved dark lines in its lower part on axial slices are artifacts of this sequence, not septa or tears. Its border with the pectoralis major runs from the groove below the skin to the dark cleft behind the muscle and is approximate between these two points.')
add('pmaj', 'Pectoralis major muscle', SG, MUS, 'The large muscle of the front chest wall. It inserts beside the biceps groove, below this scan.',
    'Tears are typical of bench pressing and lie near the humeral insertion. A routine shoulder MRI may end above it, so extend the scan when a tear is suspected. The dark cleft behind its outer part separates the upper (clavicular) from the lower (sternal) part, which tears first in many injuries.')
add('pmin', 'Pectoralis minor muscle', SG, MUS, 'Runs from the coracoid to the ribs. The axillary vessels and plexus pass behind it.',
    'It divides the lymph nodes of the armpit into levels I (lateral), II (behind) and III (medial). Low down its border with the pectoralis major is approximate.')
add('cbb', 'Coracobrachialis and biceps, short head', SG, MUS, 'Arise together from the tip of the coracoid and run down in front of the subscapularis.',
    'A bursa or fluid between this muscle and the subscapularis is easy to confuse with the subscapular recess of the joint. The two muscles are not separated here.')
add('subclavius', 'Subclavius muscle', SG, MUS, 'A small muscle under the clavicle.', 'Do not take it for a lymph node or mass below the clavicle.')
add('trapezius', 'Trapezius muscle', SG, MUS, 'Covers the supraspinatus from above and inserts on the clavicle, acromion and scapular spine.',
    'In high-grade acromioclavicular injury the clavicle can be displaced into it.')
add('serratus', 'Serratus anterior muscle', SG, MUS, 'Lies between the ribs and the subscapularis and holds the scapula against the chest.', 'Atrophy with a winged scapula suggests damage to the long thoracic nerve.')
# ---- fluid and bursa
add('fluid', 'Joint fluid', J, FLUID, 'Fills the joint, the axillary recess and the subscapular recess in front of the scapular neck.',
    'This joint holds much more fluid than usual, from an effusion or injected contrast; the public data do not say which. The recess below the coracoid connects with the joint. Fluid in the bursa above the cuff together with joint fluid suggests a full-thickness tear.')
add('sheath', 'Fluid around the biceps tendon', J, FLUID, 'The tendon sheath connects with the joint, so joint fluid can run down along the tendon.',
    'It means tenosynovitis only when there is clearly more fluid here than in the joint.')
add('bursa', 'Tissue around the cuff: subdeltoid bursa and fat', J, 'Mixed: dark fat, gray bursa', 'The thin layer between cuff and deltoid. It lets the cuff glide.',
    'The normal bursa is almost invisible. Its fat stripe can be lost in bursitis. The label is a region, not the bursa alone.')
# ---- fat and skin
add('dfat', 'Fat between the muscles', F, FAT, 'Dark planes that separate the muscles.', 'Edema makes these planes bright on fat-suppressed images. Small vessels in them are not labeled.')
add('sfat', 'Subcutaneous fat', F, FAT, 'Lies between the skin and the muscles.', 'A lipoma follows the signal of this fat on every sequence, including fat suppression. The coil brightens the layer next to the skin.')
add('skin', 'Skin', F, 'Intermediate, brighter near the coil', 'The outermost thin layer.', 'Drawn thicker than it is.')
if sorted(s['k'] for s in STRUCTURES) != sorted(KEYS):
    raise SystemExit('structure list and numbers differ')
