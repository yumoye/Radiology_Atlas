"""Names and teaching notes for the elbow MRI atlas. Structures are listed by system; k is the key used in the label map.

hu holds the signal on this sequence (T1-weighted spin echo), since MRI has no Hounsfield units.
"""
SYSTEMS = {'Ligaments': '#ffc46b', 'Tendons': '#c49bff', 'Joint & fat pads': '#4fd8d0', 'Vessels': '#ff6b78', 'Nerves': '#f2ec7a', 'Bones': '#c5ccd6',
           'Arm muscles': '#ff9d7a', 'Flexor-pronator muscles': '#9ad48f', 'Extensor-supinator muscles': '#7cc4ff', 'Fat & skin': '#a9b3a0'}
STRUCTURES = []
# the number of a structure in the working label volume made by elbow_segmentation/segment.py
KEYS = '''fat skin fpa fpp brach br ecr ed ecu sup anc tri bic pt fcr fds fcu fdp annl cart hum ulna rad trit bict lac brat cft cet ucl lcl
bra bv div rada radv ulnv ceph bas mcv svein radn rads pin med uln'''.split()
NUMBER = {k: i for i, k in enumerate(KEYS, 1)}


def add(k, en, sys, hu, tip, path):
    if k not in NUMBER:
        raise KeyError(k)
    STRUCTURES.append(dict(k=k, en=en, sys=sys, hu=hu, tip=tip, path=path))


L, T, J, V, N, B, A, X, E, F = SYSTEMS
MARROW = 'Bright: fatty marrow. The cortex is black and belongs to the label'
LIG = 'Black to dark gray'
TEND = 'Black'
MUS = 'Gray, the reference tissue here (about 400)'
FAT = 'The brightest tissue on T1'
NERVE = 'Dark gray dots or a band in bright fat'
VEIN = 'Mixed: bright, gray or black, depending on flow'

# ---- ligaments
add('ucl', 'Ulnar (medial) collateral ligament, anterior bundle', L, LIG, 'Runs from the lower edge of the medial epicondyle to the sublime tubercle of the coronoid. It lies deep to the common flexor mass and is the main restraint against valgus stress when the elbow is bent.',
    'Tears are typical of throwing sports; tears of the middle part are more common than avulsions. The upper end is often striped by fat and is not a tear. The lower end can insert up to 3 mm below the cartilage, which copies the T sign of a partial tear. Normal thickness is about 2.5 mm. Judge it on coronal images; only three axial slices show it here.')
add('lcl', 'Lateral collateral ligament complex', L, LIG, 'The radial collateral ligament fans from the lateral epicondyle into the annular ligament. The lateral ulnar collateral ligament passes behind the radial head to the supinator crest of the ulna.',
    'Failure of the ulnar part gives posterolateral rotatory instability, the most common pattern of recurrent instability. Tears usually start at the humeral end. The parts of the complex have no border on this scan and share one label. Its edge toward the common extensor tendon is approximate.')
add('annl', 'Annular ligament', L, LIG, 'Rings the head and neck of the radius and holds them against the radial notch of the ulna.',
    'In small children the radial head can slip under it (pulled elbow). It is normally only about 1 mm thick. The label also holds the joint capsule and thin cartilage beside it, which look alike on this sequence.')
# ---- tendons
add('cet', 'Common extensor tendon', T, TEND, 'The shared origin of the extensors on the lateral epicondyle. The part of the extensor carpi radialis brevis lies deepest and in front.',
    'Tennis elbow: thickening and brighter signal, first in the part of the extensor carpi radialis brevis. When this tendon is torn, always check the lateral collateral ligament just below it. A normal tendon is black on all sequences.')
add('cft', 'Common flexor tendon', T, TEND, 'The shared origin of pronator teres, flexor carpi radialis, palmaris longus, flexor digitorum superficialis and flexor carpi ulnaris on the medial epicondyle. Farther down it continues as a septum between the muscles.',
    'Golfer’s elbow: thickening and brighter signal at the epicondyle. More than half of patients with it also have signs from the ulnar nerve, so look at the cubital tunnel too.')
add('bict', 'Biceps tendon, distal', T, TEND, 'Leaves the muscle above the joint, dives between brachioradialis and pronator teres and inserts on the radial tuberosity. The short head inserts farther down than the long head.',
    'Follow it down to the tuberosity on every axial slice. It has no tendon sheath, so fluid around it means a problem of the tendon or of the bicipitoradial bursa. A view with the elbow bent, the arm abducted and the forearm supinated (FABS) shows it in full length.')
add('lac', 'Bicipital aponeurosis (lacertus fibrosus)', T, TEND, 'A thin sheet from the biceps tendon over the brachial artery and median nerve to the fascia of the flexor muscles.',
    'When it is intact, a completely torn biceps tendon may not retract and the diagnosis can be missed at examination. The label covers the part that can be told from the fascia.')
add('brat', 'Brachialis tendon', T, TEND, 'Forms inside the muscle and inserts on the tuberosity of the ulna, just below the coronoid.',
    'The muscle reaches almost to the bone, so the free tendon is short. Isolated tears are rare; a muscle injury is more common after dislocation.')
add('trit', 'Triceps tendon', T, 'Black, with bright fat stripes near the bone', 'Inserts broadly on the olecranon.',
    'Bright stripes near the insertion are normal fat between the tendon layers. A tear usually starts at the olecranon and may pull off a bone flake, best seen on the lateral radiograph.')
# ---- joint and fat pads
add('cart', 'Joint space and articular cartilage', J, 'Gray', 'The gray layer between the bones: cartilage of both sides and a film of fluid. T1 cannot separate them.',
    'Use fat-suppressed proton density or T2 images for cartilage, fluid and loose bodies. At the level of the joint line the 3.6 mm slice cuts bone and cartilage together, so the label is wider there than the real joint space.')
add('fpa', 'Anterior fat pad', J, FAT, 'Fat in the coronoid and radial fossae, between capsule and synovial membrane.',
    'On a lateral radiograph a thin dark line in front of the humerus is normal. An effusion lifts it into a sail shape.')
add('fpp', 'Posterior fat pad', J, FAT, 'Fat in the olecranon fossa. Triceps and olecranon cover it.',
    'It is normally hidden in the fossa on a lateral radiograph of the bent elbow. When it can be seen there after an injury, there is fluid in the joint and a hidden fracture is likely.')
# ---- vessels
add('bra', 'Brachial artery', V, 'Gray or black; pulsation can add a ring', 'Runs in front of the brachialis, medial to the biceps tendon and lateral to the median nerve, below the bicipital aponeurosis.',
    'It is at risk in supracondylar fractures and dislocation. From lateral to medial: biceps tendon, artery, median nerve.')
add('bv', 'Brachial veins', V, VEIN, 'Two or more veins go with the artery.', 'They are easy to confuse with lymph nodes or the nerve on a single slice. Follow them up and down.')
add('div', 'Division of the brachial artery, with veins', V, 'Gray and black', 'Near the neck of the radius the brachial artery divides into the radial and the ulnar artery.',
    'A division high in the arm is a common variant and matters for punctures and catheters. On this scan artery and veins form one bundle here and share one label.')
add('rada', 'Radial artery', V, 'Black center: fast flow', 'Passes over the biceps tendon and the pronator teres, then lies below the brachioradialis.',
    'The dark center is normal flow and not a clot. Gray signal alone is not proof of a clot either; check other sequences.')
add('radv', 'Veins beside the radial artery', V, VEIN, 'Companion veins and the deep connecting vein of the elbow pit.', 'Slow flow makes them bright, so they can look like fat on T1.')
add('ulnv', 'Ulnar vessels, first part', V, 'Gray and black', 'The ulnar artery and its veins dive below the pronator teres. The common interosseous artery leaves them just after the division.',
    'The ulnar head of the pronator teres lies between the ulnar artery and the median nerve. Artery and veins could not be separated on this scan, and the vessels could not be followed farther down.')
add('ceph', 'Cephalic vein', V, VEIN, 'Runs under the skin on the lateral side.', 'Changing brightness from slice to slice is a flow effect.')
add('bas', 'Basilic vein', V, VEIN, 'Runs under the skin on the medial side, with branches of the medial cutaneous nerve of the forearm.',
    'Lymph nodes just above the medial epicondyle lie beside it. They enlarge in cat scratch disease and lymphoma.')
add('mcv', 'Median cubital vein and its branches', V, VEIN, 'Connects the superficial veins across the front of the elbow. The bicipital aponeurosis separates it from the brachial artery.',
    'The usual place for drawing blood. The pattern varies a lot from person to person.')
add('svein', 'Other superficial veins', V, VEIN, 'Unnamed veins in the fat below the skin.', 'Do not take a vein that is cut across for a nodule.')
# ---- nerves
add('med', 'Median nerve', N, NERVE, 'Lies medial to the brachial artery, then usually passes between the two heads of the pronator teres.',
    'Possible sites of compression: a ligament of Struthers from a bony spur of the humerus (spur in 1 to 3% of people, 5 to 7 cm above the epicondyle), the bicipital aponeurosis, the pronator teres and the arch of the flexor digitorum superficialis. In the lower half of this scan the nerve is thin and the label is approximate.')
add('uln', 'Ulnar nerve', N, 'Dark gray, often brighter bundles inside', 'Passes behind the medial epicondyle through the cubital tunnel, then between the two heads of the flexor carpi ulnaris.',
    'The most often compressed nerve of the elbow. On ultrasound the mean area at the tunnel entrance is about 6 to 7 mm², and 8 mm² has been used as a cutoff for neuropathy. Slight brightness on fluid-sensitive images is common in healthy people. Look for swelling above the tunnel, a variant muscle, bone spurs and movement of the nerve.')
add('radn', 'Radial nerve', N, NERVE, 'Lies between brachialis and brachioradialis, in front of the lateral epicondyle, and divides near the joint into a superficial and a deep branch.',
    'It is labeled from the level above the epicondyles, where fat makes it visible. The label also holds the small vessels that go with it.')
add('rads', 'Radial nerve, superficial branch', N, NERVE, 'Continues below the brachioradialis to the back of the hand. It carries only feeling.', 'A lesion here causes numbness but no weakness. The label is approximate, because the nerve is only a few pixels wide.')
add('pin', 'Radial nerve, deep branch (posterior interosseous nerve)', N, NERVE, 'Enters the supinator below its upper edge, the arcade of Frohse, and supplies most extensor muscles.',
    'The arcade is the most common place of compression; a ganglion or lipoma near the radial head is another cause. Look for edema or loss of volume in the supinator and the finger extensors. The brachioradialis and extensor carpi radialis longus are spared, since their branches leave higher up. It cannot be followed inside the muscle on this scan.')
# ---- bones
add('hum', 'Humerus', B, MARROW, 'From the shaft to the capitellum and trochlea. The epicondyles lie on both sides, the olecranon fossa behind.',
    'A dent at the back of the capitellum, where the cartilage ends, is normal (pseudodefect, seen in 85% of healthy volunteers). Osteochondritis dissecans lies farther to the front, in young throwers and gymnasts. Epicondyles, capitellum and trochlea have no border inside the bone and are not labeled apart.')
add('rad', 'Radius', B, MARROW, 'The round head turns in the annular ligament. The biceps inserts on the tuberosity, on the medial side below the neck.',
    'Fractures of the head and neck are the most common elbow fractures of adults. The darker center on the uppermost slice is the hollow of the joint surface, cut together with cartilage.')
add('ulna', 'Ulna', B, MARROW, 'Olecranon and coronoid process form the trochlear notch.',
    'A small bony ridge or a gap in the cartilage in the middle of the notch is normal and not a fracture. A fracture of the coronoid is a sign of a past dislocation; together with a radial head fracture it is called the terrible triad.')
# ---- arm muscles
add('bic', 'Biceps muscle', A, MUS, 'Only its lower end is on this scan. It bends the elbow and is the strongest supinator.', 'After a complete tear the muscle belly moves up; compare the level with the other side.')
add('brach', 'Brachialis muscle', A, MUS, 'Lies on the front of the humerus and joint and is the main flexor of the elbow.', 'Calcification in it after dislocation is typical myositis ossificans; early it can copy a tumor. Its border with the brachioradialis is only partly visible above the epicondyles.')
add('tri', 'Triceps muscle', A, MUS, 'Covers the back of the humerus. Its lateral part passes into the anconeus without a clear border.',
    'A medial part that slips over the epicondyle when the elbow bends can cause snapping, together with the ulnar nerve.')
add('anc', 'Anconeus muscle', A, MUS, 'A small triangle from the lateral epicondyle to the olecranon and the back of the ulna.',
    'It covers the lateral ulnar collateral ligament. A separate small muscle across the cubital tunnel, the anconeus epitrochlearis, is a variant that can press on the ulnar nerve; it is absent here.')
# ---- flexor-pronator muscles
add('pt', 'Pronator teres muscle', X, MUS, 'The medial border of the elbow pit. It crosses to the middle of the radius.', 'The median nerve usually passes between its two heads. The deep (ulnar) head could not be identified with certainty, and that area is left without a label.')
add('fcr', 'Flexor carpi radialis (with palmaris longus)', X, MUS, 'Lies beside the pronator teres.', 'The two muscles have no clear border here. Nearer to the joint they cannot be told from the finger flexors and are part of that label.')
add('fds', 'Flexor digitorum superficialis and common flexor mass', X, MUS, 'The middle layer of the forearm flexors.', 'Near the epicondyle the label holds all flexor muscles that start there and have no visible border. Below the joint it is mostly the flexor digitorum superficialis.')
add('fcu', 'Flexor carpi ulnaris muscle', X, MUS, 'Has two heads, from the epicondyle and from the olecranon. The ulnar nerve enters between them.', 'The band between the two heads is the roof of the cubital tunnel. Farther down only a cleft of fat and a notch at the surface mark the border with the deep flexor; between them the line is approximate.')
add('fdp', 'Flexor digitorum profundus muscle', X, MUS, 'Lies on the medial and front side of the ulna.', 'The ulnar nerve supplies the part for the ring and little finger, the median nerve the rest. Edema of only one part points to the nerve involved.')
# ---- extensor-supinator muscles
add('br', 'Brachioradialis muscle', E, MUS, 'The lateral border of the elbow pit. It bends the elbow, although the radial nerve supplies it.', 'Around the joint only a notch at the surface and a fat stripe at the deep side mark its border with the extensor carpi radialis; between them the line is approximate.')
add('ecr', 'Extensor carpi radialis longus and brevis', E, MUS, 'The long one starts above the lateral epicondyle, the short one from the common extensor tendon.', 'The short one is the first to suffer in tennis elbow. The two are not separated here, because no border is visible.')
add('ed', 'Extensor digitorum (with extensor digiti minimi)', E, MUS, 'Starts from the common extensor tendon and extends the fingers.', 'Edema here together with the supinator and extensor carpi ulnaris fits a lesion of the posterior interosseous nerve.')
add('ecu', 'Extensor carpi ulnaris muscle', E, MUS, 'Lies between extensor digitorum and anconeus.', 'The gap between it and the anconeus is a common way for the surgeon to the radial head.')
add('sup', 'Supinator muscle', E, MUS, 'Wraps around the upper radius from the lateral epicondyle and the ulna. The fat between its two layers holds the deep branch of the radial nerve.', 'Edema or fatty change of this muscle suggests compression of the nerve at its upper edge.')
# ---- fat and skin
add('fat', 'Fat', F, FAT, 'Fat below the skin and between the muscles.', 'T1 images are the best for fat planes around nerves. Loss of the bright rim can be the first sign of a mass or scar.')
add('skin', 'Skin', F, 'Gray', 'Thicker over the olecranon, where it touched the table on this scan.', 'Fluid between skin and olecranon means bursitis. The bursa is normally not visible.')
