"""Names and teaching notes for the wrist MRI atlas. Structures are listed by system; k is the key used in the label map.

hu holds the signal on this sequence (3D gradient echo with fat suppression), since MRI has no Hounsfield units.
"""
SYSTEMS = {'Ligaments & TFCC': '#ffc46b', 'Cartilage': '#4fd8d0', 'Flexor tendons': '#c49bff', 'Extensor tendons': '#f0a6e8', 'Nerves': '#f2ec7a', 'Vessels': '#ff6b78',
           'Bones': '#c5ccd6', 'Hand muscles': '#ff9d7a', 'Forearm muscles': '#9ad48f', 'Fat & skin': '#a9b3a0'}
STRUCTURES = []
# the number of a structure in labels.npy, written by wrist_segmentation/step3_tidy.py
KEYS = '''tfcc sl lt dorsal fr er sheath c_rc c_mc c_cmc c_cmc1 c_druj c_pt fcr fpl fdp2 fdp3 fdp45 fds2 fds3 fds4 fds5 fcu apl ecrl ecrb epl ed edm ecu br
median ulnarn ra ua ceph dvein basil vessel radius ulna scaphoid lunate triquetrum pisiform trapezium trapezoid capitate hamate mc1 mc2 mc3 mc4 mc5
thenar hypo io1 io2 io3 lumb pq fdsm fdpm fcum aplm eipl ecum fat skin'''.split()
NUMBER = {k: i for i, k in enumerate(KEYS, 1)}


def add(k, en, sys, hu, tip, path):
    if k not in NUMBER:
        raise KeyError(k)
    STRUCTURES.append(dict(k=k, en=en, sys=sys, hu=hu, tip=tip, path=path))


L, C, FT, ET, N, V, B, HM, FM, F = SYSTEMS
MARROW = 'Dark, about 100: the fat signal of the marrow is suppressed, and cortical bone is dark on every sequence'
CART = 'Bright, about 460 to 520. Joint fluid can be brighter still'
LIG = 'Gray, about 290 to 350, between tendon and cartilage'
TEND = 'Dark, about 80 to 130'
MUS = 'Intermediate, the reference tissue here (about 400)'
NERVE = 'A little darker than muscle, about 360'
VEIN = 'Gray, about 310 to 360 in the larger veins here'
FAT = 'Dark, about 190, because fat signal is suppressed'

# ---- ligaments and the triangular fibrocartilage complex
add('tfcc', 'Triangular fibrocartilage disc', L, LIG + '. Darker than the cartilage around it',
    'A disc between the ulnar head and the lunate and triquetrum. It starts at the ulnar edge of the radius, blends with the dorsal and palmar radioulnar ligaments and is fixed to the fovea and styloid process of the ulna. The complex cushions the ulnar side and stabilizes the distal radioulnar joint.',
    'Look at the thin center, the attachment to the radius and the attachment to the fovea on coronal slices. Findings here are common without pain and increase with age: in a systematic review that also counted cadaver wrists, 15% of wrists without symptoms had an abnormality under the age of 30 and 49% at 70 or older. The disc attaches to the cartilage of the radius, so a bright line there is normal. The label covers the disc; the tissue toward the styloid belongs to the label of the capsule.')
add('sl', 'Scapholunate ligament', L, LIG,
    'A C-shaped ligament that joins scaphoid and lunate. It has a dorsal, a palmar and a thin proximal (membranous) part. The dorsal part, about 3 mm thick, is the strongest.',
    'Check the dorsal part on axial slices. A complete tear lets the scaphoid tilt toward the palm and the lunate toward the back of the hand (dorsal intercalated segment instability, DISI). The proximal part often looks triangular on coronal slices, as here, and bright cartilage beside it should not be read as a tear.')
add('lt', 'Lunotriquetral ligament', L, LIG,
    'Joins lunate and triquetrum. Like its scapholunate partner it is C-shaped, but here the palmar part is the strongest.',
    'It is thin and hard to see, so a normal ligament can look incomplete. A tear can go with ulnar impaction and TFCC damage. The label is approximate.')
add('dorsal', 'Wrist capsule with its dorsal and palmar ligaments', L, 'Gray, about 300 to 360, with darker stripes on the palmar side',
    'Dorsal side: the dorsal radiocarpal and dorsal intercarpal ligaments form a sideways V with its tip on the triquetrum. Palmar side: the radioscaphocapitate, long and short radiolunate, ulnolunate and ulnotriquetral ligaments are the stronger bands and form the floor of the carpal tunnel. Ulnar side: the ulnar collateral tissue, the meniscus homologue and the floor of the extensor carpi ulnaris sheath.',
    'The radioscaphocapitate ligament crosses the waist of the scaphoid. Over the capitolunate joint the palmar capsule has a weak area (space of Poirier), which opens in lunate and perilunate dislocation. Dorsal ganglion cysts often have a stalk to the scapholunate ligament, and avulsion of the dorsal ligaments causes the common chip fracture on the back of the triquetrum. The bands pass into each other without a visible border on this scan, so they share one label.')
add('fr', 'Flexor retinaculum (transverse carpal ligament)', L, 'Gray, about 290',
    'The roof of the carpal tunnel. It runs from the scaphoid tubercle and the trapezium to the pisiform and the hook of the hamate.',
    'Palmar bowing is one sign of raised pressure in the tunnel. After carpal tunnel release a gap or scar is expected here. The thenar muscles arise from it, and its limits toward them and toward the forearm fascia are approximate.')
add('er', 'Extensor retinaculum', L, 'Bright here, about 440',
    'A band across the back of the wrist that holds the extensor tendons down. Septa from it form six compartments.',
    'Compartments from thumb to little finger: 1 APL and EPB, 2 ECRL and ECRB, 3 EPL, 4 extensor digitorum and extensor indicis, 5 extensor digiti minimi, 6 ECU. Fluid around a tendon in its compartment suggests tenosynovitis. Only the part with a clear edge is labeled.')
add('sheath', 'Tissue between the flexor tendons', L, 'Gray, about 270',
    'Synovium and loose connective tissue fill the carpal tunnel between the nine flexor tendons and the median nerve.',
    'It becomes thick and bright in tenosynovitis, for example in rheumatoid arthritis, and can then compress the median nerve. The label is a region, not a single structure.')
# ---- cartilage
add('c_rc', 'Radiocarpal cartilage', C, CART, 'Cartilage of the distal radius and of the facing surfaces of scaphoid and lunate. The two layers touch here and have one label.',
    'In scapholunate advanced collapse (SLAC), loss starts between the radial styloid and the scaphoid; the radiolunate joint is usually spared for long.')
add('c_mc', 'Midcarpal and intercarpal cartilage', C, CART, 'Cartilage between the two carpal rows and between neighboring carpal bones, including the joint of the scaphoid with trapezium and trapezoid.',
    'Many lunates have a second facet for the hamate (type II lunate, 11 of 22 wrists in one MRI study). Cartilage damage at the tip of the hamate was more frequent in those wrists. The midcarpal joint is a separate compartment, so contrast that passes from the radiocarpal joint indicates a defect in between.')
add('c_cmc', 'Carpometacarpal cartilage, 2nd to 5th', C, CART, 'Joints between the distal carpal row and the bases of the 2nd to 5th metacarpals, together with the joints between these bases.',
    'The 2nd and 3rd joints hardly move, the 4th and 5th do. Fracture dislocation is easy to miss on radiographs and most often involves the 4th and 5th.')
add('c_cmc1', 'Thumb carpometacarpal cartilage', C, CART, 'The saddle joint between trapezium and 1st metacarpal.', 'One of the most common sites of osteoarthritis in the hand. Look for lost cartilage, osteophytes and subluxation of the metacarpal base toward the radial side.')
add('c_druj', 'Distal radioulnar cartilage', C, CART, 'Cartilage of the ulnar head and of the sigmoid notch of the radius. The radius turns around the ulnar head in pronation and supination.',
    'Judge the position of the ulnar head in the notch on axial slices, and keep the rotation of the forearm in mind before calling subluxation. Only the parts with a clear bright signal are labeled.')
add('c_pt', 'Pisotriquetral cartilage', C, CART, 'Joint between pisiform and triquetrum. It often communicates with the radiocarpal joint.', 'Osteoarthritis here causes pain at the palmar ulnar side of the wrist. Some fluid in its recess is common.')
# ---- flexor tendons
add('fcr', 'Flexor carpi radialis tendon', FT, TEND, 'Runs in its own tunnel beside the trapezium, outside the carpal tunnel, to the base of the 2nd metacarpal.', 'Tendinopathy goes with osteoarthritis of the joint between scaphoid, trapezium and trapezoid. At the wrist the tendon guides the eye to the radial artery on its radial side.')
add('fpl', 'Flexor pollicis longus tendon', FT, TEND, 'The most radial tendon in the carpal tunnel. In the hand it passes between the thenar muscles to the thumb.', 'Can fray and rupture on the edge of a palmar plate after fracture of the distal radius, or on an osteophyte of the scaphoid.')
FDP = 'The deep flexors bend the end joints of the fingers and lie on the floor of the carpal tunnel. '
FDS = 'The superficial flexors bend the middle joints of the fingers. In the carpal tunnel the tendons of the middle and ring fingers lie in front of those of the index and little fingers. '
add('fdp2', 'Flexor digitorum profundus tendon, index finger', FT, TEND, FDP + 'The index finger tendon is separate from the others far up the forearm.', 'A tendon that ends early with a gap and fluid is torn; look for the retracted end toward the wrist.')
add('fdp3', 'Flexor digitorum profundus tendon, middle finger', FT, TEND, FDP, 'The lumbrical muscles arise from the deep tendons just beyond the tunnel.')
add('fdp45', 'Flexor digitorum profundus tendons, ring and little fingers', FT, TEND, FDP + 'These two run together in the wrist and separate in the palm.', 'The tendon for the little finger can fray on a fractured hook of the hamate. The two tendons share one label.')
add('fds2', 'Flexor digitorum superficialis tendon, index finger', FT, TEND, FDS, 'Follow each tendon over several slices to tell it from its deep partner.')
add('fds3', 'Flexor digitorum superficialis tendon, middle finger', FT, TEND, FDS, 'It lies just behind the median nerve. A nerve is brighter than a tendon and shows bundles.')
add('fds4', 'Flexor digitorum superficialis tendon, ring finger', FT, TEND, FDS, 'Often used as a graft for tendon transfer.')
add('fds5', 'Flexor digitorum superficialis tendon, little finger', FT, TEND, FDS + 'The tendon of the little finger is thin.', 'It is small or absent in some people, so a thin tendon alone is not a tear. The label has a gap where the tendon could not be told from its neighbors.')
add('fcu', 'Flexor carpi ulnaris tendon', FT, TEND, 'Ends at the pisiform, which lies in the tendon like a sesamoid bone. Ligaments continue the pull to the hamate and the 5th metacarpal.', 'A common site of calcific tendinitis. It guides the eye to the ulnar nerve and artery, which lie on its radial side.')
# ---- extensor tendons
add('apl', 'Abductor pollicis longus and extensor pollicis brevis tendons', ET, 'Dark with gray stripes, about 130', 'Compartment 1, on the radial side of the radial styloid. The abductor often has several slips, which give the striped look.',
    'De Quervain tenosynovitis: thick tendons, fluid and edema around them at the styloid. Report a septum inside the compartment if one is visible, since it matters for injection and surgery. The thin short extensor could not be followed separately.')
add('ecrl', 'Extensor carpi radialis longus tendon', ET, TEND, 'Compartment 2, the more radial of the two tendons. Ends at the base of the 2nd metacarpal.', 'Bony prominence at the base of the 2nd and 3rd metacarpals (carpal boss) can irritate the ends of these tendons.')
add('ecrb', 'Extensor carpi radialis brevis tendon', ET, TEND, 'Compartment 2, next to the dorsal tubercle of the radius (Lister tubercle). Ends at the base of the 3rd metacarpal.', 'Where compartment 1 crosses compartment 2, a few centimeters above the wrist, friction causes intersection syndrome. The coverage of a wrist MRI may stop short of it.')
add('epl', 'Extensor pollicis longus tendon', ET, TEND, 'Compartment 3. It turns around the ulnar side of the Lister tubercle and crosses the tendons of compartment 2 on its way to the thumb.', 'Can rupture weeks after a fracture of the distal radius, even one without displacement. The label stops where the tendon crosses the others and turns gray.')
add('ed', 'Extensor digitorum and extensor indicis tendons', ET, 'Dark with gray parts, about 110', 'Compartment 4. The extensor indicis lies deep to the tendons of the fingers.', 'Tenosynovitis is frequent in rheumatoid arthritis. The tendons lie close together here and share one label.')
add('edm', 'Extensor digiti minimi tendon', ET, TEND, 'Compartment 5, over the distal radioulnar joint.', 'In rheumatoid arthritis it is often the first extensor tendon to rupture over a prominent ulnar head.')
add('ecu', 'Extensor carpi ulnaris tendon', ET, 'Dark with a gray center, about 130', 'Compartment 6, in a groove of the ulna, held by its own subsheath. Ends at the base of the 5th metacarpal.',
    'A gray center is common without disease, from the fiber structure and the magic angle effect. Tendinosis or a tear is more likely with thickening, fluid in the sheath or bright signal on T2-weighted images. The position in the groove changes with rotation of the forearm.')
add('br', 'Brachioradialis tendon', ET, TEND, 'A flat tendon that ends at the radial styloid.', 'It can pull the styloid fragment of a radius fracture. The superficial branch of the radial nerve comes out from under it in the forearm.')
# ---- nerves
add('median', 'Median nerve', N, NERVE, 'Enters the carpal tunnel just under the flexor retinaculum, in front of the superficial flexor tendons. Its bundles are visible on axial slices.',
    'Signs of carpal tunnel syndrome: swelling at the level of the pisiform, flattening at the level of the hamate, bright signal on T2-weighted images and a bowed retinaculum. Cut-off values for its area differ between studies, and the diagnosis rests on symptoms and nerve conduction. A nerve that divides early (bifid nerve) often comes with a persistent median artery.')
add('ulnarn', 'Ulnar nerve', N, NERVE, 'Runs with the ulnar artery on the radial side of the flexor carpi ulnaris tendon and the pisiform, then through the Guyon canal, in front of the flexor retinaculum.',
    'Look for a ganglion, a fracture of the hook of the hamate or an aneurysm of the ulnar artery that presses on it. Its deep and superficial branches beyond the pisiform are not labeled.')
# ---- vessels
add('ra', 'Radial artery', V, 'Dark to gray here, about 180', 'Lies between the brachioradialis and flexor carpi radialis tendons, then turns back through the anatomic snuffbox over the scaphoid and trapezium.', 'Its branches enter the distal part and the back of the scaphoid, so a fracture can cut off the proximal pole. The bright spots beside the artery are its companion veins.')
add('ua', 'Ulnar artery', V, 'Dark to gray here, about 130', 'Runs with the ulnar nerve through the Guyon canal and forms the superficial palmar arch.', 'Repeated blows against the hook of the hamate can cause clots or an aneurysm (hypothenar hammer syndrome).')
add('ceph', 'Cephalic vein', V, VEIN, 'Starts on the back of the hand, crosses the snuffbox and runs up the radial side of the forearm.', 'The superficial branch of the radial nerve lies beside it, a risk with punctures at the wrist.')
add('dvein', 'Dorsal veins of the hand and wrist', V, VEIN, 'Superficial veins between skin and extensor tendons. They drain into the cephalic and basilic veins.', 'Follow a round bright structure over several slices: a vein is a tube, a ganglion is not.')
add('basil', 'Basilic vein', V, VEIN, 'Runs up the ulnar side of the forearm.', 'Its bright signal here comes from inflow.')
add('vessel', 'Small vessels', V, 'Bright, often above 500', 'Small veins and arteries with a clear edge, grouped in one label.', 'Many smaller vessels are not labeled.')
# ---- bones
add('radius', 'Radius', B, MARROW, 'Carries the scaphoid and lunate and forms the sigmoid notch for the ulnar head. The Lister tubercle on its back separates compartments 2 and 3.',
    'Fractures of the distal radius are among the most common of all. On MRI look for marrow edema, a step in the joint surface and associated tears of the scapholunate ligament and TFCC.')
add('ulna', 'Ulna', B, MARROW, 'The head faces the radius; the disc lies between it and the carpus. The fovea, at the base of the styloid process, is the main anchor of the TFCC.',
    'Positive ulnar variance, an ulna that is longer than the radius at the wrist, goes with ulnar impaction: edema or cysts in the lunate, triquetrum and ulnar head. Variance changes with rotation of the forearm. Small bright spots in the ulnar head here are vessels or tiny cysts.')
add('scaphoid', 'Scaphoid', B, MARROW, 'The largest bone of the proximal row and the link between both rows.',
    'Accounts for about 70 to 80% of carpal fractures, most at the waist. Blood enters distally, so the proximal pole is at risk of osteonecrosis and nonunion. MRI shows fractures that radiographs miss.')
add('lunate', 'Lunate', B, MARROW, 'The center of the proximal row, between radius and capitate.',
    'Kienböck disease is osteonecrosis of the lunate, first with loss of normal marrow signal, later with collapse. Edema only at the proximal ulnar corner fits ulnar impaction better. In this case small bright spots lie near the palmar surface; they look like small cysts or vessel channels.')
add('triquetrum', 'Triquetrum', B, MARROW, 'The ulnar bone of the proximal row. The pisiform sits on its palmar surface.', 'A chip fracture of its back is common after a fall and is best seen on lateral radiographs or CT.')
add('pisiform', 'Pisiform', B, MARROW, 'Lies in the tendon of the flexor carpi ulnaris.', 'A landmark for the entrance of the carpal tunnel and the Guyon canal.')
add('trapezium', 'Trapezium', B, MARROW, 'Carries the thumb. Its ridge gives attachment to the flexor retinaculum, and the flexor carpi radialis tendon runs beside it.', 'Look at both of its joints, with the 1st metacarpal and with the scaphoid, for osteoarthritis.')
add('trapezoid', 'Trapezoid', B, MARROW, 'A wedge between trapezium, capitate, scaphoid and the 2nd metacarpal.', 'The carpal bone that fractures least often.')
add('capitate', 'Capitate', B, MARROW, 'The largest carpal bone. Its head fits into the cup of scaphoid and lunate.', 'On a sagittal slice radius, lunate, capitate and 3rd metacarpal lie nearly in one line. A break in this line points to carpal instability or perilunate dislocation. The small bright spots here are probably vessel channels or tiny cysts.')
add('hamate', 'Hamate', B, MARROW, 'The ulnar bone of the distal row, with a hook on its palmar side.', 'Fracture of the hook happens in golf, tennis and baseball and is easily missed on radiographs. Check the hook on axial slices, and the nearby ulnar nerve and flexor tendons.')
MC = 'Only the base and the shaft are in the images.'
add('mc1', '1st metacarpal', B, MARROW, 'Bone of the thumb, turned toward the palm. ' + MC, 'Fractures of its base that enter the joint are the Bennett (two parts) and Rolando (more parts) fractures.')
add('mc2', '2nd metacarpal', B, MARROW, 'Its base is notched and fits firmly around the trapezoid. ' + MC, 'The flexor and extensor carpi radialis tendons (FCR and ECRL) end here.')
add('mc3', '3rd metacarpal', B, MARROW, 'Has a short styloid process at the back of its base. ' + MC, 'An extra ossicle or a bony spur here is a carpal boss, sometimes with edema.')
add('mc4', '4th metacarpal', B, MARROW, 'The thinnest shaft. ' + MC, 'Its base joins the hamate, and often the capitate.')
add('mc5', '5th metacarpal', B, MARROW, 'Joins the hamate in a mobile saddle joint. ' + MC, 'Fracture of its base with displacement resembles a Bennett fracture; the extensor carpi ulnaris pulls the fragment. Fracture of the neck (boxer’s fracture) lies outside these images.')
# ---- muscles
add('thenar', 'Thenar muscles and adductor pollicis', HM, MUS, 'Abductor pollicis brevis, flexor pollicis brevis and opponens pollicis form the ball of the thumb; the adductor crosses the palm to the 3rd metacarpal. The flexor pollicis longus tendon runs between them.',
    'Atrophy of the ball of the thumb with a normal adductor suggests advanced carpal tunnel syndrome: the median nerve supplies most of the thenar muscles, the ulnar nerve the adductor. No continuous border is visible between the muscles, so they share one label.')
add('hypo', 'Hypothenar muscles', HM, MUS, 'Abductor, flexor and opponens digiti minimi, and strands of the palmaris brevis under the skin.', 'Supplied by the ulnar nerve. An accessory abductor digiti minimi is a frequent variant and can narrow the Guyon canal.')
IO = 'Dorsal and palmar interossei fill the spaces between the metacarpals. All are supplied by the deep branch of the ulnar nerve. '
add('io1', 'Interosseous muscle, 1st space', HM, MUS, IO + 'The first dorsal interosseous is the largest.', 'Atrophy here is an early visible sign of damage to the ulnar nerve.')
add('io2', 'Interosseous muscles, 2nd space', HM, MUS, IO, 'Edema in all interossei and the hypothenar muscles points to the ulnar nerve.')
add('io3', 'Interosseous muscles, 3rd and 4th spaces', HM, MUS, IO, 'The muscles of these two spaces meet in front of the 4th metacarpal without a visible border, so they share one label. The borders toward the adductor pollicis and the opponens digiti minimi are visible only in part.')
add('lumb', 'Lumbrical muscles', HM, MUS, 'Four slender muscles that arise from the deep flexor tendons in the palm.', 'Lumbricals that reach into the carpal tunnel can add to pressure on the median nerve.')
add('pq', 'Pronator quadratus', FM, MUS, 'A flat muscle in front of the distal radius and ulna.', 'Supplied by the anterior interosseous nerve; isolated edema here suggests a lesion of this nerve. The fat stripe in front of it bulges when a fracture bleeds.')
add('fdsm', 'Flexor digitorum superficialis muscle', FM, MUS, 'The lowest fibers around the superficial flexor tendons.', 'Muscle that reaches into the carpal tunnel is a normal variant.')
add('fdpm', 'Deep flexor muscles', FM, MUS, 'Flexor digitorum profundus and flexor pollicis longus, in front of the pronator quadratus.', 'The two have no visible border here and share one label.')
add('fcum', 'Flexor carpi ulnaris muscle', FM, MUS, 'Its fibers reach far down along the tendon.', 'Covers the ulnar nerve and artery in the forearm.')
add('aplm', 'Abductor pollicis longus and extensor pollicis brevis muscles', FM, 'Bright here, about 500, near the coil', 'Cross over the radial wrist extensors on their way to compartment 1.', 'The crossing is the site of intersection syndrome.')
add('eipl', 'Extensor indicis and extensor pollicis longus muscles', FM, MUS, 'Deep muscles on the back of the forearm, beneath the extensor digitorum tendons.', 'Muscle fibers of the extensor indicis often reach the level of the wrist joint, a normal finding.')
add('ecum', 'Extensor carpi ulnaris muscle', FM, 'Bright here, about 470', 'Only its lowest fibers are in the images.', 'The images show too little of the muscle to judge it.')
# ---- fat and skin
add('fat', 'Fat', F, FAT, 'Subcutaneous fat and the fat between muscles and tendons. Fine strands and very small vessels are included.', 'Edema makes it bright on fat-suppressed images.')
add('skin', 'Skin', F, 'Gray', 'The outermost thin layer.', 'The label is a little irregular at the surface.')
if sorted(s['k'] for s in STRUCTURES) != sorted(KEYS):
    raise SystemExit('structure list and numbers differ')
