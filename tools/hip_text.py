"""Names and teaching notes for the hip MRI atlas. Structures are listed by system; k is the key used in the label map.

hu holds the signal on this sequence (coronal 3D T1-weighted gradient echo after contrast, Dixon water image), since MRI has no Hounsfield units.
"""
SYSTEMS = {'Bones': '#c5ccd6', 'Hip joint': '#4fd8d0', 'Tendons & ligaments': '#c49bff', 'Gluteal muscles': '#ff9d7a', 'Deep rotators': '#ffc46b', 'Hip flexors & quadriceps': '#9ad48f',
           'Adductors': '#ffd0e6', 'Hamstrings': '#d9b38c', 'Vessels': '#ff6b78', 'Nerves': '#f2ec7a', 'Trunk & pelvis': '#7cc4ff', 'Fat & skin': '#a9b3a0'}
STRUCTURES = []
# the number of a structure in the label volume made by segment_hip.py
NUMBER = {}


def add(k, en, sys, hu, tip, path):
    NUMBER[k] = len(STRUCTURES) + 1
    STRUCTURES.append(dict(k=k, en=en, sys=sys, hu=hu, tip=tip, path=path))


B, J, T, G, R, Q, A, H, V, N, P, F = SYSTEMS
MARROW = 'Dark, because this image holds only the water signal and adult marrow here is mostly fat'
CORT = 'Black on every sequence'
MUS = 'Intermediate, the reference tissue here (about 400)'
TEND = 'Dark'
ART = 'Bright after contrast, about the same as the veins or a little less'
VEIN = 'Bright after contrast'
FAT = 'Dark on this image, because fat signal is removed'

# ---- bones
add('femur', 'Femur (marrow)', B, MARROW, 'Head, neck, greater and lesser trochanter and upper shaft. They share one label because no border between them is visible. The neck joins the head to the trochanters; iliopsoas attaches to the lesser trochanter at the back and inner side.',
    'Osteonecrosis starts in the anterosuperior part of the head: look for a band of low signal around a piece of marrow under the joint surface. Stress fractures of the upper (tension) side of the neck can displace. A bump at the anterosuperior head-neck junction is cam morphology; an alpha angle of 60° or more is a common cutoff.')
add('fcort', 'Femoral cortex', B, CORT, 'The dense outer layer. It is thick around the shaft and along the inner side of the neck, and very thin over the head and the greater trochanter.',
    'On fluid-sensitive images, bright signal on either side of a dark cortex is an early sign of stress injury. Thin parts of the cortex are not labeled separately.')
add('hip', 'Hip bone', B, MARROW, 'Ilium above, ischium behind and below, pubis in front. The three meet in the acetabulum and share one label because no border is visible in adults.',
    'The lateral center-edge angle tells how well the acetabular roof covers the head: below 20° is generally called dysplasia. In older people with groin pain, look for insufficiency fractures of the pubic rami together with one in the sacrum.')
add('roof', 'Subchondral plate of the acetabular roof', B, CORT, 'The dense line of bone above the cartilage, where most of the load passes.',
    'Cysts and edema just above it point to cartilage loss or a labral tear. The labrum itself is not labeled, because its outline is not visible on this scan. A smooth pit at the 12 o’clock position can be a normal supra-acetabular fossa.')
add('sacrum', 'Sacrum', B, MARROW, 'Only its left half is in this volume. Its ala meets the ilium at the sacroiliac joint.', 'Hip or buttock pain can come from here. Look for a vertical line of low signal in the ala (insufficiency fracture) and for edema beside the joint (sacroiliitis).')
add('sfor', 'Fat in the sacral foramina', B, FAT, 'The openings of the sacrum. The sacral nerve roots pass through them, surrounded by fat.', 'Loss of this fat on one side is a sign of a tumor or a cyst of the nerve root. A sacral fracture through the foramina can injure the roots.')
# ---- hip joint
add('cart', 'Articular cartilage of the hip', J, 'Bright, clearly brighter than muscle', 'The cartilage of the head and that of the acetabulum touch each other and cannot be told apart on this scan, so they share one label. The acetabular part is a horseshoe open at the bottom.',
    'Loss of cartilage usually begins in the upper outer part. The cartilage is thin and curved, so slices that cut it obliquely make it look too thick.')
add('fossa', 'Acetabular fossa (fat pad)', J, FAT, 'The bare floor of the acetabulum inside the cartilage horseshoe. It holds fat and the ligament of the head of the femur.', 'It is not a cartilage defect. Loose bodies and synovitis hide here; fluid in the fossa may be the only sign of a small effusion.')
add('teres', 'Ligament of the head of the femur (fovea)', J, 'Intermediate', 'Runs from the lower edge of the acetabulum to the fovea, a small pit in the head. The label marks its end in and next to the fovea.', 'Do not mistake the fovea for an erosion or a small osteochondral lesion. After a dislocation, look for a torn ligament and for loose bodies in the fossa.')
add('ilf', 'Iliofemoral ligament and anterior capsule', J, 'Slightly darker than muscle; dark on T1', 'A thick band from the anterior inferior iliac spine and the rim of the acetabulum to the intertrochanteric line. It is the strongest ligament of the hip.',
    'It limits extension and outward rotation. The front recess between it and the neck is the best place to look for an effusion.')
add('capp', 'Posterior capsule and synovium', J, 'Slightly brighter than muscle after contrast', 'The thin back part of the capsule. It ends on the back of the neck, above the trochanteric crest, so the outer part of the neck lies outside the joint behind.',
    'It can tear in a posterior dislocation. Capsule and synovium cannot be told apart here.')
add('symph', 'Pubic symphysis', J, 'Intermediate', 'The fibrocartilage disc between the two pubic bones. Only its left half is in this volume.', 'Edema beside it in athletes points to osteitis pubis or to an injury of the plate shared by rectus abdominis and adductor longus.')
add('sij', 'Sacroiliac joint', J, 'Bright line between two dark bones', 'The cartilage-covered part between sacrum and ilium. Behind it lie strong ligaments.', 'The joint is only partly covered here and needs its own oblique coronal images when sacroiliitis is the question.')
# ---- tendons and ligaments
add('tpso', 'Iliopsoas tendon', T, TEND, 'Lies in the back part of the muscle and crosses directly in front of the hip joint on its way to the lesser trochanter.', 'The iliopsoas bursa lies beside it and communicates with the joint in about 15% of people. A distended bursa is a teardrop next to the tendon and can press on the femoral vein.')
add('trf', 'Rectus femoris tendon', T, TEND, 'The direct head comes from the anterior inferior iliac spine. Lower down, a dark line inside the muscle is a continuation of its tendon.', 'Avulsion of the anterior inferior iliac spine is a typical injury of adolescent football players. Strains often follow the tendon inside the muscle.')
add('tgmed', 'Gluteus medius tendon', T, 'Dark on T1; partly bright at the bone after contrast', 'Starts inside the back part of the muscle and ends on the superoposterior and lateral facets of the greater trochanter.', 'Tears of the gluteus medius and minimus tendons are a common cause of lateral hip pain, more often than bursitis alone. Look for thickening, a gap, and fatty muscle.')
add('tgmin', 'Gluteus minimus tendon', T, 'Dark on T1', 'A thin band in front of and lateral to the greater trochanter, ending on its anterior facet.', 'The iliotibial band lies outside it with only a little fat and the bursae between. Tears usually begin on the deep side of the tendon.')
add('toi', 'Obturator internus tendon', T, 'Dark on T1', 'Passes behind the hip joint between the two gemelli to the inner side of the greater trochanter.', 'A landmark behind the joint: surgeons cut it in the posterior approach to the hip and turn it back to protect the sciatic nerve.')
add('itb', 'Iliotibial band', T, TEND, 'The thick lateral part of the fascia lata. Tensor fasciae latae and most of gluteus maximus pull on it, and it glides over the greater trochanter.', 'With an external snapping hip, the band or the front edge of gluteus maximus may be thickened next to the trochanter. The upper and lower ends of the label are approximate.')
add('tham', 'Common hamstring origin', T, TEND, 'The tendons of semitendinosus, the long head of biceps and semimembranosus on the ischial tuberosity.', 'Fluid between tendon and bone suggests a tear. Report how many of the three tendons are torn and how far they have retracted, because this guides the decision to operate.')
add('tsm', 'Semimembranosus tendon', T, TEND, 'A flat tendon in front of semitendinosus. The muscle belly starts lower in the thigh, so only the tendon is seen here.', 'Its origin is separate, lateral to the conjoined tendon of semitendinosus and biceps.')
add('tbf', 'Conjoined tendon of biceps femoris and semitendinosus', T, TEND, 'A dark band between the two muscles just below the ischial tuberosity.', 'The sciatic nerve runs just lateral to it. After a tear, scar can tether the nerve.')
add('ssl', 'Sacrospinous ligament and coccygeus', T, 'Similar to muscle, with dark strands', 'A thin band from the lower sacrum to the ischial spine. Ligament and muscle lie on each other and share one label.', 'It separates the greater from the lesser sciatic foramen. The pudendal nerve bends around its lateral end and is blocked there.')
# ---- gluteal muscles
add('gmax', 'Gluteus maximus', G, MUS, 'The largest and most superficial buttock muscle. It passes to the iliotibial band and to the gluteal tuberosity of the femur.', 'The inferior gluteal vessels on its deep surface and the fat plane in front of it lead to the sciatic nerve.')
add('gmed', 'Gluteus medius', G, MUS, 'A fan between the ilium and the greater trochanter that keeps the pelvis level while walking.', 'Compare its size and fat content with the other side: atrophy points to a chronic tendon tear or a lesion of the superior gluteal nerve.')
add('gmin', 'Gluteus minimus', G, MUS, 'Lies under gluteus medius, directly on the ilium and the hip joint capsule, and ends at the anterior facet of the greater trochanter.', 'Fatty change of its front part is common with age. In front, its border with gluteus medius is only partly visible on this scan.')
add('tfl', 'Tensor fasciae latae', G, 'Intermediate, streaked with dark fat', 'A short muscle from the anterior superior iliac spine to the iliotibial band.', 'It may become larger on the side of a gluteal tendon tear; do not mistake this for a mass. It borders the interval used for the direct anterior approach to the hip.')
# ---- deep rotators
add('piri', 'Piriformis', R, MUS, 'Runs from the front of the sacrum through the greater sciatic foramen to the greater trochanter. The superior gluteal vessels leave above it; the inferior gluteal vessels and the sciatic nerve usually leave below it.', 'In some people part of the sciatic nerve passes through the muscle. A difference in size between the sides is common and proves nothing by itself.')
add('obti', 'Obturator internus', R, MUS, 'Lines the inside of the obturator foramen, then turns around the ischium through the lesser sciatic foramen.', 'A good landmark for the side wall of the pelvis. Swelling here may be the only sign of an acetabular fracture or of an infection of the pelvic wall.')
add('gemo', 'Gemelli and obturator internus, outer part', R, MUS, 'The superior and inferior gemellus lie above and below the obturator internus tendon behind the hip joint. The three run together to the greater trochanter.', 'Their borders are not visible on this scan, so they share one label. The sciatic nerve crosses behind them.')
add('obte', 'Obturator externus', R, MUS, 'Covers the outside of the obturator foramen and passes below and behind the femoral neck.', 'Its tendon crosses behind the neck. A bursa beside it can communicate with the hip joint and be taken for a cyst.')
add('qf', 'Quadratus femoris', R, MUS, 'A flat muscle between the ischial tuberosity and the back of the femur.', 'Edema here with a narrow gap between ischium and lesser trochanter suggests ischiofemoral impingement. In one meta-analysis a gap of 15 mm or less was suggestive, but the width changes with the rotation of the leg.')
# ---- hip flexors and quadriceps
add('iliacus', 'Iliacus and lower iliopsoas', Q, MUS, 'Fills the inner surface of the ilium. Psoas joins it at the groin, and the two pass over the front of the hip as the iliopsoas.', 'A hematoma in patients taking anticoagulants can press on the femoral nerve, which runs in the groove between iliacus and psoas. Below the hip joint the label holds both muscles.')
add('psoas', 'Psoas major', Q, MUS, 'Comes from the lumbar spine and follows the pelvic brim. Below the pelvic brim most of it turns into tendon.', 'Infection of a lumbar disc can travel along the muscle to the groin.')
add('sart', 'Sartorius', Q, MUS, 'A strap from the anterior superior iliac spine that crosses the thigh to the inner side of the knee.', 'It forms the lateral border of the femoral triangle and covers the femoral vessels below it. In adolescents it can pull off the anterior superior iliac spine.')
add('rf', 'Rectus femoris', Q, MUS, 'The only part of the quadriceps that crosses the hip. It lies between sartorius and tensor fasciae latae.', 'Two tendons enter the muscle, so a strain can lie deep inside it and look like a ring or a mass.')
add('vl', 'Vastus lateralis', Q, MUS, 'The largest part of the quadriceps. It starts at the lower edge of the greater trochanter.', 'Its border with vastus intermedius is visible only where fat or vessels separate them; elsewhere the line is approximate.')
add('vi', 'Vastus intermedius with upper vastus medialis', Q, MUS, 'Covers the front and lateral surface of the femoral shaft under rectus femoris.', 'Vastus medialis begins on the inner side of the shaft and has no visible border here, so both share one label.')
# ---- adductors
add('pect', 'Pectineus', A, MUS, 'A flat muscle from the superior pubic ramus to the femur just below the lesser trochanter. It forms the floor of the femoral triangle together with iliopsoas.', 'An obturator hernia lies between pectineus and obturator externus: look for a bowel loop there in thin older women with bowel obstruction.')
add('addl', 'Adductor longus', A, MUS, 'The most anterior adductor. It starts with a tendon on the body of the pubis, just below the crest.', 'The usual site of a groin strain. Its origin continues into the fibers of rectus abdominis in front of the pubis, and an injury often involves this whole plate.')
add('addb', 'Adductor brevis', A, MUS, 'Lies behind adductor longus and pectineus. The anterior and posterior branches of the obturator nerve pass in front of it and behind it.', 'Its borders are only partly visible here. Follow the thin fat line that carries the obturator branches.')
add('addm', 'Adductor magnus', A, MUS, 'The largest adductor, from the inferior ramus and the ischial tuberosity to the whole length of the femoral shaft. Its back part works like a hamstring.', 'The back part starts next to the hamstring tendons and can be mistaken for an intact tendon after an avulsion.')
add('grac', 'Gracilis', A, MUS, 'The thin, innermost muscle of the thigh.', 'Its tendon is often taken as a graft at the knee. At its origin, look for a stress reaction of the inferior pubic ramus.')
# ---- hamstrings
add('st', 'Semitendinosus', H, MUS, 'The most medial and superficial hamstring at this level. It keeps its muscle bulk close to the ischial tuberosity.', 'The upper part of the muscle can be injured on its own at the tuberosity.')
add('bf', 'Biceps femoris, long head', H, MUS, 'Shares its tendon with semitendinosus and starts lower. It crosses behind the sciatic nerve.', 'The most often strained hamstring in sprinters, usually along the tendon inside the muscle.')
# ---- vessels
add('cia', 'Common iliac artery', V, ART, 'Divides into the external and internal iliac arteries in front of the sacroiliac joint.', 'The ureter crosses in front of this division. Follow it here when the ureter is wide.')
add('civ', 'Common iliac vein', V, VEIN, 'Formed by the external and internal iliac veins, behind and medial to the artery.', 'On the left the right common iliac artery crosses in front of the vein and can compress it (May-Thurner), a cause of thrombosis of the left leg.')
add('iiv', 'Internal iliac vein', V, VEIN, 'Drains the pelvis and the buttock. Only its upper trunk is labeled; the branches lie with the other small vessels.', 'Pelvic vein thrombosis can begin here without a clot in the leg.')
add('eia', 'External iliac artery', V, ART, 'Follows the inner edge of psoas to the inguinal ligament.', 'The inferior epigastric and deep circumflex iliac arteries mark the change to the femoral artery.')
add('eiv', 'External iliac vein', V, VEIN, 'Lies behind and medial to the artery.', 'Lymph nodes of the obturator group lie between this vein and the side wall of the pelvis.')
add('cfa', 'Common femoral artery', V, ART, 'Begins at the inguinal ligament, in front of the femoral head, and divides a few centimeters lower.', 'Puncture for a catheter is done over the femoral head, where the artery can be pressed against bone.')
add('sfa', 'Superficial femoral artery', V, ART, 'The continuation of the femoral artery after the deep branch leaves. It runs under sartorius toward the knee.', 'The name misleads: the vein beside it, sometimes called the superficial femoral vein, belongs to the deep veins.')
add('dfa', 'Deep femoral vessels', V, ART, 'The main supply of the thigh muscles. The artery leaves the back and lateral side of the femoral artery and runs down close to the femur.', 'Artery and vein lie close together and share one label.')
add('mcf', 'Medial circumflex femoral vessels', V, ART, 'Pass backward between pectineus and iliopsoas. The deep branch of the artery is the main supply of the femoral head.', 'The branches climb along the back of the neck inside the capsule, so a displaced neck fracture or a dislocation can cut off the blood supply of the head.')
add('lcf', 'Lateral circumflex femoral vessels', V, ART, 'Run laterally behind sartorius and rectus femoris, with branches up, across and down.', 'They cross the field of the direct anterior approach to the hip and are tied or coagulated there.')
add('alcf', 'Ascending branch of the lateral circumflex vessels', V, ART, 'Climbs between rectus femoris and tensor fasciae latae in front of the iliofemoral ligament.', 'It lies directly in the interval of the direct anterior approach and is tied or coagulated there.')
add('dlcf', 'Descending branch of the lateral circumflex vessels', V, ART, 'Runs down behind rectus femoris and between vastus lateralis and vastus intermedius.', 'Its perforating branches supply the anterolateral thigh flap.')
add('fv', 'Common femoral and femoral vein', V, VEIN, 'Medial to the artery at the groin and behind it lower in the thigh. It takes in the great saphenous vein at the front.', 'Check it on every hip MRI: a deep vein thrombosis can explain a swollen painful thigh.')
add('gsv', 'Great saphenous vein', V, VEIN, 'Climbs in the subcutaneous fat of the inner thigh and joins the femoral vein below the inguinal ligament.', 'The superficial inguinal lymph nodes lie around its upper end.')
add('sga', 'Superior gluteal vessels', V, ART, 'Leave the pelvis above piriformis and run between gluteus medius and minimus, with the superior gluteal nerve.', 'Fractures through the greater sciatic notch can tear the artery and cause heavy bleeding.')
add('iga', 'Inferior gluteal vessels', V, ART, 'Leave the pelvis below piriformis and run on the deep surface of gluteus maximus, medial to the sciatic nerve.', 'Follow them to find the lower part of the greater sciatic foramen. Only the larger parts are labeled.')
add('oba', 'Obturator vessels', V, ART, 'Run along the side wall of the pelvis to the obturator canal, together with the obturator nerve.', 'A connection to the external iliac or epigastric vessels behind the superior ramus (corona mortis) can bleed in pelvic fractures and surgery.')
add('pud', 'Internal pudendal vessels', V, ART, 'Leave the pelvis below piriformis, bend around the ischial spine and run forward in a canal on the inner surface of obturator internus (Alcock canal), with the pudendal nerve.', 'The nerve itself is not visible here; the vessels show where to look for it.')
add('iev', 'Inferior epigastric vessels', V, ART, 'Climb from the end of the external iliac vessels behind rectus abdominis.', 'An indirect inguinal hernia leaves lateral to them, a direct one medial to them.')
add('small', 'Small deep vessels', V, 'Bright after contrast', 'Branches and veins between the muscles that are not named one by one.', 'Bright lines that continue on several slices are vessels; do not take them for enhancing lesions.')
add('svein', 'Superficial veins', V, VEIN, 'Veins in the subcutaneous fat, in front mainly branches that join the great saphenous vein.', 'Small superficial inguinal lymph nodes look similar on one slice; scroll to see whether the spot continues.')
# ---- nerves
add('scia', 'Sciatic nerve', N, 'Similar to muscle or slightly darker, with fine bundles', 'Runs down between the ischial tuberosity and the greater trochanter, behind quadratus femoris, then lateral to the hamstring tendons.', 'Labeled only below the level of the ischial tuberosity, where its outline is clear. A dedicated nerve study uses fat-suppressed T2-weighted images.')
# ---- trunk and pelvis
add('rab', 'Rectus abdominis', P, MUS, 'The straight abdominal muscle, ending on the pubic crest.', 'Its fibers join the origin of adductor longus in front of the pubis; injuries here cause athletic groin pain.')
add('obl', 'Lateral abdominal wall muscles', P, MUS, 'External and internal oblique, joined to the iliac crest and the inguinal ligament. Lower down the label also holds transversus.', 'An iliac crest contusion (hip pointer) is bleeding where these muscles attach.')
add('tra', 'Transversus abdominis', P, MUS, 'The innermost of the three flat muscles of the abdominal wall. It is labeled in the upper slices, where a line separates it from the obliques.', 'The plane outside it carries the nerves of the abdominal wall and is used for blocks.')
add('es', 'Back muscles over the sacrum', P, MUS, 'The lower end of erector spinae and multifidus.', 'Fat replaces much of this muscle with age.')
add('lev', 'Levator ani', P, MUS, 'A thin sheet from the side wall of the pelvis to the anal canal. It is the floor of the pelvis and the roof of the ischioanal fossa.', 'An abscess above it and one below it are drained in different ways, so state the side of the levator.')
add('blad', 'Urinary bladder', P, 'Contrast in the urine is bright at the back and dark where it is concentrated', 'Lies behind the pubis. Contrast medium settles in layers in the urine.', 'The layers and dark streaks in the bladder are contrast and motion effects, not disease.')
add('uter', 'Uterus, left adnexa and vagina', P, 'Varies', 'Between bladder and rectum. They share one label, with the urethra below, because no clear border between them is visible here.', 'This patient had endometrial cancer, so the uterus is not normal and is not teaching anatomy here.')
add('rlig', 'Round ligament of the uterus', P, 'Similar to muscle', 'Runs from the corner of the uterus to the deep inguinal ring.', 'Follow it to find the deep inguinal ring in a woman.')
add('rect', 'Rectum and anal canal', P, 'Bright wall after contrast, dark content', 'In front of the sacrum, passing through the levator ani at its lower end.', 'The fat around it (mesorectum) is bounded by a thin fascia that is not labeled.')
add('sigm', 'Descending and sigmoid colon', P, 'Bright wall after contrast', 'Comes down in front of iliacus and psoas and turns into the pelvis.', 'Diverticulitis next to iliopsoas can cause hip pain and a painful extension of the hip.')
add('pelvis', 'Other bowel loops', P, 'Varies', 'Small bowel and other loops that are only partly covered.', 'On any hip MRI, look through the visible pelvis for unexpected findings.')
# ---- fat and skin
add('dfat', 'Fat between the muscles and in the pelvis', F, FAT, 'Separates the muscles and carries vessels and nerves.', 'Its planes show the borders of the muscles. Loss of a plane is an early sign of edema, infection or tumor.')
add('sfat', 'Subcutaneous fat', F, FAT, 'The layer between skin and fascia.', 'After a shearing injury over the trochanter, look for a collection between fat and fascia (Morel-Lavallée lesion).')
add('skin', 'Skin', F, 'Thin bright line', 'The outer border of the volume. At the edges of the image it is cut off.', 'Look for a sinus tract or an ulcer over the trochanter and the ischium in patients who cannot move.')
