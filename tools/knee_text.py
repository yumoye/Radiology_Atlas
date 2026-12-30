"""Names and teaching notes for the knee MRI atlas. Structures are listed by system; k is the key used in the label map.

hu holds the signal on this sequence (3D double-echo steady state with water excitation), since MRI has no Hounsfield units.
"""
SYSTEMS = {'Menisci': '#ffd0e6', 'Cartilage': '#4fd8d0', 'Ligaments & retinacula': '#ffc46b', 'Tendons': '#c49bff', 'Vessels': '#ff6b78', 'Nerves': '#f2ec7a',
           'Bones': '#c5ccd6', 'Thigh muscles': '#ff9d7a', 'Leg muscles': '#9ad48f', 'Joint fluid': '#7cc4ff', 'Capsule & synovium': '#d9b38c', 'Fat & skin': '#a9b3a0'}
STRUCTURES = []
# the number of a structure in the working label volume made by segment_knee.py
NUMBER = {}


def add(number, k, en, sys, hu, tip, path):
    NUMBER[k] = number
    STRUCTURES.append(dict(k=k, en=en, sys=sys, hu=hu, tip=tip, path=path))


M, C, L, T, V, N, B, TH, LE, J, K, F = SYSTEMS
MARROW = 'Dark on this sequence: water excitation removes the signal of fatty marrow, and cortical bone is dark on every sequence'
CART = 'Bright, often with layers. Joint fluid is brighter still'
MEN = 'Darker than cartilage and fluid'
LIG = 'Dark to intermediate'
TEND = 'Dark'
MUS = 'Intermediate to bright, the reference tissue here (about 400)'
FAT = 'Dark on this sequence, because water excitation removes fat signal'
FLOW = 'Varies with flow; here gray with a darker or brighter wall'
NERVE = 'Intermediate, with fine bundles inside'

# ---- menisci
add(37, 'lm_ant', 'Lateral meniscus, anterior horn', M, MEN, 'The front third of the lateral meniscus. Its root attaches in front of the lateral tibial spine, next to the tibial attachment of the ACL.',
    'Fibers of the ACL can mix with the root, which gives it a striped look that is not a tear. The transverse ligament where it meets the horn can also look like a tear; follow it across the front of the knee.')
add(38, 'lm_body', 'Lateral meniscus, body', M, MEN, 'The middle third. On coronal slices it is a small dark triangle at the outer edge of the lateral compartment.',
    'The lateral meniscus is rounder than the medial one and nearly even in width. If the body reaches far into the compartment or shows on too many sagittal slices, think of a discoid meniscus.')
add(39, 'lm_post', 'Lateral meniscus, posterior horn', M, MEN, 'The back third. The popliteus tendon passes between it and the capsule, so the horn is not fixed there. Meniscofemoral ligaments can run from it to the medial femoral condyle.',
    'The popliteus tendon sheath and the origin of a meniscofemoral ligament both imitate a tear. Look closely here when the ACL is torn, because tears of this horn and its root are easy to miss.')
add(72, 'lm_aroot', 'Lateral meniscus, anterior root', M, MEN, 'Fixes the anterior horn to the tibia in front of the lateral spine, beside the tibial attachment of the ACL.',
    'ACL fibers mix with it, so stripes here are usually normal. The border between root and ACL is approximate.')
add(73, 'lm_proot', 'Lateral meniscus, posterior root', M, MEN, 'Fixes the posterior horn to the tibia behind the lateral spine, in front of the PCL attachment.',
    'Tears here often come with an ACL tear. Check the root on every coronal slice behind the spines.')
add(40, 'mm_ant', 'Medial meniscus, anterior horn', M, MEN, 'The front third of the medial meniscus, narrower than the posterior horn. Its root attaches at the front edge of the tibial plateau.',
    'Isolated tears here are uncommon. If the anterior horn looks too large, search for a flipped fragment from the posterior horn.')
add(41, 'mm_body', 'Medial meniscus, body', M, MEN, 'The middle third. It is joined to the deep layer of the medial collateral ligament and moves less than the lateral meniscus.',
    'Measure extrusion here on a coronal slice: 3 mm or more beyond the edge of the tibia is abnormal and should prompt a search for a root tear or degeneration.')
add(42, 'mm_post', 'Medial meniscus, posterior horn', M, MEN, 'The largest part of the medial meniscus, clearly bigger than the anterior horn on sagittal slices. Its root attaches just in front of the PCL.',
    'The most common site of meniscal tears. A horn that is no larger than the anterior horn suggests a missing fragment. Check the root on coronal slices.')
add(74, 'mm_aroot', 'Medial meniscus, anterior root', M, MEN, 'Fixes the anterior horn to the front edge of the tibia, in front of the ACL attachment.',
    'The position of this attachment varies between people. The label is thin and its lower end is approximate.')
add(75, 'mm_proot', 'Medial meniscus, posterior root', M, MEN, 'Fixes the posterior horn to the tibia behind the medial spine, just in front of the PCL.',
    'A root tear works like loss of the whole meniscus. Look for a gap on coronal slices, a missing meniscus on one sagittal slice (ghost sign) and extrusion of the body.')
# ---- cartilage
add(31, 'c_troch', 'Cartilage of the trochlea', C, CART, 'Covers the groove in which the patella slides. The lateral side is larger and higher and helps to keep the patella in place.',
    'Defects are easy to miss on coronal slices; use axial and sagittal ones. A shallow or flat groove (trochlear dysplasia) favors patellar dislocation.')
add(32, 'c_lfc', 'Cartilage, lateral femoral condyle', C, CART, 'Covers the lower and back surface of the lateral condyle. It continues in front into the trochlea without a visible border.',
    'After ACL injury, look for cartilage and bone damage near the shallow notch in the middle of this condyle (terminal sulcus).')
add(33, 'c_mfc', 'Cartilage, medial femoral condyle', C, CART, 'Covers the lower and back surface of the medial condyle. It continues in front into the trochlea without a visible border.',
    'A frequent site of early osteoarthritis. The side facing the notch is the classic site of osteochondritis dissecans.')
add(34, 'c_lt', 'Cartilage, lateral tibial plateau', C, CART, 'Covers the slightly convex lateral plateau. It is thick near the center.',
    'The thick center helps you see surface defects, but where cartilage touches cartilage the border is hard to draw. This also applies to the labels in this atlas.')
add(35, 'c_mt', 'Cartilage, medial tibial plateau', C, CART, 'Covers the slightly concave medial plateau. It is thinner than the lateral tibial cartilage.',
    'Compare it with the opposite femoral cartilage. Loss on both sides together with meniscal extrusion is typical of medial osteoarthritis.')
add(36, 'c_pat', 'Cartilage of the patella', C, CART, 'Among the thickest cartilage in the body. A vertical ridge separates the larger lateral facet from the medial facet.',
    'Assess it on axial slices. Loss of cartilage here is common when the patella tilts or sits too far to the lateral side.')
# ---- ligaments
add(43, 'acl', 'Anterior cruciate ligament (ACL)', L, 'Intermediate and striped: fat and fluid lie between its fiber bundles', 'Runs from the inner side of the lateral femoral condyle forward, down and medially to the tibia in front of the spines. It has an anteromedial and a posterolateral bundle. It stops the tibia from sliding forward and limits rotation.',
    'Normal fibers are straight and about as steep as the roof of the notch, or steeper. Signs of a tear are fibers that are interrupted, wavy or too flat. The ACL is normally brighter and more striped than the PCL.')
add(44, 'pcl', 'Posterior cruciate ligament (PCL)', L, 'Usually dark and even; gray here because this sequence has a short echo time', 'Runs from the inner side of the medial femoral condyle back and down to a hollow at the back of the tibia below the joint line. It is thicker than the ACL and curves gently when the knee is straight.',
    'A torn PCL often looks thick and bright but not interrupted. A front-to-back thickness of 7 mm or more suggests a tear. A strongly bent PCL can be an indirect sign of an ACL tear.')
add(45, 'mcl', 'Medial collateral ligament (MCL)', L, LIG, 'The superficial layer runs from the medial epicondyle to the tibia, 6–7 cm below the joint line and deep to the pes anserinus. The deep layer is a thickening of the capsule joined to the meniscus.',
    'Most tears are near the femoral attachment. Fluid around intact fibers means a mild sprain. The outline here shows mainly the superficial layer, and its lower end is approximate.')
add(46, 'lcl', 'Lateral collateral ligament (LCL)', L, LIG, 'A cord from the lateral epicondyle, down and back to the head of the fibula, where it joins the biceps femoris tendon. It is not attached to the lateral meniscus.',
    'It runs obliquely, so one coronal slice never shows all of it; follow it on axial slices. An LCL tear rarely comes alone: check the popliteus, the biceps tendon and the peroneal nerve. The course drawn here is approximate.')
add(49, 'itb', 'Iliotibial band', L, 'Dark', 'The thick lateral part of the fascia lata. It ends on the front of the lateral tibia at the Gerdy tubercle.',
    'Edema between the band and the lateral epicondyle suggests iliotibial band friction syndrome. Do not mistake normal fluid in the lateral joint recess for it.')
add(55, 'lret', 'Lateral patellar retinaculum', L, LIG, 'Fibrous sheet from the lateral edge of the patella to the iliotibial band.',
    'It may be tight and thick when the patella tilts to the lateral side. The borders here are approximate.')
add(56, 'mret', 'Medial patellar retinaculum', L, LIG, 'Fibrous sheet from the medial edge of the patella to the medial side of the femur and tibia. The medial patellofemoral ligament (MPFL) lies at its upper part, deep to the vastus medialis.',
    'The MPFL is the main restraint against lateral dislocation and is usually torn when the patella dislocates. It is not outlined separately here.')
add(99, 'iom', 'Interosseous membrane', L, 'Thin dark line', 'A fibrous sheet between tibia and fibula. It separates the anterior from the deep posterior compartment of the leg.',
    'The anterior tibial vessels pass forward above its upper edge. Only the upper end is in these images, and it is drawn slightly too thick.')
# ---- tendons
add(47, 'quad', 'Quadriceps tendon, front layer (rectus femoris)', T, 'Dark layers with thin bright lines between them', 'The front layer comes from the rectus femoris. The whole tendon joins the four parts of the quadriceps to the upper pole of the patella. Usually three layers are visible: rectus femoris in front, vastus medialis and lateralis in the middle, vastus intermedius behind.',
    'Thin lines of fat between the layers are normal. A partial tear interrupts one layer; a complete tear leaves a gap filled with fluid and lets the patella drop.')
add(48, 'patl', 'Patellar tendon (patellar ligament)', T, TEND, 'Runs from the lower pole of the patella to the tibial tuberosity, in front of the infrapatellar fat pad.',
    'A slightly brighter spot at either end can be a normal effect of the angle to the magnetic field. Thickening at the lower pole suggests jumper’s knee.')
add(50, 'bft', 'Biceps femoris tendon', T, 'Dark to intermediate, striped near the fibula', 'Reaches the head of the fibula, where it joins the LCL. Some fibers continue to the tibia.',
    'The common peroneal nerve runs along its medial edge. An avulsed tip of the fibula (arcuate sign) points to injury of the posterolateral corner.')
add(51, 'smt', 'Semimembranosus tendon', T, TEND, 'A thick tendon that divides into several arms at the back and medial side of the tibia, just below the joint line.',
    'A Baker cyst reaches out between this tendon and the medial head of the gastrocnemius. The tendon lies in dark fat on this sequence, so its outline here is approximate.')
add(52, 'stt', 'Semitendinosus tendon', T, TEND, 'A long, round tendon behind the semimembranosus. It goes round the medial side of the knee to the pes anserinus.',
    'It is a common graft for ACL reconstruction, so it may be missing after surgery. Only the upper part, where it stands out from the fat, is labeled.')
add(53, 'grt', 'Gracilis tendon', T, TEND, 'A thin tendon between sartorius and semitendinosus on its way to the pes anserinus.',
    'Often taken together with the semitendinosus as a graft. Only a short part is labeled.')
add(54, 'popt', 'Popliteus tendon', T, LIG, 'Starts in a groove on the lateral femoral condyle below the LCL, enters the joint and passes behind the lateral meniscus to its muscle at the back of the tibia.',
    'Fluid around it where it passes the meniscus is normal and can look like a tear of the posterior horn. A tear of its muscle or tendon is part of a posterolateral corner injury.')
# ---- vessels
add(59, 'popa', 'Popliteal artery', V, FLOW, 'Continues the femoral artery below the adductor hiatus. It is the deepest of the large structures in the popliteal fossa, close to the capsule of the joint.',
    'Its normal diameter is about 0.7–1.1 cm. Aneurysms are on both sides in about half of the patients. The artery is at risk in knee dislocation; use MR or CT angiography if in doubt.')
add(60, 'popv', 'Popliteal vein', V, FLOW, 'Lies behind the artery, between it and the tibial nerve. In this knee it moves from the lateral side of the artery above to a place behind it at the joint.',
    'Doubling is a common variant. Lack of dark flow on MRI does not prove thrombosis; confirm with ultrasound. The label stops below the joint, where the vein divides into small branches.')
add(61, 'ssv', 'Small saphenous vein', V, 'Bright, because flow is slow', 'Climbs in the midline of the calf in the groove between the two heads of the gastrocnemius, then dips through the fascia and joins the popliteal vein.',
    'The height of the junction varies a lot. The sural nerve runs beside it.')
add(62, 'gsv', 'Great saphenous vein', V, 'Bright to intermediate', 'The long superficial vein of the lower limb. At the knee it lies in the subcutaneous fat on the back of the medial side, near the saphenous nerve.',
    'Look for wide or doubled veins in varicose disease. It was identified here by its position; the vein was not followed above or below the knee.')
add(63, 'pasv', 'Posterior accessory saphenous vein', V, 'Bright, because flow is slow', 'A superficial vein behind the great saphenous vein that usually drains into it.',
    'Superficial veins vary greatly between people. The name is the most likely one from its position, not proven in this case.')
add(89, 'slgv', 'Superior lateral genicular vessels', V, 'Bright, because flow is slow', 'Branches of the popliteal vessels that wind round the femur above the lateral condyle and join the network around the knee.',
    'Bright tubes in the fat above the condyle are normal. Only the clearly visible parts are labeled; artery and veins are not separated.')
add(90, 'smgv', 'Superior medial genicular vessels', V, 'Bright, because flow is slow', 'Branches of the popliteal vessels that wind round the femur above the medial condyle, deep to the hamstring tendons.',
    'Only the clearly visible parts are labeled. The name is based on position.')
add(102, 'mgv', 'Middle genicular vessels', V, 'Bright, winding tube', 'Leave the popliteal vessels behind the joint, pierce the posterior capsule and supply the cruciate ligaments.',
    'Do not mistake a bright vessel in the notch for fluid or a torn fiber.')
# ---- nerves
add(57, 'tn', 'Tibial nerve', N, NERVE, 'The larger end branch of the sciatic nerve. It runs straight down the popliteal fossa behind the vein, so it is the most superficial of the three main structures.',
    'From back to front the order is nerve, vein, artery. Look for a ganglion or a nerve sheath tumor along it. The nerve is not labeled below the joint, where it cannot be separated from its muscular branches.')
add(58, 'cpn', 'Common peroneal nerve', N, NERVE, 'The smaller end branch of the sciatic nerve. It follows the medial edge of the biceps femoris to the back of the fibular head and winds round the fibular neck.',
    'At the fibular neck it is easily damaged by fractures, casts or ganglia, which causes foot drop. Only the upper part, where it stands out from the fat, is labeled.')
# ---- bones
add(20, 'femur', 'Femur', B, MARROW, 'The lower end of the thigh bone with its two condyles. The trochlea in front guides the patella; the epicondyles on the sides hold the LCL and the MCL; the adductor tubercle lies above the medial epicondyle.',
    'Islands of red marrow near the metaphysis are common and should stay less bright than fluid on fat-suppressed images. Bone bruises in the middle of the lateral condyle are typical of an ACL tear.')
add(23, 'tibia', 'Tibia', B, MARROW, 'The upper end of the shin bone with its two plateaus. The two spines between them separate the attachments of the cruciate ligaments. The patellar tendon ends on the tuberosity in front, the iliotibial band on the Gerdy tubercle at the front outer side.',
    'Most plateau fractures are on the lateral side. A bruise at the back edge of the lateral plateau is typical of an ACL tear.')
add(28, 'fibh', 'Fibula', B, MARROW, 'The head forms a small joint with the back of the lateral tibial condyle. The LCL and the biceps femoris attach to it. The common peroneal nerve winds round the neck below.',
    'Even a small avulsion of the head is important, because it points to injury of the posterolateral corner. With a fracture of the neck, check the ankle too (Maisonneuve fracture).')
add(30, 'patella', 'Patella', B, MARROW, 'The largest sesamoid bone, inside the extensor mechanism. The quadriceps tendon attaches to its upper end (base), the patellar tendon to its lower end (apex). The apex is outside the joint.',
    'Bruises of the medial patella and the lateral femoral condyle together mean a recent lateral dislocation. A bipartite patella has its smooth line at the upper outer corner.')
add(70, 'fabella', 'Fabella (probable)', B, 'Dark', 'A sesamoid in the lateral head of the gastrocnemius, found in about a quarter of knees.',
    'Do not mistake it for a loose body. This one is about 4 mm wide and dark on all slices; it was identified by its position, without an X-ray.')
# ---- thigh muscles
add(1, 'vm', 'Vastus medialis', TH, MUS, 'The inner part of the quadriceps. Its lowest, oblique fibers (VMO) reach the upper medial edge of the patella and lie on the MPFL.',
    'Edema at its lower edge is common after patellar dislocation.')
add(2, 'vl', 'Vastus lateralis', TH, MUS, 'The outer and largest part of the quadriceps. Only its lower end is in these images.',
    'It ends higher above the patella than the vastus medialis; this is normal.')
add(3, 'vi', 'Vastus intermedius', TH, MUS, 'The deepest part of the quadriceps, on the front of the femur. Only its lowest fibers are in these images.',
    'Fluid behind its tendon lies in the suprapatellar recess of the joint.')
add(4, 'sart', 'Sartorius', TH, MUS, 'A long strap muscle that forms the medial border of the fossa region. It stays muscular below the joint and ends in the pes anserinus.',
    'The great saphenous vein and the saphenous nerve run close to it. Follow it down to find the pes anserinus.')
add(5, 'grac', 'Gracilis', TH, MUS, 'The most superficial adductor. At this level it is a small belly behind the sartorius that turns into a thin tendon.',
    'Order from front to back at the medial knee: sartorius, gracilis, semitendinosus.')
add(18, 'am', 'Adductor magnus', TH, MUS, 'Only its lowest fibers are visible here, near the tendon that goes to the adductor tubercle.',
    'The tubercle is a landmark for the femoral attachment of the MPFL.')
add(7, 'sm', 'Semimembranosus', TH, MUS, 'The large deep muscle at the inner back of the thigh. It forms the upper medial border of the popliteal fossa.',
    'In this person its belly is large and reaches low, almost to the condyles.')
add(6, 'st', 'Semitendinosus', TH, MUS, 'Lies on the back of the semimembranosus. At this level it is a thin crescent of muscle with a round tendon.',
    'Its long tendon explains the name. A cord-like tendon behind the semimembranosus is a good starting point for reading the back of the knee.')
add(16, 'bfs', 'Biceps femoris, short head', TH, MUS, 'Comes from the back of the femur and forms the upper lateral border of the popliteal fossa. It is supplied by the common peroneal nerve, the long head by the tibial nerve.',
    'A low or thick short head can narrow the space around the common peroneal nerve.')
add(17, 'bfl', 'Biceps femoris, long head', TH, MUS, 'Lies on the back of the short head and changes into tendon above the knee.',
    'The line between the two heads is partly fused, so this border is approximate.')
# ---- leg muscles
add(8, 'mg', 'Gastrocnemius, medial head', LE, MUS, 'Comes from the back of the medial femoral condyle and forms the lower medial border of the popliteal fossa.',
    'A Baker cyst has its neck between this head and the semimembranosus. The lower end of this head is the typical site of a calf muscle tear (“tennis leg”).')
add(9, 'lg', 'Gastrocnemius, lateral head', LE, MUS, 'Comes from the back of the lateral femoral condyle and forms the lower lateral border of the popliteal fossa. In this knee a large deep belly joins it in the calf without a visible border, so both share this label.',
    'It may contain a fabella. The deep belly may be an extra head or an unusually large plantaris; the images do not settle this. In the lowest slices the border to the soleus is hard to see.')
add(10, 'sol', 'Soleus', LE, MUS, 'Lies deep to the gastrocnemius. It comes from the back of the fibular head and from the soleal line of the tibia. In this knee its bulky belly bulges above the fibular head.',
    'The popliteal vessels and tibial nerve pass under its tendinous arch. The border to the gastrocnemius is approximate in the lower slices.')
add(11, 'pop', 'Popliteus', LE, MUS, 'A flat triangle on the back of the upper tibia. Its tendon runs up through the joint to the lateral femoral condyle.',
    'It lies directly in front of the popliteal vessels. Edema at the muscle–tendon junction suggests a posterolateral corner injury.')
add(12, 'tp', 'Tibialis posterior', LE, MUS, 'The deepest muscle of the calf, between tibia and fibula. Only its upper end is visible.',
    'It belongs to the deep posterior compartment, which has to be checked in compartment syndrome.')
add(13, 'ta', 'Tibialis anterior', LE, MUS, 'The largest muscle of the anterior compartment, on the lateral surface of the tibia.',
    'With injury of the common peroneal nerve, edema and later fat appear in this muscle. The border to the extensor digitorum longus is approximate.')
add(14, 'edl', 'Extensor digitorum longus', LE, MUS, 'Lies between the tibialis anterior and the peroneus longus and comes from the lateral tibial condyle and the fibula.',
    'Its upper end is fused with the tibialis anterior, so the border is approximate.')
add(15, 'pl', 'Peroneus (fibularis) longus', LE, MUS, 'Lies on the lateral side of the fibula. The common peroneal nerve passes under its origin at the fibular neck.',
    'Nerve compression in this short tunnel weakens lifting of the foot.')
# ---- fluid, fat, skin
add(69, 'fluid', 'Joint fluid, central and posterior', J, 'The brightest tissue here', 'A little fluid in the recesses beside the condyles and around the popliteus tendon is normal. Some also lies under the medial head of the gastrocnemius.',
    'Judge an effusion in the suprapatellar recess. Fat in the fluid (a level in the recess) means a fracture that reaches the joint. Thin films of fluid between cartilage surfaces are not all labeled.')
add(92, 'flat', 'Joint fluid, lateral recess', J, 'Very bright', 'Fluid in the recess beside the lateral femoral condyle, between bone and capsule.',
    'A small amount is normal. Loose bodies like to collect here.')
add(93, 'fmed', 'Joint fluid, medial recess', J, 'Very bright', 'Fluid in the recess beside the medial femoral condyle and the patella.',
    'Look for a medial plica, a thin dark band in the fluid.')
add(94, 'subg', 'Medial subgastrocnemius bursa', J, 'Very bright', 'Fluid between the origin of the medial gastrocnemius and the back of the femur. The bursa often connects with the joint.',
    'A Baker cyst forms when fluid from here passes between the medial gastrocnemius and the semimembranosus. A small amount, as here, is common.')
add(95, 'dinf', 'Deep infrapatellar bursa', J, 'Bright', 'A small bursa between the lowest part of the patellar tendon and the tibia.',
    'A little fluid is normal. The label may include small vessels and synovium next to the bursa.')
add(71, 'ptfj', 'Proximal tibiofibular joint', J, 'Bright: cartilage and a little fluid', 'The small joint between the fibular head and the back of the lateral tibial condyle. In some people it connects with the knee joint.',
    'A ganglion from this joint can press on the common peroneal nerve.')
add(96, 'cpost', 'Posterior joint capsule', K, 'Intermediate band', 'Covers the back of both condyles and the back of the tibia. The oblique popliteal ligament and the origins of the gastrocnemius strengthen it.',
    'Rupture lets joint fluid leak behind the knee. The label is a layer of even thickness along the condyles, so it is approximate.')
add(97, 'cmed', 'Medial capsule and nearby soft tissue', K, 'Mixed: dark fat with gray bands', 'The tissue between the medial condyle and the superficial fascia. It contains the deep layer of the MCL and, higher up, the MPFL.',
    'The deep layer of the MCL and the posterior oblique ligament cannot be separated on this scan, so they share this label.')
add(98, 'clat', 'Lateral capsule and nearby soft tissue', K, 'Mixed: dark fat with gray bands', 'The tissue between the lateral condyle and the iliotibial band, with capsule, synovium and fat.',
    'Edema here after a twist, together with a Segond fracture, points to an ACL tear.')
add(103, 'notchf', 'Fat and synovium of the intercondylar notch', K, 'Mixed: dark fat, gray synovium', 'Fills the space around the cruciate ligaments. The ligaments lie inside the capsule but outside the synovial cavity.',
    'Edema or a mass behind the ACL can be a ganglion. Scar in front of the ACL graft (cyclops lesion) blocks full extension.')
add(64, 'hoffa', 'Infrapatellar (Hoffa) fat pad', F, FAT, 'Fills the space between the patellar tendon, the femur and the tibia. It lies inside the capsule but outside the synovium.',
    'Bright, edematous areas suggest impingement or recent injury. Thin bright lines and clefts inside it are normal vessels and recesses.')
add(65, 'prefem', 'Prefemoral fat', F, 'Mostly dark fat, with thin bright lines', 'Fat between the front of the femur and the suprapatellar recess.',
    'It helps to separate the recess from bone. Fluid belongs in front of this fat.')
add(66, 'pfat', 'Popliteal fat', F, FAT, 'Fat that surrounds the vessels and nerves behind the knee. It is wide in the popliteal fossa and narrow between the muscles.',
    'Search it for a Baker cyst, lymph nodes and masses. Its outer limits are partly straight cuts made for this atlas.')
add(67, 'subq', 'Subcutaneous tissue', F, 'Fat is dark here, with bright lines of connective tissue and vessels', 'Fat between skin and fascia. In front of the patella it is thin and holds the prepatellar bursa.',
    'Fluid in front of the patella suggests prepatellar bursitis.')
add(68, 'skin', 'Skin', F, 'Bright line at the surface', 'The outer layer. Its thickness here is drawn evenly and is only approximate.',
    'Skin next to the coil can look too bright; this is not disease.')
# ---- third pass: parts of the structures above and small structures between them
add(134, 'pmfl', 'Posterior meniscofemoral ligament (Wrisberg)', L, LIG, 'Runs from the posterior horn of the lateral meniscus, behind the PCL, up to the inner side of the medial femoral condyle. The ligament of Humphry is its partner in front of the PCL.',
    'Where it leaves the meniscus it can look like a tear of the posterior horn. Follow it on several slices. One MRI study found at least one of the two ligaments in 94% of knees.')
add(135, 'tlig', 'Transverse (intermeniscal) ligament', L, LIG, 'Joins the anterior horns of the two menisci across the front of the knee, behind the Hoffa fat pad. Not every knee has one.',
    'Where it meets the anterior horn of the lateral meniscus, the gap between them can look like a tear. The label is approximate.')
add(130, 'mpfl', 'Medial patellofemoral ligament (MPFL)', L, LIG, 'Runs from the femur near the adductor tubercle to the upper medial edge of the patella, deep to the oblique part of the vastus medialis.',
    'It is torn in most lateral dislocations of the patella. Follow it from the patella to the femur on axial slices. The label is approximate.')
add(124, 'quadm', 'Quadriceps tendon, middle layer (vastus medialis and lateralis)', T, 'Dark, with a thin bright line on each side', 'The middle layer comes from the vastus medialis and vastus lateralis.',
    'Check each layer down to the patella. In a partial tear often only some layers are interrupted. The label is approximate.')
add(125, 'quadd', 'Quadriceps tendon, deep layer (vastus intermedius)', T, 'Dark, next to bright synovium or fluid', 'The deepest layer comes from the vastus intermedius. The suprapatellar recess lies behind it.',
    'Do not mistake the fat pad between this layer and the patella for a tear. The label is approximate.')
add(142, 'pes', 'Pes anserinus', T, TEND, 'The joined tendons of the sartorius, gracilis and semitendinosus. They reach the inner front side of the tibia, over the lower part of the superficial MCL.',
    'Fluid between these tendons and the MCL suggests pes anserinus bursitis. The label is approximate.')
add(144, 'smi', 'Semimembranosus, inner tendon fibers', T, 'Thin dark lines inside the brighter muscle', 'Tendon fibers inside the muscle belly. The muscle fibers attach to them.',
    'Strains usually start where muscle fibers meet tendon, so look for edema along these lines.')
add(145, 'mgi', 'Gastrocnemius, medial head, inner tendon fibers', T, 'Thin dark lines inside the brighter muscle', 'Tendon fibers inside the medial head.',
    'Edema along these lines suggests a strain.')
add(149, 'lgi', 'Gastrocnemius, lateral head, inner tendon fibers', T, 'Thin dark lines inside the brighter muscle', 'Tendon fibers inside the lateral head.',
    'Edema along these lines suggests a strain.')
add(146, 'popi', 'Popliteus, inner tendon fibers', T, 'Thin dark lines inside the brighter muscle', 'Tendon fibers inside the popliteus. They lead up to its tendon.',
    'Injuries of the popliteus are more common in the muscle than in the tendon.')
add(147, 'soli', 'Soleus, inner tendon fibers', T, 'Thin dark lines inside the brighter muscle', 'Tendon sheets inside the soleus.',
    'Soleus strains often follow these sheets and are easy to miss on clinical examination.')
add(150, 'ata', 'Anterior tibial artery', V, FLOW, 'The first branch of the popliteal artery. It passes forward between tibia and fibula above the interosseous membrane.',
    'In some people it starts higher and runs in front of the popliteus, which matters before surgery on the tibia. The label is approximate.')
add(151, 'tpt', 'Tibioperoneal trunk', V, FLOW, 'The continuation of the popliteal artery below the origin of the anterior tibial artery. It divides into the posterior tibial and fibular arteries.',
    'Its upper limit depends on the anterior tibial artery, whose origin is approximate here.')
add(152, 'ilgv', 'Inferior lateral genicular vessels', V, 'Small bright dots and lines', 'Run round the lateral side of the knee beside the lateral meniscus.',
    'Next to the anterior horn, these vessels can look like a meniscal tear. Only part of their course is labeled.')
add(153, 'surv', 'Sural vessels', V, 'Bright spots between the heads of the gastrocnemius', 'Supply the gastrocnemius. They leave the popliteal vessels near the joint line.',
    'They can be the source of blood supply for muscle flaps. The label marks the bright parts only.')
add(155, 'hofv', 'Vessels of the Hoffa fat pad', V, 'Small bright dots', 'Small vessels inside the fat pad.',
    'They are normal. Edema is a wider, less sharp area.')
add(127, 'sprec', 'Suprapatellar recess', J, 'Bright where it holds fluid; here a thin, nearly empty layer', 'The part of the joint cavity above the patella, between the quadriceps tendon and the prefemoral fat.',
    'Fluid collects here first. A fluid level of fat and blood means a fracture inside the joint.')
add(129, 'spopr', 'Subpopliteal recess', J, 'Bright fluid', 'A pocket of the joint beside the popliteus tendon, behind the lateral tibial condyle. It can reach the proximal tibiofibular joint.',
    'Fluid here is common and is not a tear. Loose bodies can hide in it.')
add(154, 'hofc', 'Cleft of the Hoffa fat pad', J, 'Thin bright line in dark fat', 'A narrow pocket of the joint that runs forward into the fat pad.',
    'It is a normal finding and should not be taken for a cyst or a tear.')
add(140, 'dfas', 'Deep fascia of thigh and leg', K, 'Thin gray line between subcutaneous fat and the deeper tissue', 'Surrounds the muscles. In the thigh it is called the fascia lata, below the knee the crural fascia.',
    'Fluid along it can follow injury, a ruptured Baker cyst or infection. The label is a layer of even thickness.')
add(141, 'lims', 'Lateral intermuscular septum', K, 'Thin gray line in dark fat', 'Separates the vastus lateralis from the short head of the biceps femoris and attaches to the back of the femur.',
    'It helps to assign a mass to the front or back compartment. The label is approximate.')
add(126, 'qfp', 'Quadriceps fat pad', F, FAT, 'A small fat triangle between the quadriceps tendon, the upper edge of the patella and the suprapatellar recess.',
    'Edema or enlargement is seen in 12–14% of knee MRI scans, and its link with pain is debated.')
