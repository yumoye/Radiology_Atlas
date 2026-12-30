"""Build the public website version of the atlas as a folder of static files.

Usage: python tools/build_public.py OUT_DIR [PUBLIC_URL]      (PUBLIC_URL, ending in /: the final address, once it is known)
Needs: numpy pillow
Writes the home page (index.html), the atlas (atlas.html), the common cases (cases.html, fractures.html) and the built-in scans, stores all image sheets as lossless WebP (every pixel is
compared with the original), and adds the page of sources and licenses. OUT_DIR must be empty or new.
"""
import json, re, shutil, sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parent.parent
REGIONS = 'head headce headcta brain neck chest ctaorta cardiac abdomen phases cervical spine shoulder elbow wrist hip knee ankle'.split()
SHEET = (5, 5)     # columns and rows of slices in img/<region>-slices.webp, see build_cards.py
CARDS = {  # title, scan, what it shows, image description
    'head': ('Head', 'CT without contrast', 'Brain, ventricles, vessels, skull base and ear', 'Axial head CT with colored brain structures'),
    'headce': ('Head with contrast', 'CT without and with contrast', 'Venous sinuses, arteries, dura, sella and orbits', 'Axial head CT with contrast and colored veins, arteries and ventricles'),
    'headcta': ('Head arteries', 'CT angiogram', 'Circle of Willis, carotid and vertebral arteries, branches and deep veins', 'Axial CT angiogram of the head with colored arteries of the circle of Willis'),
    'brain': ('Brain', 'MRI at 7 T: T1, T2 and T2*', 'Gyri, sulci, deep nuclei, brainstem, cerebellum and vessels', 'Axial brain MRI with colored cortex, deep nuclei and ventricles'),
    'neck': ('Neck', 'CT with contrast', 'Pharynx, larynx, glands, vessels and node levels', 'Axial neck CT with colored structures'),
    'chest': ('Chest', 'CT with contrast', 'Lungs, airways, heart and great vessels', 'Axial chest CT with colored vessels and airways'),
    'ctaorta': ('Aorta', 'CT angiogram', 'Aorta from root to division, arch, bowel, renal, pelvic and leg arteries', 'Coronal CT angiogram of the trunk with the colored aorta and its branches'),
    'cardiac': ('Heart', 'MRI', 'Chambers, heart muscle, great vessels and coronary origins', 'Axial heart MRI with colored chambers, heart muscle and vessels'),
    'abdomen': ('Abdomen and pelvis', 'CT with contrast', 'Organs, bowel, vessels and muscles', 'Coronal CT of the abdomen with colored organs'),
    'phases': ('Abdomen in four phases', 'CT: unenhanced, arterial, portal venous, delayed', 'Organs, vessels, renal cortex and medulla, ureters', 'Coronal CT of the upper abdomen with colored organs, kidneys and vessels'),
    'cervical': ('Cervical spine', 'MRI, T2 and T1', 'Cord, discs, nerve roots, joints and neck muscles', 'Sagittal MRI of the cervical spine with colored cord, discs and ligaments'),
    'spine': ('Lumbar spine', 'MRI', 'Discs, nerve roots, ligaments and joints', 'Sagittal MRI of the lumbar spine with colored discs and thecal sac'),
    'shoulder': ('Right shoulder', 'MRI', 'Rotator cuff, labrum, cartilage and muscles', 'Axial shoulder MRI with colored labrum, cartilage and tendons'),
    'elbow': ('Right elbow', 'MRI', 'Tendons, ligaments, nerves, vessels and muscles', 'Axial elbow MRI with colored muscles, tendons and nerves'),
    'wrist': ('Right wrist', 'MRI', 'Carpal bones, TFCC, ligaments, tendons and nerves', 'Coronal wrist MRI with colored cartilage, ligaments and tendons'),
    'hip': ('Left hip', 'MRI with contrast', 'Joint, tendons, gluteal muscles, vessels and nerve', 'Coronal hip MRI with colored cartilage, tendons and vessels'),
    'knee': ('Right knee', 'MRI', 'Menisci, ligaments, cartilage and tendons', 'Sagittal knee MRI with colored cartilage and ligaments'),
    'ankle': ('Left ankle', 'MRI', 'Tendons, ligaments, joints, nerves and muscles', 'Axial ankle MRI with colored tendons, ligaments and vessels')}
XRAY = {  # region: the view its card shows and opens (xray.html#view, img/xray-view.webp), title, views, what it shows, image description. The page itself switches between the views.
    'chest': ('chest-pa', 'Chest', 'PA and lateral views', 'Mediastinal borders, hila, airways, diaphragm, ribs and spine', 'PA chest X-ray with colored outlines of the airways, heart borders and diaphragm'),
    'breast': ('breast-cc', 'Breast', 'Mammogram, CC and MLO views', 'Glandular tissue, pectoral muscle, axillary nodes, ligaments and vessels', 'CC mammogram with colored outlines of the skin, glandular tissue and vessels'),
    'gi': ('gi-colon', 'GI contrast', 'Contrast studies, five views', 'Esophagus, stomach, duodenum, small bowel, colon and rectum', 'Barium enema with colored outlines of the whole colon')}
XRAY_FILES = {'chest': 'xray', 'breast': 'breast', 'gi': 'gi'}     # region (the first part of a view's address): data/xray/file.json. See REGIONS in xray.html.
XRAY_OPEN = [r for r, f in XRAY_FILES.items() if json.loads((ROOT / f'data/xray/{f}.json').read_text(encoding='utf-8'))['reviewed']]     # only reviewed regions go public
XRAY = {r: card for r, card in XRAY.items() if r in XRAY_OPEN}
# The home page has one section per type, in this order. A type without entries is left out, here and in the atlas.
TYPES = {'xray': ('X-ray', 'body region'), 'ct': ('CT', 'scan'), 'mri': ('MRI', 'area')}
NUMBER = 'No One Two Three Four Five Six Seven Eight Nine Ten Eleven Twelve'.split()
CASES = {  # title, what it shows, image description
    'pe': ('Pulmonary embolism', 'Clots in both main pulmonary arteries, large right ventricle', 'Axial chest CT with an outlined clot in the left pulmonary artery'),
    'ad': ('Aortic dissection', 'Type B, two lumens, intimal flap and mural thrombus', 'Axial chest CT with outlined lumens of a dissected descending aorta'),
    'pn': ('Pneumonia', 'Consolidation, air bronchograms, disease in both lungs', 'Axial chest CT with an outlined consolidation in the right lower lobe'),
    'px': ('Pneumothorax', 'Pleural air, collapsed upper lobe, probable bulla', 'Axial chest CT with outlined air in the left pleural space'),
    'ef': ('Pleural effusion', 'Free fluid, collapsed lower lobe, fluid in the fissure', 'Axial chest CT with outlined fluid in the right pleural space'),
    'ms': ('Lung mass', 'Spiculated mass, mediastinal contact, enlarged nodes', 'Axial chest CT with an outlined mass in the right upper lobe'),
    'sb': ('Small bowel obstruction', 'Wide loops, gas-fluid levels and a narrow colon', 'Axial abdominal CT with widely dilated, gas-filled small bowel'),
    'us': ('Ureteral stone', 'Stone in the right ureter, wide renal pelvis and ureter', 'Axial abdominal CT with an outlined stone in the right ureter'),
    'aa': ('Aortic aneurysm', 'Wide aorta, thick mural thrombus, calcified wall', 'Axial abdominal CT with outlined lumen and thrombus of an aortic aneurysm'),
    'lm': ('Liver metastases, suspected', 'Many low-density lesions in both lobes', 'Axial abdominal CT with outlined lesions in the right lobe of the liver'),
    'co': ('Right-sided colitis', 'Thick, layered wall of the cecum and ascending colon', 'Axial abdominal CT with an outlined thick ascending colon'),
    'dv': ('Sigmoid diverticulitis', 'Diverticula and hazy fat beside the sigmoid colon', 'Axial pelvic CT with diverticula of the sigmoid colon'),
    'ih': ('Brain hemorrhage', 'Hematoma at the putamen, internal capsule and thalamus', 'Axial head CT with an outlined hematoma deep in the left hemisphere'),
    'is': ('Early infarct', 'Lost gray-white border, narrow sulci, faded insula', 'Axial head CT with an early infarct of the right middle cerebral artery'),
    'sa': ('Subarachnoid hemorrhage', 'Blood in cisterns and ventricles, clot in the frontal lobe', 'Axial head CT with outlined blood in the ventricles'),
    'sd': ('Subdural hematoma', 'Mixed density, pressed sulci and midline shift', 'Axial head CT with an outlined subdural hematoma on the left'),
    'mg': ('Skull base mass', 'Probable meningioma with edema in the left frontal lobe', 'Axial head CT with an outlined enhancing mass at the front of the skull base'),
    'hc': ('Hydrocephalus', 'Wide ventricles, small fourth ventricle, catheter', 'Axial head CT with outlined wide lateral ventricles'),
    'pt': ('Peritonsillar infection', 'Swelling beside the right tonsil, narrow airway', 'Axial neck CT with swelling beside the tonsil'),
    'na': ('Deep neck abscess, probable', 'Low-density collection, swollen muscle, narrow jugular vein', 'Axial neck CT with an outlined collection deep to the right sternocleidomastoid muscle'),
    'lx': ('Laryngeal tumor', 'Mass of the right hemilarynx, narrow airway', 'Axial neck CT with an outlined tumor on the right side of the larynx'),
    'nm': ('Large lymph node mass', 'Solid mass of the left upper neck, jugular vein not visible', 'Axial neck CT with an outlined large solid mass on the left side of the neck'),
    'cb': ('Carotid body tumor, probable', 'Strongly enhancing mass at the carotid bifurcation', 'Axial neck CT with an outlined enhancing mass at the right carotid bifurcation'),
    'gt': ('Goiter behind the sternum', 'Enlarged thyroid with nodules, trachea pushed to the right', 'Axial neck CT with outlined enlarged thyroid lobes')}
SYSTEMS = {  # region in cases.json: title and scan. The picture of its first case stands for the group
    'head': ('Neuro', 'Head CT'), 'neck': ('Head and neck', 'Neck CT'), 'chest': ('Chest', 'Chest CT'), 'abdomen': ('Abdomen', 'Abdominal CT')}
FRACTURES = json.loads((ROOT / 'data/fractures/fractures.json').read_text(encoding='utf-8'))     # X-ray cases, on a page of their own; public once reviewed
FRACTURES_SHOWS = 'Distal radius (dorsal and volar), proximal humerus, elbow, forearm and tibia in children, proximal femur, lateral malleolus'     # change it when a case is added
MSK = 'cervical spine shoulder elbow wrist hip knee ankle'.split()     # one card on the home page; msk.html has a card for each
MSK_CARD = ('knee', 'MSK', 'Joints and spine', 'Shoulder, elbow, wrist, hip, knee, ankle, cervical and lumbar spine')
DESCRIPTION = ('AI-Assisted Radiology Atlas, a free teaching atlas of radiologic anatomy: chest X-ray and mammogram in two views each, GI contrast studies in five views, real CT of the head (without and with contrast), head arteries, neck, chest, aorta, abdomen (also in four contrast phases) and pelvis '
               'and MRI of the brain, heart, cervical and lumbar spine, shoulder, elbow, wrist, hip, knee and ankle, with labeled structures, key points and a quiz, common CT cases of the chest, abdomen, head and neck beside a normal scan, and fractures on X-ray.')


def swap(text, old, new):
    if text.count(old) != 1:
        raise SystemExit(f'expected once in index.html: {old[:60]}')
    return text.replace(old, new)


def head_tags(url, name, title):
    tags = [f'<meta name="description" content="{DESCRIPTION}">', '<link rel="icon" href="favicon.ico" sizes="32x32">',
            '<link rel="icon" href="favicon.svg" type="image/svg+xml">', '<link rel="apple-touch-icon" href="brand/apple-touch-icon.png">',
            f'<meta property="og:title" content="{title}">', f'<meta property="og:description" content="{DESCRIPTION}">']
    if url:
        tags += [f'<link rel="canonical" href="{url}{name}">', f'<meta property="og:url" content="{url}{name}">',
                 f'<meta property="og:image" content="{url}brand/social-preview.png?v=3">']
    return '\n'.join(tags)


ARROW = '<svg aria-hidden="true" viewBox="0 0 24 24"><path d="M5 12h14M13 6l6 6-6 6"/></svg>'


CHEVRON = '<svg aria-hidden="true" viewBox="0 0 24 24"><path d="M6 9l6 6 6-6"/></svg>'


def slices(region):
    """The slices that play when the pointer moves over a card, if build_cards.py has drawn them."""
    if not (ROOT / f'tools/public/img/{region}-slices.webp').exists():
        return ''
    return f'<div class="slices" data-src="img/{region}-slices.webp" data-grid="{SHEET[0]}x{SHEET[1]}"></div><div class="bar"></div>'


def scan_type(region):
    """'ct' or 'mri', from the first word of what the card says about the scan."""
    return re.match(r'CT|MRI', CARDS[region][1])[0].lower()


def card(href, image, title, scan, shows, alt):
    return (f'<li><a class="card" href="{href}"><div class="pic"><img src="img/{image}.webp" width="680" height="510" alt="{alt}">{slices(image)}</div>'
            f'<div class="txt"><h3>{title}{ARROW}</h3><p>{scan}</p><p>{shows}</p></div></a></li>')


def shown():
    """The entries of each type on the home page and in the bar's menus: address, picture, title, scan, what it shows, image description, structures."""
    count = {r: len(json.loads((ROOT / 'data' / r / 'atlas.json').read_text(encoding='utf-8'))['structures']) for r in REGIONS}
    out = {t: [] for t in TYPES}
    for v, title, scan, shows, alt in XRAY.values():
        out['xray'].append((f'xray.html#{v}', f'xray-{v}', title, scan, shows, alt, 0))
    for r, (title, scan, shows, alt) in CARDS.items():
        if r not in MSK:
            out[scan_type(r)].append((f'atlas.html#{r}', r, title, f'{scan}, {count[r]} structures', shows, alt, count[r]))
    image, title, scan, shows = MSK_CARD
    n = sum(count[r] for r in MSK)
    out['mri'].append(('msk.html', image, title, f'MRI, {len(MSK)} body parts, {n:,} structures', shows, CARDS[image][3], n))
    joints = [(f'atlas.html#{r}', r, title, f'{scan}, {count[r]} structures', shows, alt, count[r]) for r, (title, scan, shows, alt) in CARDS.items() if r in MSK]
    return out, joints


def systems():
    """The common cases by body system: address, picture, title, scan and number of cases, their names, image description."""
    lib = {r['id']: r for r in json.loads((ROOT / 'data/cases/cases.json').read_text(encoding='utf-8'))['regions'] if r['reviewed']}
    out = []
    for r, (title, scan) in SYSTEMS.items():
        if r in lib:
            ids = [c['id'] for c in lib[r]['cases']]
            names = ', '.join(c['short'] if n == 0 else c['short'][0].lower() + c['short'][1:] for n, c in enumerate(lib[r]['cases']))
            out.append((f'cases.html#{ids[0]}', f'case-{ids[0]}', title, f'{scan}, {NUMBER[len(ids)].lower()} cases', names, CASES[ids[0]][2]))
    if FRACTURES['reviewed']:
        some = FRACTURES['cases']
        out.append((f'fractures.html#{some[0]["id"]}', 'case-fractures', 'MSK', f'X-ray of fractures, {NUMBER[len(some)].lower()} cases', FRACTURES_SHOWS,
                    'Lateral wrist X-ray with outlined fracture of the distal radius'))
    return out


def grid(entries):
    return f'<ul class="grid{" four" if len(entries) % 4 == 0 else ""}">\n' + '\n'.join(card(*e[:6]) for e in entries) + '\n</ul>'


def total(entries):
    return f'<b class="total">{sum(e[6] for e in entries):,}</b> labeled structures in all'


def menus(entries):
    """The bar's menus: a picture for every entry of a section."""
    def item(target, name, inside, every):
        thumbs = ''.join(f'<a href="{e[0]}"><span><img src="img/{e[1]}.webp" width="680" height="510" loading="lazy" alt=""></span>{e[2]}</a>' for e in inside)
        return (f'<li><a class="item" href="#{target}" aria-expanded="false" aria-controls="menu-{target}">{name}{CHEVRON}</a>'
                f'<div class="drop" id="menu-{target}"><div class="thumbs" style="--n:{len(inside) if len(inside) < 6 else -(-len(inside) // 2)}">{thumbs}</div>'
                f'<a class="all" href="#{target}">{every}</a></div></li>')

    out = [item(t, name, entries[t], f'About the {name} scans') for t, (name, _) in TYPES.items() if entries[t]]
    return '\n'.join(out + [item('cases', 'Cases', systems(), 'About the cases')])


def home(url):
    text = (ROOT / 'tools/public/home.html').read_text(encoding='utf-8')
    entries, _ = shown()
    sections = []
    for t, (name, unit) in TYPES.items():
        if not entries[t]:
            continue
        n = len(entries[t])
        sub = f'{NUMBER[n] if n < len(NUMBER) else n} {unit}{"s" if n > 1 else ""}' + ('' if t == 'xray' else f' with {total(entries[t])}')
        sections.append(f'<section id="{t}"><div class="w">\n<h2>{name}</h2>\n<p class="sub">{sub}.</p>\n{grid(entries[t])}\n</div></section>')
    text = swap(text, '<!--CASES-->', grid(systems()))
    text = swap(text, '<!--HEAD-->', head_tags(url, '', 'AI-Assisted Radiology Atlas'))
    text = swap(text, '<!--MENU-->', menus(entries))
    return swap(text, '<!--REGIONS-->', '\n'.join(sections))


def msk(url):
    """The page behind the MSK card: the home page's bar, cards and footer around one section with every joint and spine region."""
    title = 'Musculoskeletal MRI – AI-Assisted Radiology Atlas'
    entries, joints = shown()
    text = (ROOT / 'tools/public/home.html').read_text(encoding='utf-8')
    start, end = text.index('<main>'), text.index('</main>')
    text = text[:start] + (f'<main class="page">\n<section><div class="w">\n<h1>Musculoskeletal MRI</h1>\n<p class="sub">Choose a joint or a part of the spine. {NUMBER[len(joints)]} body parts with {total(joints)}.</p>\n'
                           f'{grid(joints)}\n</div></section>\n') + text[end:]
    text = swap(text, '<title>AI-Assisted Radiology Atlas</title>', f'<title>{title}</title>')
    text = swap(text, '<!--HEAD-->', head_tags(url, 'msk.html', title))
    text = swap(text, '<!--MENU-->', menus(entries))
    text = swap(text, '<script src="model.js"></script>\n', '')
    return text.replace('href="#', 'href="./#')


def cases(url):
    """The page of common cases, with a way back to the home page."""
    text = (ROOT / 'cases.html').read_text(encoding='utf-8')
    start = text.index('<meta name="description"')
    text = text[:start] + head_tags(url, 'cases.html', 'Common CT cases – AI-Assisted Radiology Atlas') + text[text.index('\n', start):]
    text = swap(text, '<title>Common CT cases</title>', '<title>Common CT cases – AI-Assisted Radiology Atlas</title>')
    text = swap(text, '<header><h1>', '<header><a class="home" href="./#cases" title="Home: all cases"><img src="brand/mark.svg" width="28" height="28" alt="">Home</a><h1>')
    text = swap(text, '</style>\n</head>', '.home{display:flex;align-items:center;gap:8px;min-height:44px;padding:0 14px;border-radius:12px;background:var(--hv);text-decoration:none}'
                '.home:hover{background:#334154}</style>\n</head>')
    return swap(text, 'For teaching only, not for diagnosis.</p></div>',
                'For teaching only, not for diagnosis.</p><p><a href="credits.html">Sources, licenses and citations</a></p></div>')


def fractures(url):
    """The page of fractures on X-ray, with a way back to the home page. It keeps its texts in both languages; data-t names them."""
    title = 'Fracture X-rays – AI-Assisted Radiology Atlas'
    text = (ROOT / 'fractures.html').read_text(encoding='utf-8')
    start = text.index('<meta name="description"')
    text = text[:start] + head_tags(url, 'fractures.html', title) + text[text.index('\n', start):]
    text = swap(text, '<title>Fracture X-rays</title>', f'<title>{title}</title>')
    text = swap(text, '<header><h1', '<header><a class="home" href="./#cases"><img src="brand/mark.svg" width="28" height="28" alt=""><span data-t="home"></span></a><h1')
    text = swap(text, '</style>\n</head>', '.home{display:flex;flex:none;align-items:center;gap:8px;min-height:44px;padding:0 14px;border-radius:12px;background:var(--hv);text-decoration:none}'
                '.home:hover{background:#334154}</style>\n</head>')
    return swap(text, '<p id="rev"></p></div>', '<p id="rev"></p><p><a href="credits.html" data-t="credits"></a></p></div>')


def xray(url):
    """The page of X-ray views, with a way back to the home page."""
    title = 'X-ray anatomy – AI-Assisted Radiology Atlas'
    text = (ROOT / 'xray.html').read_text(encoding='utf-8')
    start = text.index('<meta name="description"')
    text = text[:start] + head_tags(url, 'xray.html', title) + text[text.index('\n', start):]
    text = swap(text, '<title>X-ray anatomy</title>', f'<title>{title}</title>')
    for region, file in XRAY_FILES.items():
        if region not in XRAY_OPEN:
            text, n = re.subn(rf"\n \{{id:'{region}',.*", '', text)
            if n != 1:
                raise SystemExit(f'xray.html: no line for {region}')
    text = swap(text, '<header><h1>', '<header><a class="home" href="./#xray" title="Home: all X-ray views"><img src="brand/mark.svg" width="28" height="28" alt=""><span>Home</span></a><h1>')
    text = swap(text, '</style>\n</head>', '.home{display:flex;align-items:center;gap:8px;min-height:44px;padding:0 14px;border-radius:12px;background:var(--hv);text-decoration:none}'
                '.home:hover{background:#334154}@media(max-width:520px){.home span,header h1{position:absolute;width:1px;height:1px;overflow:hidden;clip-path:inset(50%)}}</style>\n</head>')
    return swap(text, 'For teaching only, not for diagnosis.</p></div>',
                'For teaching only, not for diagnosis.</p><p><a href="credits.html">Sources, licenses and citations</a></p></div>')


def viewer(url):
    """The atlas page: a way back to the home page, short names in the menu, one address per region, and the long text on the case folded."""
    text = (ROOT / 'index.html').read_text(encoding='utf-8')
    start = text.index('<meta name="description"')
    text = text[:start] + head_tags(url, 'atlas.html', 'AI-Assisted Radiology Atlas: viewer') + text[text.index('\n', start):]
    text = swap(text, '<title>AI-Assisted Radiology Atlas</title>', '<title>Viewer – AI-Assisted Radiology Atlas</title>')
    text = swap(text, '<h1>AI-Assisted Radiology Atlas</h1>',
                '<a class="home" href="./" title="Home: all body regions"><img src="brand/mark.svg" width="28" height="28" alt=""><span>Home</span></a><h1>Atlas</h1>')
    text = swap(text, '</style>\n</head>', '.home{display:flex;align-items:center;gap:8px;min-height:44px;padding:0 14px;border-radius:12px;background:var(--hv);color:var(--ink);text-decoration:none}'
                '.home:hover{background:#334154}header h1{position:absolute;width:1px;height:1px;overflow:hidden;clip-path:inset(50%)}#src p{margin:8px 0}'
                '@media(max-width:520px){header{gap:6px 8px}.home span{position:absolute;width:1px;height:1px;overflow:hidden;clip-path:inset(50%)}#mod button,#mod a{padding:6px 11px}}</style>\n</head>')
    names = {'Head CT without contrast, real case': 'Head', 'Head CT without and with contrast, real case': 'Head with contrast', 'Abdomen CT in four phases, real case': 'Abdomen in four phases', 'Head CT angiogram, real case': 'Head arteries (CTA)', 'Aorta CT angiogram, real case': 'Aorta (CTA)', 'Brain MRI, real case': 'Brain', 'Neck CT with contrast, real case': 'Neck',
             'Chest CT with contrast, real case': 'Chest', 'Abdomen and pelvis CT with contrast, real case': 'Abdomen and pelvis',
             'Heart MRI, real case': 'Heart', 'Cervical spine MRI, real case': 'Cervical spine', 'Lumbar spine MRI, real case': 'Lumbar spine', 'Right knee MRI, real case': 'Right knee',
             'Left hip MRI, real case': 'Left hip',
             'Right shoulder MRI, real case': 'Right shoulder', 'Right elbow MRI, real case': 'Right elbow', 'Right wrist MRI, real case': 'Right wrist', 'Left ankle MRI, real case': 'Left ankle',
             'Teaching model: chest, abdomen, pelvis (synthetic)': 'Computer-made model (not a real scan)'}
    for old, new in names.items():
        text = swap(text, f"name:'{old}'", f"name:'{new}'")
    text = swap(text, '<p class="note" id="src"></p>', '<div class="note" id="src"></div>')
    text = swap(text, "$('src').innerHTML=s.src||'Imported DICOM files are read only in your browser.';",
                "$('src').innerHTML='<p>For teaching only, not for diagnosis.</p>'+(s.src?'<details><summary>About this scan and its labels</summary><p>'+s.src+'</p></details>':'<p>Imported DICOM files are read only in your browser.</p>')+'<p><a href=\"credits.html\">Sources, licenses and citations</a></p>';")
    text = swap(text, 'let first=series.find(s=>d&&d.ser===s.kind)||chest;', 'let first=series.find(s=>s.kind===location.hash.slice(1))||chest;')
    text = swap(text, 'function pick(s){if(busy){serSel();return}', "function pick(s){if(busy){serSel();return}if(s.kind)history.replaceState(null,'','#'+s.kind);")
    text = swap(text, "$('imp').onclick=", "addEventListener('hashchange',()=>{const s=series.find(s=>s.kind===location.hash.slice(1));if(s)applySeries(s)});\n$('imp').onclick=")
    if XRAY:     # X-ray views have a page of their own
        text = swap(text, '<button data-m="CT"', f'<a href="xray.html#{next(iter(XRAY.values()))[0]}">X-ray</a><button data-m="CT"')
    return swap(text, 'If you opened the file directly, use a local web server instead (see README).', 'Reloading the page may help.')


def sheet(job):
    src, dst = job
    image = Image.open(src).convert('RGB')
    image.save(dst, 'WEBP', lossless=True, quality=80, method=4)
    if not np.array_equal(np.asarray(image), np.asarray(Image.open(dst).convert('RGB'))):
        raise SystemExit(f'{src} changed in conversion')
    return dst.stat().st_size


def extras(out):
    src = ROOT / 'tools/public'
    for name in ('credits.html', 'favicon.svg', 'model.js'):
        shutil.copy(src / name, out / name)
    text = (out / 'credits.html').read_text(encoding='utf-8')
    for region in set(XRAY_FILES) - set(XRAY_OPEN):     # parts between <!--xray:region--> and <!--/xray:region-->
        text = re.sub(rf'<!--xray:{region}-->.*?<!--/xray:{region}-->\n?', '', text, flags=re.S)
    (out / 'credits.html').write_text(text, encoding='utf-8')
    for name in ('img', 'brand'):
        shutil.copytree(src / name, out / name, dirs_exist_ok=True)
    shutil.copytree(ROOT / 'i18n', out / 'i18n', dirs_exist_ok=True)     # the Chinese texts
    for region in set(XRAY_FILES) - set(XRAY_OPEN):
        for f in (out / 'img').glob(f'xray-{region}-*.webp'):
            f.unlink()
    if FRACTURES['reviewed']:
        shutil.copytree(ROOT / 'data/fractures', out / 'data/fractures', dirs_exist_ok=True)
    (out / 'brand/favicon.ico').replace(out / 'favicon.ico')     # browsers look for it at the top level


def main():
    if sys.argv[1] == '--pages':     # rewrite only the pages in an existing OUT_DIR
        out, url = Path(sys.argv[2]), sys.argv[3]
        (out / 'index.html').write_text(home(url), encoding='utf-8')
        (out / 'msk.html').write_text(msk(url), encoding='utf-8')
        (out / 'atlas.html').write_text(viewer(url), encoding='utf-8')
        (out / 'cases.html').write_text(cases(url), encoding='utf-8')
        if FRACTURES['reviewed']:
            (out / 'fractures.html').write_text(fractures(url), encoding='utf-8')
        if XRAY:
            (out / 'xray.html').write_text(xray(url), encoding='utf-8')
        extras(out)
        return
    out, url = Path(sys.argv[1]), sys.argv[2] if len(sys.argv) > 2 else ''
    if out.exists() and any(out.iterdir()):
        raise SystemExit(f'{out} is not empty')
    out.mkdir(parents=True, exist_ok=True)
    (out / 'index.html').write_text(home(url), encoding='utf-8')
    (out / 'msk.html').write_text(msk(url), encoding='utf-8')
    (out / 'atlas.html').write_text(viewer(url), encoding='utf-8')
    (out / 'cases.html').write_text(cases(url), encoding='utf-8')
    if FRACTURES['reviewed']:
        (out / 'fractures.html').write_text(fractures(url), encoding='utf-8')
    if XRAY:
        (out / 'xray.html').write_text(xray(url), encoding='utf-8')
        (out / 'data/xray').mkdir(parents=True)
        for region in XRAY_OPEN:
            data = ROOT / f'data/xray/{XRAY_FILES[region]}.json'
            for f in (data, *(ROOT / 'data/xray').glob(f'{region}-*.webp')):
                shutil.copy(f, out / 'data/xray' / f.name)
    extras(out)
    # only regions a radiologist has reviewed go to the public site
    lib = json.loads((ROOT / 'data/cases/cases.json').read_text(encoding='utf-8'))
    lib['regions'] = [r for r in lib['regions'] if r['reviewed']]
    for c in (c for r in lib['regions'] for c in r['cases']):
        shutil.copytree(ROOT / 'data/cases' / c['id'], out / 'data/cases' / c['id'])
    (out / 'data/cases/cases.json').write_text(json.dumps(lib, indent=1), encoding='utf-8')
    jobs = []
    for region in REGIONS:
        src, dst = ROOT / 'data' / region, out / 'data' / region
        dst.mkdir(parents=True)
        atlas = json.loads((src / 'atlas.json').read_text(encoding='utf-8'))
        ext = atlas.get('ext', 'png')
        phases = [(p['file'], atlas['files']) for p in atlas.get('phases', []) if p['file'] != 'ct']
        for kind, count in (('ct', atlas['files']), ('label', atlas['label']['files']), *phases):
            for i in range(count):
                name = f'{kind}-{i:02d}'
                if ext == 'webp':
                    shutil.copy(src / f'{name}.webp', dst / f'{name}.webp')
                else:
                    jobs.append((src / f'{name}.png', dst / f'{name}.webp'))
        atlas['ext'] = 'webp'
        (dst / 'atlas.json').write_text(json.dumps(atlas, ensure_ascii=False, separators=(',', ':')), encoding='utf-8')
    with ProcessPoolExecutor() as pool:
        list(pool.map(sheet, jobs))
    for region in REGIONS:
        print(region, round(sum(f.stat().st_size for f in (out / 'data' / region).iterdir()) / 1e6, 1), 'MB')


if __name__ == '__main__':
    main()
