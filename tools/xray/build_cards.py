"""Draw the home page pictures of the X-ray views. Usage: python tools/xray/build_cards.py      Needs: numpy opencv-python-headless pillow"""
import json
from itertools import chain
from pathlib import Path

import cv2
import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parent.parent.parent
TONE = {'bone': '#f2cf66', 'air': '#86dcae', 'heart': '#ff9d94', 'lung': '#cdb4ff'}
CROP = {'chest-pa': (0, 40, 2022), 'chest-lat': (250, 130, 1660), 'breast-cc': (0, 1050, 2128), 'breast-mlo': (0, 130, 2128),
        'gi-swallow': (0, 500, 442), 'gi-stomach': (0, 190, 1024), 'gi-smallbowel': (0, 20, 750), 'gi-colon': (0, 200, 782), 'gi-rectum': (60, 330, 600)}     # left, top, width in image pixels
SKIP = {'chest-pa': ('scapula', 'cp_', 'hilum', 'paratracheal', 'ap_'), 'chest-lat': ('scapula', 'retro', 'disc', 'cp_', 'pa_'), 'breast-cc': (), 'breast-mlo': ()}

for region, view in chain.from_iterable(((r, v) for v in r['views'] if v['id'] in CROP) for r in (json.loads(f.read_text(encoding='utf-8')) for f in sorted((ROOT / 'data/xray').glob('*.json')))):
    tone = TONE | {g[0]: g[2] for g in region['groups'] if len(g) > 2}
    left, top, width = CROP[view['id']]
    image = np.array(Image.open(ROOT / f"data/xray/{view['id']}.webp").convert('RGB'))
    scale = 1360 / width     # drawn at twice the final size
    part = image[top:top + round(width * .75), left:left + width]
    part = cv2.resize(part, (1360, 1020), interpolation=cv2.INTER_AREA)
    for item in view['items']:
        if not item['key'] or item['id'].startswith(SKIP.get(view['id'], ())):
            continue
        color = tuple(int(tone[item['group']][i:i + 2], 16) for i in (1, 3, 5))
        for path in item['paths']:
            if path.get('h') or path.get('m'):
                continue
            points = (np.array(path['p']).reshape(-1, 2) - [left, top]) * scale
            cv2.polylines(part, [np.int32(points * 16)], bool(path['c']), color, 4, cv2.LINE_AA, 4)
    Image.fromarray(part).resize((680, 510), Image.LANCZOS).save(ROOT / f"tools/public/img/xray-{view['id']}.webp", quality=86, method=6)
