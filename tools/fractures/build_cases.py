"""Write data/fractures/fractures.json: films, marks and texts of the fracture cases, in English and Chinese.

Usage: python3 tools/fractures/build_cases.py
Marks were read on enlarged films by an AI model and follow edges that can be seen. In text.py their points count from GRID, a corner in pixels of the
original film; here they are moved to the corner of the stored film. l: lines on the fracture, d: dashed helper lines, p: tip of an arrow.
"""
import json
from pathlib import Path

from PIL import Image

from films import CASES, NORMALS
from text import GRID, NORMAL, REVIEWED, SRC, cases

OUT = Path(__file__).resolve().parents[2] / 'data/fractures'


def both(x):
    return {'en': x[0], 'zh': x[1]}


def size(key):
    return Image.open(OUT / f'{key}.webp').size


def main():
    out = []
    for c in cases:
        views = {}
        for v in 'ab':
            key = f'{c["id"]}-{v}'
            name, left, right, *sides = c['views'][v]     # 'tb': the two names belong at the top and the bottom, not at the left and the right
            n = c['normal'][v]
            views[v] = {'img': key, 'size': size(key), 'name': both(name), 'l': both(left), 'r': both(right), 'tb': bool(sides), 'file': f'IMG{CASES[key][0]:07d}'}
            if n:
                views[v]['normal'] = {'img': n, 'size': size(n), 'name': both(NORMAL[n]), 'file': f'IMG{NORMALS[n][0]:07d}'}
        find = []
        for name, short, text, marks in c['find']:
            m = {}
            for v, q in marks.items():
                box, grid = CASES[f'{c["id"]}-{v}'][1], GRID[f'{c["id"]}-{v}']
                dx, dy = grid[0] - box[0], grid[1] - box[1]
                w, h = views[v]['size']
                move = lambda p: [p[0] + dx, p[1] + dy]
                m[v] = {k: move(q[k]) if k == 'p' else [[move(p) for p in line] for line in q[k]] for k in q}
                for p in [m[v][k] for k in m[v] if k == 'p'] + [p for k in m[v] if k != 'p' for line in m[v][k] for p in line]:
                    if not (0 <= p[0] <= w and 0 <= p[1] <= h):
                        raise SystemExit(f'{c["id"]} {name[0]}: {p} lies outside {w} x {h}')
            find.append({'name': both(name), 'short': both(short), 'text': both(text), 'at': m})
        q, a, ok, why = c['q']
        out.append({'id': c['id'], **{k: both(c[k]) for k in ('title', 'short', 'who', 'prompt', 'dx')}, 'views': views, 'find': find,
                    'points': [both(x) for x in c['points']], 'pit': [both(x) for x in c['pit']],
                    'q': {'q': both(q), 'a': [both(x) for x in a], 'ok': ok, 'why': both(why)}, 'refs': [{'t': both(t), 'u': u} for t, u in c['refs']]})
    (OUT / 'fractures.json').write_text(json.dumps({'reviewed': REVIEWED, 'src': SRC, 'cases': out}, ensure_ascii=False, separators=(',', ':')), encoding='utf-8')
    print(len(out), 'cases')


if __name__ == '__main__':
    main()
