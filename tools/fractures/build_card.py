"""Draw the picture of the fracture card on the home page: tools/public/img/case-fractures.webp

Usage: python3 tools/fractures/build_card.py      Needs: pillow
"""
import json
from pathlib import Path

from PIL import Image, ImageDraw

ROOT = Path(__file__).resolve().parents[2]
SIZE = 680, 510
CASE, VIEW, WIDTH = 'dr', 'b', 430      # width of the part shown, in pixels of the film
FINE = 3                                # drawn larger, then reduced


def main():
    case = next(c for c in json.loads((ROOT / 'data/fractures/fractures.json').read_text(encoding='utf-8'))['cases'] if c['id'] == CASE)
    lines = [line for f in case['find'] for line in f['at'].get(VIEW, {}).get('l', [])]
    film = Image.open(ROOT / f'data/fractures/{CASE}-{VIEW}.webp').convert('RGB')
    xs, ys = zip(*(p for line in lines for p in line))
    w, h = WIDTH, WIDTH * SIZE[1] / SIZE[0]
    x = min(max(0, sum(xs) / len(xs) - w * .6), film.width - w)
    y = min(max(0, sum(ys) / len(ys) - h * .5), film.height - h)
    k = SIZE[0] * FINE / w
    out = film.resize((SIZE[0] * FINE, SIZE[1] * FINE), Image.LANCZOS, box=(x, y, x + w, y + h))
    draw = ImageDraw.Draw(out)
    for color, width in (('#000', 5), ('#ffd65a', 3)):
        for line in lines:
            draw.line([((a - x) * k, (b - y) * k) for a, b in line], fill=color, width=width * FINE, joint='curve')
    out.resize(SIZE, Image.LANCZOS).save(ROOT / 'tools/public/img/case-fractures.webp', quality=86, method=6)


if __name__ == '__main__':
    main()
