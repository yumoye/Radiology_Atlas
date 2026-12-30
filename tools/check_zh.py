"""List English texts of the data files that have no Chinese yet: python3 tools/check_zh.py

Covers data/*/atlas.json, data/cases/cases.json and data/xray/*.json. Texts of the pages themselves are not
covered: open the page in Chinese and look. Exit status 1 if anything is missing.
"""
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
ZH = ROOT / 'i18n' / 'zh'
PAIR = re.compile(r'^("(?:[^"\\]|\\.)*"):"', re.M)          # one text per line in the dictionaries
# keys of the data files whose values are not shown, or stay in English (names of data sets, papers and authors)
HIDDEN = {'k', 'nk', 'id', 'url', 'licurl', 'lic', 'file', 'ext', 'color', 'kind', 'dir', 'img', 'detail', 'src', 'refs',
          'side', 'line', 'pts', 'plane', 'win', 'case', 'group', 'key', 'at', 'credit', 'ref'}


def norm(text):
    return re.sub(r'\s+', ' ', text).strip()


def known(name):
    path = ZH / f'{name}.json'
    if path.exists():
        return {norm(k) for k in json.loads(path.read_text())}
    return {norm(json.loads(k)) for k in PAIR.findall((ZH / f'{name}.js').read_text())}


def texts(node, key=''):
    if isinstance(node, dict):
        for k, v in node.items():
            if k not in HIDDEN:
                yield from texts(v, k)
    elif isinstance(node, list):
        for v in node:
            yield from texts(v, key)
    elif key in ('steps', 'groups') and isinstance(node, str) and re.fullmatch(r'@?[a-z][a-z0-9_]*|#[0-9a-f]{6}', node):
        return                                              # the id of a structure or group, or a color
    elif isinstance(node, str) and re.search(r'[A-Za-z]{3}', node):
        yield key, node


def main():
    missing = 0

    def report(where, pairs, have):
        nonlocal missing
        for key, text in dict.fromkeys(pairs):
            if norm(text) not in have:
                missing += 1
                print(f'{where} [{key}] {text}')

    ui = known('atlas')
    for path in sorted((ROOT / 'data').glob('*/atlas.json')):
        data, name = json.loads(path.read_text()), path.parent.name
        if not (ZH / f'{name}.json').exists():
            print(f'{name}: no i18n/zh/{name}.json')
            missing += 1
            continue
        pairs = [(k, s[k]) for s in data['structures'] for k in ('en', 'hu', 'tip', 'path') if s.get(k)]
        pairs += [('system', s) for s in data['systems']] + [('region', r[0]) for r in data['regions']]
        pairs += [('phase', p[k]) for p in data.get('phases', []) for k in ('name', 'tip')]
        report(name, pairs, ui | known(name))
    report('cases', texts(json.loads((ROOT / 'data/cases/cases.json').read_text())), known('cases'))
    for path in sorted((ROOT / 'data/xray').glob('*.json')):
        report(f'xray/{path.stem}', texts(json.loads(path.read_text())), known('xray'))
    print(f'{missing} texts without Chinese' if missing else 'All texts have Chinese')
    return bool(missing)


if __name__ == '__main__':
    sys.exit(main())
