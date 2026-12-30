"""Copy the names and teaching notes from chest_text.py, abdomen_text.py, head_text.py, neck_text.py, cervical_text.py, spine_text.py, knee_text.py, hip_text.py, ankle_text.py, shoulder_text.py, elbow_text.py, wrist_text.py, brain_text.py, headcta_text.py or cardiac_text.py into atlas.json without rebuilding the images.

Usage: python tools/update_text.py data/chest/atlas.json
       python tools/update_text.py data/abdomen/atlas.json
       python tools/update_text.py data/head/atlas.json
       python tools/update_text.py data/neck/atlas.json
       python tools/update_text.py data/knee/atlas.json
       python tools/update_text.py data/shoulder/atlas.json
       python tools/update_text.py data/elbow/atlas.json
       python tools/update_text.py data/wrist/atlas.json
       python tools/update_text.py data/spine/atlas.json
       python tools/update_text.py data/hip/atlas.json
       python tools/update_text.py data/brain/atlas.json
       python tools/update_text.py data/cardiac/atlas.json
       python tools/update_text.py data/headcta/atlas.json
Only text changes. To add, remove or reorder structures, run the build script of that part instead.
"""
import json, sys
from importlib import import_module
from pathlib import Path

path = Path(sys.argv[1])
text = import_module(path.resolve().parent.name + '_text')
meta = json.loads(path.read_text(encoding='utf-8'))
notes = {s['k']: {k: v for k, v in s.items() if k != 'masks'} for s in text.STRUCTURES}
meta['structures'] = [notes[s['k']] for s in meta['structures']]
meta['systems'] = text.SYSTEMS
path.write_text(json.dumps(meta, ensure_ascii=False, indent=1) + '\n', encoding='utf-8')
