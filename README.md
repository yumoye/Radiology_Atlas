# AI-Assisted Radiology Atlas

An interactive atlas of radiological anatomy for teaching, in English and Chinese. Live site: **https://atlas.biomedcloud.org**

- 18 labeled CT and MRI scans from head to ankle, in axial, coronal and sagittal planes
- Labeled chest X-rays, mammograms and GI contrast studies
- 24 common CT cases and 8 fracture X-ray cases, shown beside normal images
- Teaching notes, reading orders, quizzes and local DICOM import

**For teaching only, not for diagnosis.** Labels, findings and notes were prepared with AI and reviewed by a radiologist.

## Run it

```
python3 -m http.server 8000
```

Open http://localhost:8000 for the atlas, or `/cases.html`, `/fractures.html` and `/xray.html` for the other pages.

## Use it

| Action | How |
|---|---|
| Change slice | Scroll, ↑ ↓, or drag the scout image |
| Change plane | A, C, S |
| Show or hide labels | L |
| Window presets | 0–4 |
| Zoom, reset | + −, R |

## Build the website

```
pip install numpy pillow
python3 tools/build_public.py OUT_DIR https://example.org/
```

`OUT_DIR` must be new or empty. Upload its contents to any static web host.

## Languages

English texts are in the pages and data files; their Chinese versions are in `i18n/zh/`, looked up by the English wording. After changing an English text, change its entry there too. `python3 tools/check_zh.py` lists texts of the data files without Chinese.

## Files

| Path | Content |
|---|---|
| `index.html`, `cases.html`, `fractures.html`, `xray.html` | The viewers |
| `data/` | Images, labels and notes |
| `i18n/` | Chinese texts |
| `tools/` | Scripts that made the data and build the website |
| [docs/rebuild.md](docs/rebuild.md) | How to rebuild the data |
| [docs/data-sources.md](docs/data-sources.md) | Sources, licenses and limits of each scan |

## Licenses

The code is under the [MIT License](LICENSE). It does not cover the images and labels in `data/` or the pictures in `tools/public/img/`.

These images come from public datasets and keep their own licenses, mostly CC BY 4.0. Two need extra care:

- The head CT angiogram (`data/headcta/`) may not be used commercially without permission of the data owner.
- Some GI contrast views are CC BY-SA 3.0.

See [docs/data-sources.md](docs/data-sources.md) and the [credits page](https://atlas.biomedcloud.org/credits.html) before reusing any image.
