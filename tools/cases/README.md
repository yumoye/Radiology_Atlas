# Common CT cases

`cases.html` shows six common diagnoses each of the chest, the abdomen, the head and the neck beside the normal scan of the region (`data/chest`, `data/abdomen`, `data/head`, `data/neck`). A region with `reviewed=False` in `make_cases.py` is left out of the public site.

1. `segment/prep.py` crops and resamples the downloaded scans. `segment/seg_*.py` outline the findings. They use local working paths and record how each outline was made.
2. `python3 tools/cases/build_volumes.py WORK_DIR data/cases pe ad pn px ef ms sb us aa lm co dv` packs the scans and outlines. The neck cases are `pt na lx nm cb gt`; `segment/seg_neck.py` lists the thyroid mask it needs.
   The head needs finer steps of density: `python3 tools/cases/build_volumes.py WORK_DIR data/cases ih is sa sd mg hc --step 1`. `segment/head_align.py` first turns each head to the position of the normal head.
3. `python3 tools/cases/make_cases.py data/cases/cases.json` writes the findings, notes and sources.

| Case | Scan | Source | License |
|---|---|---|---|
| Pulmonary embolism | PE_008 | ChestPathCT5-S100, Zenodo 18256797 | CC0 1.0 |
| Aortic dissection | s1361 | TotalSegmentator v3, Zenodo 22688904 | CC BY 4.0 |
| Pneumonia | s1206 | TotalSegmentator v3, Zenodo 22688904 | CC BY 4.0 |
| Pneumothorax | Pneumothorax_18 | ChestPathCT5-S100, Zenodo 18256797 | CC0 1.0 |
| Pleural effusion | Fluid_007 | ChestPathCT5-S100, Zenodo 18256797 | CC0 1.0 |
| Lung mass | Mass_002 | ChestPathCT5-S100, Zenodo 18256797 | CC0 1.0 |
| Small bowel obstruction | s0965 | TotalSegmentator v3, Zenodo 22688904 | CC BY 4.0 |
| Ureteral stone | s0306 | TotalSegmentator v3, Zenodo 22688904 | CC BY 4.0 |
| Abdominal aortic aneurysm | s1387 | TotalSegmentator v3, Zenodo 22688904 | CC BY 4.0 |
| Liver metastases (suspected) | s0589 | TotalSegmentator v3, Zenodo 22688904 | CC BY 4.0 |
| Right-sided colitis | s0238 | TotalSegmentator v3, Zenodo 22688904 | CC BY 4.0 |
| Sigmoid diverticulitis | s0328 | TotalSegmentator v3, Zenodo 22688904 | CC BY 4.0 |
| Deep intracerebral hemorrhage | patient 000090 | León stroke triage dataset, Zenodo 21162781 | CC BY 4.0 |
| Early middle cerebral artery infarct | 2.25.77281696411585374868686191488268247719 | CPAISD, Zenodo 10892316 | CC BY 4.0 |
| Subarachnoid hemorrhage | s1681 | TotalSegmentator v3, Zenodo 22688904 | CC BY 4.0 |
| Subdural hematoma | s1940 | TotalSegmentator v3, Zenodo 22688904 | CC BY 4.0 |
| Skull base mass (probable meningioma) | s0567 | TotalSegmentator v3, Zenodo 22688904 | CC BY 4.0 |
| Hydrocephalus | s1693 | TotalSegmentator v3, Zenodo 22688904 | CC BY 4.0 |
| Peritonsillar infection | s1185 | TotalSegmentator v3, Zenodo 22688904 | CC BY 4.0 |
| Deep neck abscess (probable) | s0925 | TotalSegmentator v3, Zenodo 22688904 | CC BY 4.0 |
| Laryngeal tumor | s0254 | TotalSegmentator v3, Zenodo 22688904 | CC BY 4.0 |
| Large lymph node mass | s1114 | TotalSegmentator v3, Zenodo 22688904 | CC BY 4.0 |
| Carotid body tumor (probable) | s0063 | TotalSegmentator v3, Zenodo 22688904 | CC BY 4.0 |
| Retrosternal goiter | s0994 | TotalSegmentator v3, Zenodo 22688904 | CC BY 4.0 |

Findings, outlines and notes were prepared with AI. A radiologist reviewed them. The hemorrhage scan comes from picture exports in a brain window without a scale: its voxel size was fitted to the normal head, so it is not fit for measurement. The datasets give no exact diagnosis for the abdominal, head and neck cases; the titles are readings of the images. For teaching only, not for diagnosis.

`python3 tools/cases/build_cards.py [case ...]` draws the pictures on the home page cards (`tools/public/img/case-<id>.webp`). It needs Playwright with Chromium.
