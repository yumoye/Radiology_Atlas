# Rebuild the data

You need this only to change a scan or its labels. The data in `data/` are ready to use.

- Install: `pip install numpy scipy scikit-image pillow nibabel pydicom SimpleITK TotalSegmentator`
- Get the scan named in [data-sources.md](data-sources.md). `work` is an empty folder for temporary files.
- Run all commands from the main folder. Hand-placed points and outlines in the scripts fit only the named scan.
- Names and notes are in `tools/<region>_text.py`. To update only the text: `python tools/update_text.py data/<region>/atlas.json`
- `python tools/smooth_labels.py data/<region>` smooths label borders. Run it once, last, and not on the aorta, head arteries or heart.

## Chest

`s0913_v1` is the same case from dataset v1.0.

```
TotalSegmentator -i s0913/ct.nii.gz -o vessels -ta lung_vessels
python tools/build_chest.py s0913 vessels s0913_v1 data/chest
python tools/refine_labels.py data/chest
```

## Aorta

```
python tools/build_ctaorta.py s1404 data/ctaorta
```

## Head

`work` must hold `ct`, `t1`, `bone` (bone-kernel CT), `aseg` and `cereb` (FastSurferVINN and CerebNet on `t1`), and `glands`, `eyes`, `ts_head_muscles` and `ts_headneck_bones_vessels` (TotalSegmentator `--ml` on the lowest 150 slices: `head_glands_cavities`, `oculomotor_muscles`, `head_muscles`, `headneck_bones_vessels`), all as `.nii.gz`.

```
python tools/prepare_head.py work
python tools/build_head.py work data/head
```

## Head arteries

```
python tools/build_headcta.py topcow_ct_022_0000.nii.gz topcow_ct_022.nii.gz data/headcta
```

## Head without and with contrast

```
python tools/prepare_headce.py align plain.nii.gz contrast.nii.gz work
for t in head_glands_cavities head_muscles headneck_bones_vessels; do TotalSegmentator -i work/ce.nii.gz -o work/$t.nii.gz --ml -ta $t; done
python tools/prepare_headce.py grid work
cp tools/headce_regions.json work/regions.json
python tools/build_headce.py work data/headce
```

## Brain

The scripts in `tools/brain_segmentation/` run from a work folder that holds them as `s/`, the dataset in `src/` and `fs/`, and FastSurfer results in `fast/`.

1. Run in order: `reg res tissue tissue2 bias gyri deep art3 art4 dti res2 vote cb1 mid vein t2r p1 p2 p3 p4 fin pol clean face`.
2. Correct the labels: `warp`, `refine v/L.npy v/R1.npy 1`, `inside`, `tidy`, `fix`, `twm`, with `refine` and `tidy` after each step, then `faint`. `chk` and `vis` show the result.
3. Run `python tools/build_brain.py work data/brain`. It removes the face from the images; keep this step.

## Neck

`soft` and `bone` are the DICOM folders of the two series. Needs about 7 GB of memory.

```
python tools/prepare_neck.py soft bone work
for t in total headneck_bones_vessels headneck_muscles head_glands_cavities head_muscles craniofacial_structures; do TotalSegmentator -i work/crop.nii.gz -o work/seg/$t.nii.gz --ml -ta $t; done
python tools/build_neck.py work data/neck
```

## Abdomen and pelvis

`ct_dicom` is the folder of series "GK p.v.1 WF". `abdominal_muscles` needs about 32 GB of memory; with less, run it on overlapping parts and join them.

```
python tools/prepare_abdomen.py ct_dicom work
for t in total liver_segments liver_vessels abdominal_muscles vertebrae_body; do TotalSegmentator -i work/ct.nii.gz -o work/$t.nii.gz --ml -ta $t; done
python tools/build_abdomen.py work data/abdomen
```

## Abdomen in four contrast phases

```
python tools/prepare_phases.py align nc.nii.gz art.nii.gz pv.nii.gz del.nii.gz work
for t in total liver_vessels abdominal_muscles vertebrae_body; do TotalSegmentator -i work/ts.nii.gz -o work/$t.nii.gz --ml -ta $t; done
python tools/prepare_phases.py grid work
cp tools/phases_ureter.json work/ureter.json; cp tools/phases_regions.json work/regions.json
python tools/build_phases.py work data/phases
```

## Heart

`HEART_V3` is the unpacked zip file.

```
python tools/prepare_cardiac.py average HEART_V3 work
TotalSegmentator -i work/heart.nii.gz -o work/total_mr.nii.gz --ml -ta total_mr
python tools/prepare_cardiac.py labels work
python tools/cardiac_segmentation/segment.py work
python tools/cardiac_segmentation/smooth.py work
python tools/build_cardiac.py work data/cardiac
```

## Cervical spine

Put the T1w and T2w images in `work/t1/` and `work/t2/` as `sub-brnoCeitec03.nii.gz`. `CERVICAL_WORK` must be an absolute path.

1. `export CERVICAL_WORK=/path/to/work`, then in `tools/cervical_segmentation/` run `step1_align.py` and `step2_grid.py`.
2. In `work`, run TotalSpineSeg with `--iso` on `in/t1.nii.gz` (output `tss1`) and `in/t2.nii.gz` (output `tss2`), and the rootlets model on T2 (output `rl_out/a.nii.gz`).
3. Run `step3` to `step11` in order.
4. From the main folder: `python tools/build_cervical.py work data/cervical`

## Lumbar spine

Between the two steps, run SPINEPS (T2w model) and TotalSegmentator `total_mr` on `work/sub-41_T2w.nii.gz`.

```
python tools/prepare_spine.py nifti images/41_t2_SPACE.mha work
python tools/prepare_spine.py volumes images/41_t2_SPACE.mha masks/41_t2_SPACE.mha SPINEPS_RAW.nii.gz TOTAL_MR.nii.gz work
python tools/segment_spine.py work
python tools/build_spine.py work data/spine
```

## Shoulder

```
python tools/prepare_shoulder.py s0419 work
python tools/shoulder_segmentation/segment.py work
python tools/build_shoulder.py work data/shoulder
```

## Elbow

```
python tools/prepare_elbow.py s0154/mri.nii.gz work
python tools/elbow_segmentation/segment.py work
python tools/build_elbow.py work data/elbow
```

## Wrist

```
python tools/prepare_wrist.py s0461 work
for s in step1_bones_tendons step2_soft_tissue step3_tidy step4_refine; do python tools/wrist_segmentation/$s.py work; done
python tools/build_wrist.py work data/wrist
python tools/smooth_labels.py data/wrist
```

## Hip

Download the series with `idc-index`: water `1.3.6.1.4.1.14519.5.2.1.3320.3273.150128780371231111927315487993`, in-phase `1.3.6.1.4.1.14519.5.2.1.3320.3273.967551407809572485935015545493`.

```
python tools/prepare_hip.py nifti WATER_DIR INPHASE_DIR work
TotalSegmentator -i work/inphase.nii.gz -o work/total_mr.nii.gz --ml --task total_mr
python tools/prepare_hip.py volumes work
python tools/segment_hip.py work
python tools/build_hip.py work data/hip
```

## Knee

Use the files in `S4/w1/SagDESS_bilat/RIGHT` of `in-vivo-longitudinal-study.zip`.

```
python tools/prepare_knee.py echo0.nii.gz echo1.nii.gz work
python tools/segment_knee.py work
python tools/build_knee.py work data/knee
```

## Ankle

```
python tools/prepare_ankle.py s0136 work
python tools/ankle_segmentation/segment.py work
python tools/build_ankle.py work data/ankle
```

## X-rays

Points placed by hand are in `tools/xray/points_*.txt`, names and notes in `tools/xray/*_text.py`. A region goes on the public site only while its `reviewed` is `True`.

```
python tools/xray/build_xray.py PA.dcm LATERAL.dcm
python tools/xray/build_breast.py CC_recent.DCM MLO_recent.DCM
python tools/xray/build_gi.py FOLDER
python tools/xray/build_cards.py
```

The mammograms are in `Dataset/Normal_cases/28/` of the dataset. `FOLDER` holds the source images named in `SOURCES` of `gi_text.py`.

## Cases

- CT cases: [tools/cases/README.md](../tools/cases/README.md)
- Fractures: edit `tools/fractures/text.py`, then run `python tools/fractures/build_cases.py`. `build_films.py FRACATLAS_DIR` crops the films again.

## Pictures on the home page

These need Playwright with Chromium.

```
python tools/build_cards.py [region ...]     # cards of the scans
python tools/build_volume.py [region ...]    # turning 3D models
```
