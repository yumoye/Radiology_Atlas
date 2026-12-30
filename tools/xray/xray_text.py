"""Names, groups and teaching notes of the chest X-ray views.

ITEMS[view]: id -> (name, short name, group, key structure, note). VIEWS: what the page says about each view.
"""
ORD = 'first second third fourth fifth sixth seventh eighth ninth'.split()
REGION = dict(
    name='Chest', heading='Chest X-ray', page='Chest X-ray anatomy',
    src='Images: <a href="https://doi.org/10.7937/k9/tcia.2015.lo9ql9sx" target="_blank" rel="noopener">LIDC-IDRI</a>, case LIDC-IDRI-0225, The Cancer Imaging Archive, '
        '<a href="https://creativecommons.org/licenses/by/3.0/" target="_blank" rel="noopener">CC BY 3.0</a>. Contrast was adjusted, and outlines were added.')
GROUPS = [['bone', 'Bones'], ['air', 'Airways'], ['heart', 'Heart and vessels'], ['lung', 'Lungs, pleura and diaphragm']]

RIB = {
    1: 'The first rib is short, broad and strongly curved. It frames the lung apex, and the clavicle crosses its front end. The costochondral junction often looks dense here. Do not call it a nodule before comparing the other side.',
    2: 'The second rib lies just below the first and is longer. When you count ribs, start at the first rib and follow each one from the spine outward.'}
RIB_NOTE = ('The posterior part leaves the spine almost horizontally and is the easier part to see. The anterior part slopes down and inward and ends '
            'where the costal cartilage begins, because cartilage that has not calcified is not visible.')


def rib(side, i):
    note = RIB.get(i, RIB_NOTE) + ' Each border is drawn only as far as it can be followed. Dashed parts are hidden by other structures and were estimated.'
    return f'{side} {ORD[i - 1]} rib', f'{side[0]}{i}', 'bone', False, note


PA = {
    'clavicle_r': ('Right clavicle', 'Right clavicle', 'bone', True, 'To check rotation, compare the distance from each medial clavicle end to the spinous processes. The two distances should be about equal.'),
    'clavicle_l': ('Left clavicle', 'Left clavicle', 'bone', True, 'The clavicle hides part of the lung apex. Compare the apex above and below it with the other side.'),
    'scapula_r': ('Right scapula', 'Right scapula', 'bone', True, 'In a good PA view the arms are turned so that the scapulae move out of the lungs. The medial border can look like a pleural line. Follow it beyond the ribs to tell them apart.'),
    'scapula_l': ('Left scapula', 'Left scapula', 'bone', True, 'The lower medial border is not drawn, because the chest wall hides it. A scapular border that continues outside the chest is not a pneumothorax line.'),
    'spine_r': ('Right scapular spine', 'Right scapular spine', 'bone', False, 'The ridge on the back of the scapula. It runs outward and ends as the acromion.'),
    'spine_l': ('Left scapular spine', 'Left scapular spine', 'bone', False, 'The ridge on the back of the scapula. It runs outward and ends as the acromion.'),
    'coracoid_r': ('Right coracoid process', 'Right coracoid', 'bone', False, 'This part of the scapula points forward. In this view it is seen end-on, as a rounded shadow below the clavicle.'),
    'coracoid_l': ('Left coracoid process', 'Left coracoid', 'bone', False, 'This part of the scapula points forward. In this view it is seen end-on, as a rounded shadow below the clavicle.'),
    'acromion_r': ('Right acromion', 'Right acromion', 'bone', False, 'The acromion is the lateral end of the scapular spine and meets the clavicle at the acromioclavicular joint. It is cut off by the edge of the image.'),
    'acromion_l': ('Left acromion', 'Left acromion', 'bone', False, 'Only its medial end is inside the image. Look at the shoulders on every chest film, because fractures and bone lesions are easily missed there.'),
    'humerus_r': ('Right humeral head', 'Right humeral head', 'bone', False, 'The humeral head overlaps the glenoid. It is only partly inside the image.'),
    'humerus_l': ('Left humeral head', 'Left humeral head', 'bone', False, 'The humeral head overlaps the glenoid. It is only partly inside the image.'),
    'sp_c7': ('C7 spinous process', 'C7 spinous process', 'bone', False, 'Only the upper edge is outlined. The level was counted from the first rib and should be checked, because the lower neck is only partly visible.'),
    'sp_t1': ('T1 spinous process', 'T1 spinous process', 'bone', False, 'Seen end-on through the air in the trachea. The spinous processes mark the midline behind, and the medial clavicle ends mark it in front.'),
    'sp_t2': ('T2 spinous process', 'T2 spinous process', 'bone', False, 'Seen end-on through the trachea. A spinous process can lie a little off the midline without any rotation of the patient, so look at several.'),
    'sp_t3': ('T3 spinous process', 'T3 spinous process', 'bone', False, 'Seen end-on through the trachea, between the medial ends of the clavicles.'),
    'sp_t4': ('T4 spinous process', 'T4 spinous process', 'bone', False, 'Seen end-on. Thoracic spinous processes slope down, so each one projects lower than its own vertebral body.'),
    'trachea': ('Trachea', 'Trachea', 'air', True, 'The air column lies near the midline. It may bend slightly to the right beside the aortic arch. If it is displaced, ask whether something pushes it or pulls it, after you have excluded rotation.'),
    'carina': ('Carina', 'Carina', 'air', True, 'The ridge where the trachea divides. The mean bifurcation angle is about 60°, and 95% of people lie between 40° and 80°. A wide angle can come from a mass or enlarged nodes below the carina or from a large left atrium, but the angle alone is a weak sign.'),
    'bronchus_r': ('Right main bronchus', 'Right main bronchus', 'air', True, 'Shorter and steeper than the left. This is why inhaled objects and a tube placed too deep more often enter the right side. The lower wall is dashed because it is only faintly visible.'),
    'bronchus_l': ('Left main bronchus', 'Left main bronchus', 'air', True, 'Longer and more horizontal than the right. It passes below the aortic arch, and the left pulmonary artery curves over it.'),
    'paratracheal': ('Right paratracheal stripe', 'Right paratracheal stripe', 'lung', True, 'The tracheal wall, the pleura and a little fat, seen between air in the trachea and air in the right lung. It is visible in about 90% of normal PA films and is normally thinner than 4 mm.'),
    'azygos': ('Azygos arch', 'Azygos arch', 'heart', True, 'The azygos vein arches forward over the right main bronchus to the superior vena cava. It is seen end-on in the angle between trachea and bronchus. On an upright film it should measure 10 mm or less. It is wider when the patient lies down.'),
    'svc': ('Superior vena cava border', 'Superior vena cava', 'heart', True, 'The straight upper part of the right mediastinal border. Its edge is faint, because the vein lies close to the spine shadow.'),
    'ra': ('Right atrial border', 'Right atrium', 'heart', True, 'The right atrium forms the lower part of the right heart border. In this person it reaches only a little beyond the spine. If this border is lost, look for disease in the middle lobe.'),
    'subclavian_l': ('Left subclavian artery border', 'Left subclavian artery', 'heart', False, 'Above the aortic arch, the left mediastinal border is a soft curve formed mainly by the left subclavian artery. It fades upward.'),
    'aortic_arch': ('Aortic arch (aortic knob)', 'Aortic arch', 'heart', True, 'The first bulge of the left mediastinal border. The arch is seen nearly end-on. A blurred or unusually wide outline needs an explanation, above all after trauma.'),
    'ap_window': ('Aortopulmonary window', 'Aortopulmonary window', 'heart', True, 'The space between the aortic arch and the left pulmonary artery. Its lateral border is normally concave or straight. A border that bulges toward the lung suggests enlarged nodes or another mass.'),
    'desc_aorta': ('Descending aorta, left border', 'Descending aorta', 'heart', True, 'A long, nearly straight line seen through the heart. If part of it disappears, look for consolidation, collapse or fluid in the left lower chest.'),
    'pa_l': ('Left pulmonary artery, upper border', 'Left pulmonary artery', 'heart', True, 'The left pulmonary artery passes over the left main bronchus. This is why the left hilum is usually higher than the right.'),
    'hilum_l': ('Left hilum', 'Left hilum', 'heart', True, 'Mostly pulmonary arteries and veins. Compare both hila for size, density and position.'),
    'hilum_r': ('Right hilum', 'Right hilum', 'heart', True, 'Mostly vessels, with the right interlobar artery as its largest part. A lobulated or unusually dense hilum suggests nodes or a mass.'),
    'ipa_r': ('Right interlobar pulmonary artery', 'Right interlobar artery', 'heart', True, 'The descending branch of the right pulmonary artery, beside the bronchus intermedius. It narrows evenly as it runs down and outward.'),
    'laa': ('Left atrial appendage region', 'Left atrial appendage', 'heart', True, 'The part of the left heart border between the pulmonary trunk and the left ventricle. It is normally flat or slightly concave. A bulge here suggests an enlarged left atrium.'),
    'lv': ('Left ventricular border', 'Left ventricle', 'heart', True, 'The left ventricle forms most of the left heart border and the apex. If the upper part of this border is lost, look for disease in the lingula.'),
    'hemidiaphragm_r': ('Right hemidiaphragm', 'Right hemidiaphragm', 'lung', True, 'Usually a little higher than the left, as here. Lung tissue continues behind and below the visible dome, so look through it for lesions.'),
    'hemidiaphragm_l': ('Left hemidiaphragm', 'Left hemidiaphragm', 'lung', True, 'The stomach lies below it. The medial part is dashed because the heart covers it and its edge is faint.'),
    'cp_r': ('Right costophrenic angle', 'Right costophrenic angle', 'lung', True, 'Normally sharp. A blunt angle suggests pleural fluid or scarring.'),
    'cp_l': ('Left costophrenic angle', 'Left costophrenic angle', 'lung', True, 'Normally sharp. A small effusion fills the posterior angle first, so it may be visible only on the lateral view.'),
    'cardiophrenic_r': ('Right cardiophrenic angle', 'Right cardiophrenic angle', 'lung', False, 'Where the right heart border meets the diaphragm. Common causes of a rounded shadow here are a fat pad, a pericardial cyst and a hernia.'),
    'cardiophrenic_l': ('Left cardiophrenic angle', 'Left cardiophrenic angle', 'lung', False, 'Where the heart apex meets the left hemidiaphragm. A fat pad may make this angle hazy in healthy people.'),
    'bubble': ('Gastric air bubble', 'Gastric air bubble', 'lung', True, 'Air in the stomach below the left hemidiaphragm. The lateral view shows the flat air-fluid level of an upright patient. Free air would lie directly under the thin dome instead.')}

LAT = {
    'sternum': ('Sternum', 'Sternum', 'bone', True, 'The sternum is seen in profile when the view is not rotated. The front line is its anterior cortex, and the back line is the edge toward the lung.'),
    **{f't{i}': (f'T{i} vertebral body', f'T{i}', 'bone', True, 'Vertebral bodies should look darker from top to bottom, because less soft tissue lies over the lower chest. If they become whiter instead, look for disease in a lower lobe or for pleural fluid. '
                 'The endplates are visible edges. The front and back walls are estimated. The level was matched to the CT of the same person and should be checked.') for i in range(4, 10)},
    'disc': ('Intervertebral disc spaces', 'Disc spaces', 'bone', False, 'The spaces T6/T7, T7/T8 and T8/T9 are marked. Compare height and endplates with the neighboring levels.'),
    'foramen': ('Intervertebral foramina', 'Foramina', 'bone', True, 'Dark ovals behind the vertebral bodies, where the spinal nerves leave the canal. Right and left overlap in a true lateral view.'),
    'scapula': ('Scapular borders', 'Scapular borders', 'bone', False, 'Long vertical lines across the upper spine. They belong to both scapulae. The side of each line cannot be told from this view alone.'),
    'trachea': ('Trachea', 'Trachea', 'air', True, 'The air column runs down and slightly backward. The posterior wall is thin, because lung lies behind it.'),
    'bronchus_rul': ('Right upper lobe bronchus, end-on', 'Right upper lobe bronchus', 'air', True, 'The upper of the two round air shadows, with a vessel projected over it. It is often harder to see than the left one. Its identity was inferred from its level on the PA view and should be checked.'),
    'bronchus_lul': ('Left upper lobe bronchus, end-on', 'Left upper lobe bronchus', 'air', True, 'The lower and usually clearer round air shadow. The left pulmonary artery passes over and behind it. Its identity was inferred from its level on the PA view and should be checked.'),
    'aortic_arch': ('Aortic arch', 'Aortic arch', 'heart', True, 'Only the upper back part has a clear edge, where the arch borders the retrotracheal space. The front part is dashed.'),
    'pa_r': ('Right pulmonary artery and right hilum', 'Right pulmonary artery', 'heart', True, 'A dense oval in front of the bronchi. The right pulmonary artery crosses in front of the airway.'),
    'pa_l': ('Left pulmonary artery', 'Left pulmonary artery', 'heart', True, 'It arches over the left main bronchus and lies behind the air column. Only part of its shadow can be separated from its surroundings here.'),
    'rv': ('Anterior heart border (right ventricle)', 'Right ventricle', 'heart', True, 'The right ventricle is the most anterior part of the heart. An enlarged right ventricle fills the space behind the sternum.'),
    'la': ('Posterior heart border, left atrium', 'Left atrium', 'heart', True, 'The left atrium forms the upper part of the posterior heart border, just below the bronchi. If it enlarges, it bulges backward.'),
    'lv': ('Posterior heart border, left ventricle', 'Left ventricle', 'heart', True, 'The left ventricle forms the lower part of the posterior heart border. The point where the names change was set from the CT of the same person and is approximate.'),
    'retrotracheal': ('Retrotracheal space', 'Retrotracheal space', 'lung', True, 'The clear triangle between trachea, spine and aortic arch. A shadow here can come from the esophagus, an aberrant right subclavian artery, the thyroid or nodes.'),
    'retrosternal': ('Retrosternal space', 'Retrosternal space', 'lung', True, 'Lung in front of the heart and great vessels. Look here for an anterior mediastinal mass or a large right ventricle.'),
    'retrocardiac': ('Retrocardiac space', 'Retrocardiac space', 'lung', True, 'Lung between the heart and the spine. Disease in the lower lobes that the heart hides on the PA view is often clearer here.'),
    'hemidiaphragm_r': ('Right hemidiaphragm', 'Right hemidiaphragm', 'lung', True, 'It can be followed from front to back, because the heart does not rest on it as it does on the left. In a left lateral view its back part projects below the left one, as here.'),
    'hemidiaphragm_l': ('Left hemidiaphragm', 'Left hemidiaphragm', 'lung', True, 'Its front part disappears where the heart lies on it. The gastric air bubble lies below it. These two signs tell the sides apart.'),
    'cp_post': ('Posterior costophrenic angles', 'Posterior costophrenic angles', 'lung', True, 'The deepest part of the pleural space on an upright film. A small effusion blunts these angles before it is visible on the PA view.'),
    'bubble': ('Gastric air bubble', 'Gastric air bubble', 'lung', True, 'Air in the stomach, with a flat air-fluid level. Its upper edge is faint in this view.')}

VIEWS = {
    'chest-pa': dict(name='PA', detail=1, title='Chest X-ray, PA view', sides=['R', 'L'],
        about='The patient stands facing the detector, and the beam passes from back to front. The heart lies close to the detector, so it is magnified less than on an AP film.',
        steps=[['Technique', 'Check the side marker, rotation, inspiration and exposure. The medial clavicle ends should be at equal distances from the spinous processes.', ['clavicle_r', 'clavicle_l', 'sp_t2', 'sp_t3']],
               ['Airway', 'Follow the trachea to the carina and into both main bronchi.', ['trachea', 'carina', 'bronchus_r', 'bronchus_l']],
               ['Mediastinum', 'Follow the right border and then the left border from top to bottom.', ['paratracheal', 'azygos', 'svc', 'subclavian_l', 'aortic_arch', 'ap_window', 'desc_aorta']],
               ['Heart', 'Compare the width of the heart with the inner width of the chest. On an adult PA film the ratio is normally at most 0.5. It is about 0.4 here.', ['ra', 'laa', 'lv']],
               ['Hila', 'Compare size, density and height. The left hilum is usually a little higher.', ['hilum_r', 'hilum_l', 'ipa_r', 'pa_l']],
               ['Lungs', 'Compare right and left from the apex to the base. Look again behind the clavicles, behind the heart and below the domes.', []],
               ['Diaphragm and pleura', 'Look for sharp angles, and for air below the domes.', ['hemidiaphragm_r', 'hemidiaphragm_l', 'cp_r', 'cp_l', 'bubble']],
               ['Bones', 'Follow each rib, then look at the clavicles, scapulae and shoulders.', ['scapula_r', 'scapula_l', 'humerus_r', 'humerus_l', '@ribs']]]),
    'chest-lat': dict(name='Lateral', detail=1, title='Chest X-ray, lateral view', sides=['Front', 'Back'],
        about='The same person on the same day. The front of the chest is on the left of the image. The projection is taken to be a left lateral view, with the left side against the detector.',
        steps=[['Airway', 'Follow the trachea down to the two round upper lobe bronchi.', ['trachea', 'bronchus_rul', 'bronchus_lul']],
               ['Clear spaces', 'Three areas should look dark: behind the trachea, behind the sternum and behind the heart.', ['retrotracheal', 'retrosternal', 'retrocardiac']],
               ['Hila', 'The right pulmonary artery lies in front of the bronchi. The left one passes over and behind them.', ['pa_r', 'pa_l', 'aortic_arch']],
               ['Heart', 'The right ventricle is in front. The left atrium and left ventricle are behind.', ['rv', 'la', 'lv']],
               ['Diaphragm and pleura', 'Tell the two domes apart, then look at both posterior angles.', ['hemidiaphragm_r', 'hemidiaphragm_l', 'cp_post', 'bubble']],
               ['Spine and sternum', 'The vertebral bodies should become darker from top to bottom.', ['t4', 't5', 't6', 't7', 't8', 't9', 'foramen', 'disc', 'sternum']]])}

ITEMS = {'chest-pa': PA, 'chest-lat': LAT}
