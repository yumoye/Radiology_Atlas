"""Names, groups and teaching notes of the two mammogram views. ITEMS[view]: id -> (name, short name, group, key structure, note)."""
GROUPS = [['skin', 'Skin and nipple', '#f2cf66'], ['gland', 'Glandular tissue, fat and ligaments', '#86dcae'], ['wall', 'Chest wall and axilla', '#cdb4ff'], ['vessel', 'Vessels and calcifications', '#ff9d94']]

REGION = dict(
    reviewed=True, name='Breast', heading='Mammogram', page='Mammogram anatomy',
    legend='Solid line: visible edge, or the course of a ligament. Dashed line: no clear edge, so its course is an estimate. Dot: a region without a border of its own.',
    src='Images: <a href="https://doi.org/10.5281/zenodo.11446259" target="_blank" rel="noopener">Breast Masses Dataset with Precisely Annotated Sequential Mammograms</a>, normal case 28, '
        'Loizidou K. et al., University of Cyprus, <a href="https://creativecommons.org/licenses/by/4.0/" target="_blank" rel="noopener">CC BY 4.0</a>. '
        'Empty background was cut off, contrast was adjusted, and outlines were added.')

SKIN = 'The outer line is the edge of the breast, and the inner line is the inside of the skin where it is clear. The skin is a thin bright line, usually up to about 2 mm thick, and it is thicker at the areola. Compare it with the other breast to find local thickening or retraction.'
NIPPLE = 'The nipple should be in profile in at least one view. If it is not, it can look like a mass behind the areola. It is faint here because it is thin and surrounded by air. Turn on Fine detail to see it better.'
AREOLA = 'The skin of the areola is thicker than the rest of the skin. This is normal. The dot marks the region, because it has no sharp border here.'
FRONT = 'Fat between the skin and the glandular tissue. It is dark, so the ligaments and vessels that cross it are easy to see.'
GLAND = ('Glandular and fibrous tissue have the same brightness and cannot be told apart. The dataset lists this breast as density category c, heterogeneously dense, which can hide small masses. '
         'The outline encloses the dense part. It is dashed where the tissue fades into fat. Thinner strands of glandular tissue continue toward the nipple.')
BACK = 'Fat between the glandular tissue and the pectoral muscle. A new density in this dark zone needs a careful look.'
COOPER = 'Cooper ligaments are thin fibrous bands that run through the breast to the skin. They are normally gently curved. Straightened, thickened or converging bands can be a sign of distortion.'
VEIN = 'A smooth, tubular band without calcium in its wall. Veins are usually wider than arteries. That this vessel is a vein is inferred from its width.'
ARTERY = ('Two parallel, broken lines of calcium lie in the vessel wall, like a tram track. This is a typically benign calcification. '
          'The two lines drawn here are the vessel walls. Turn labels off and zoom in to see the calcium.')
CALC = ('Two dense, round spots with smooth edges, each about 1 mm wide. Round, scattered calcifications like these are typically benign. '
        'Two spots at similar depths are seen in the other view. Select No labels and zoom in to look at their edges.')
SKINCALC = 'A small dense spot projected over the thin nipple and areola region in both views. This position suggests that it lies in or on the skin. A tangential view can prove this when it matters.'

ITEMS = {
    'breast-cc': {
        'skin': ('Skin', 'Skin', 'skin', True, SKIN),
        'nipple': ('Nipple', 'Nipple', 'skin', True, NIPPLE),
        'areola': ('Areola', 'Areola', 'skin', False, AREOLA),
        'fold': ('Skin fold, outer side', 'Skin fold', 'skin', False, 'A bright band with a sharp edge, where the skin is folded at the outer back corner. Folds come from positioning. They can hide tissue or look like a lesion.'),
        'fat_front': ('Subcutaneous fat', 'Subcutaneous fat', 'gland', True, FRONT),
        'gland': ('Fibroglandular tissue', 'Fibroglandular tissue', 'gland', True, GLAND + ' It is often densest in the outer half, as here.'),
        'fat_back': ('Retroglandular fat', 'Retroglandular fat', 'gland', True, BACK),
        'cooper1': ('Cooper ligament behind the areola', 'Cooper ligament 1', 'gland', True, COOPER),
        'cooper2': ('Cooper ligament, inner side', 'Cooper ligament 2', 'gland', False, COOPER),
        'artery': ('Calcified artery', 'Calcified artery', 'vessel', True, ARTERY),
        'vein': ('Vein, inner side', 'Vein, inner side', 'vessel', True, VEIN),
        'vein_out': ('Vein, outer side', 'Vein, outer side', 'vessel', False, VEIN),
        'calc': ('Round calcifications', 'Round calcifications', 'vessel', True, CALC),
        'skin_calc': ('Skin calcification, probable', 'Skin calcification, probable', 'vessel', False, SKINCALC)},
    'breast-mlo': {
        'skin': ('Skin', 'Skin', 'skin', True, SKIN),
        'nipple': ('Nipple', 'Nipple', 'skin', True, NIPPLE),
        'areola': ('Areola', 'Areola', 'skin', False, AREOLA),
        'fat_front': ('Subcutaneous fat', 'Subcutaneous fat', 'gland', True, FRONT),
        'gland': ('Fibroglandular tissue', 'Fibroglandular tissue', 'gland', True, GLAND),
        'fat_back': ('Retroglandular fat', 'Retroglandular fat', 'gland', True, BACK),
        'cooper1': ('Cooper ligament, upper', 'Cooper ligament 1', 'gland', True, COOPER),
        'cooper2': ('Cooper ligament, front', 'Cooper ligament 2', 'gland', False, COOPER + ' Here the glandular tissue is drawn out to a point where the ligament attaches.'),
        'cooper4': ('Cooper ligament, lower', 'Cooper ligament 3', 'gland', False, COOPER),
        'pectoral': ('Pectoral muscle', 'Pectoral muscle', 'wall', True, 'The muscle should be wide at the top, have a front border that is straight or bulges forward, and ideally reach down to about the level of the nipple. This shows that the back of the breast was included. Here the muscle leaves the image above nipple level. Its lower border fades, so it is dashed.'),
        'node1': ('Axillary lymph node, uppermost', 'Lymph node 1', 'wall', True, 'Normal axillary nodes are often visible in the MLO view, projected over the pectoral muscle. They have smooth edges, and many contain fat. In this one no fatty center can be made out.'),
        'node2': ('Axillary lymph node, second', 'Lymph node 2', 'wall', False, 'A node with a soft edge over the pectoral muscle, without a visible fatty center. Judge nodes by shape, density and a fatty center, and compare them with the other side and earlier images.'),
        'node3': ('Axillary lymph node, third', 'Lymph node 3', 'wall', False, 'A long, curved node. Its lower edge is hollow where fat enters the hilum.'),
        'node4': ('Axillary lymph node, lowest', 'Lymph node 4', 'wall', True, 'The node curves around the fat in its hilum like a horseshoe. This fatty center is a typical sign of a normal node.'),
        'hilum': ('Fatty hilum of lymph node 4', 'Fatty hilum', 'wall', True, 'The dark notch in the node is fat in the hilum, where the vessels enter and leave. If a node loses this fat, becomes round or becomes dense, it needs attention.'),
        'artery': ('Calcified artery', 'Calcified artery', 'vessel', True, ARTERY),
        'vein1': ('Superficial vein, front', 'Vein 1', 'vessel', True, VEIN),
        'vein2': ('Vein, back', 'Vein 2', 'vessel', False, VEIN),
        'imf': ('Inframammary fold', 'Inframammary fold', 'wall', True, 'The angle where the lower breast meets the upper abdomen. It should be included and open. The dot marks the angle.'),
        'abdomen': ('Upper abdominal wall', 'Abdominal wall', 'wall', False, 'Skin and fat of the upper abdomen overlap the lowest back part of the breast. The line is the edge of this overlap. When a little of it is seen, the lowest part of the breast was included.'),
        'calc': ('Round calcifications', 'Round calcifications', 'vessel', True, CALC),
        'skin_calc': ('Skin calcification, probable', 'Skin calcification, probable', 'vessel', False, SKINCALC)}}

VIEWS = {
    'breast-cc': dict(name='CC', title='Right breast, CC view', sides=['R CC', ''], ends=['Outer side', 'Inner side'],
        about='Craniocaudal view. The breast is pressed flat, and the beam passes from top to bottom. The outer side is at the top of the image and the chest wall is on the right. A woman of 58 years. The dataset lists this case as BI-RADS 1.',
        steps=[['Positioning', 'Is the nipple in profile and in the middle? Is fat visible at the back edge?', ['nipple', 'fat_back', 'fold']],
               ['Skin and nipple', 'Follow the skin line and look for thickening or retraction.', ['skin', 'nipple', 'areola']],
               ['Density', 'Judge how much glandular tissue there is, and whether it could hide a mass.', ['gland']],
               ['Fat zones', 'Look in front of the glandular tissue and behind it.', ['fat_front', 'fat_back']],
               ['Ligaments', 'Look for bands that are pulled straight or run to one point.', ['cooper1', 'cooper2']],
               ['Calcifications', 'Zoom in and look at the shape and the distribution.', ['calc', 'artery', 'skin_calc']],
               ['Comparison', 'Find each finding again in the MLO view at the same depth behind the nipple. Compare it with the other breast and with earlier images.', []]]),
    'breast-mlo': dict(name='MLO', title='Right breast, MLO view', sides=['R MLO', ''], ends=['Upper outer', 'Lower inner'],
        about='Mediolateral oblique view of the same breast on the same day. The beam passes at about 45 degrees, from the upper inner to the lower outer side. This view shows the most breast tissue, including the part toward the axilla.',
        steps=[['Positioning', 'The pectoral muscle should reach down to about the level of the nipple. The inframammary fold should be included.', ['pectoral', 'nipple', 'imf', 'abdomen']],
               ['Skin and nipple', 'Follow the skin from the axilla to the inframammary fold.', ['skin', 'nipple', 'areola']],
               ['Density', 'Judge how much glandular tissue there is, and whether it could hide a mass.', ['gland']],
               ['Fat zones', 'Look in front of the glandular tissue and in the fat before the muscle.', ['fat_front', 'fat_back']],
               ['Ligaments', 'Look for bands that are pulled straight or run to one point.', ['cooper1', 'cooper2', 'cooper4']],
               ['Axilla', 'Check the size, shape and fatty center of the nodes.', ['node1', 'node2', 'node3', 'node4', 'hilum']],
               ['Calcifications', 'Zoom in and look at the shape and the distribution.', ['calc', 'artery', 'skin_calc']]])}
