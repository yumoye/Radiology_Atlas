"""Names, groups and teaching notes of the GI contrast views, and where each image comes from.

ITEMS[view]: id -> (name, short name, group, key structure, note). VIEWS: what the page says about each view.
SOURCES[view]: file, part that is shown (left, top, right, bottom), source and license.
"""
REGION = dict(
    reviewed=True, name='GI contrast', heading='GI contrast study', page='GI contrast anatomy',
    legend='Solid line: visible edge of the contrast agent, or a visible fold or border. Dashed line: a cut through the contrast agent, where one part passes into the next without an edge. Dot: a region without a border of its own.',
    src='Each view comes from a different person and source.')
GROUPS = [['eso', 'Esophagus', '#86dcae'], ['sto', 'Stomach', '#f2cf66'], ['duo', 'Duodenum', '#ff9d94'], ['bow', 'Small bowel and colon', '#cdb4ff'], ['near', 'Neighboring structures', '#8fd3ea']]


def link(address, text):
    return f'<a href="{address}" target="_blank" rel="noopener">{text}</a>'


CC = 'https://creativecommons.org/licenses/'
SOURCES = {
    'gi-swallow': ('cureus-0012-00000009604-i04.jpg', (170, 0, 612, 1170),
                   f'Image: {link("https://www.ncbi.nlm.nih.gov/pmc/articles/PMC7417034/", "Belly Dancer’s Dyskinesia: A Rare Condition")}, figure 4, Villavicencio Kim J. et al., Cureus 2020, {link(CC + "by/3.0/", "CC BY 3.0")}. The edges were cut off, and outlines were added.'),
    'gi-stomach': ('Maag.jpg', (0, 0, 1024, 1024),
                   f'Image: {link("https://commons.wikimedia.org/wiki/File:Maag.jpg", "Maag.jpg")} by Lucien Monfils, Wikimedia Commons, {link(CC + "by-sa/3.0/", "CC BY-SA 3.0")}. The corners were made black, and outlines were added. This view with its outlines is shared under the same license.'),
    'gi-smallbowel': ('cureus-0017-00000091419-i02.jpg', (0, 0, 750, 915),
                      f'Image: {link("https://www.ncbi.nlm.nih.gov/pmc/articles/PMC12487992/", "A Rare Presentation of Adult Intussusception")}, figure 2, Wahid et al., Cureus 2025, {link(CC + "by/4.0/", "CC BY 4.0")}. The lower edge was cut off, and outlines were added.'),
    'gi-colon': ('Dolichocolon_case_1_8.jpg', (0, 4, 782, 1061),
                 f'Image: {link("https://commons.wikimedia.org/wiki/File:Dolichocolon_case_1_8.jpg", "Dolichocolon case 1 8")} by Jmarchn, Wikimedia Commons, {link(CC + "by-sa/3.0/", "CC BY-SA 3.0")}. The edges were cut off, and outlines were added. This view with its outlines is shared under the same license.'),
    'gi-rectum': ('Dolichocolon_case_1_2.jpg', (0, 2, 690, 966),
                  f'Image: {link("https://commons.wikimedia.org/wiki/File:Dolichocolon_case_1_2.jpg", "Dolichocolon case 1 2")} by Jmarchn, Wikimedia Commons, {link(CC + "by-sa/3.0/", "CC BY-SA 3.0")}. The edges were cut off, and outlines were added. This view with its outlines is shared under the same license.')}

VIEWS = {
    'gi-swallow': dict(
        name='Esophagus', title='Esophagus and stomach, upright', sides=['R', 'L'],
        about='The patient stands and has swallowed barium. Barium sinks to the lowest part of the stomach, and gas rises into the fundus. The source article describes this upper GI series as normal.',
        steps=[
            ['Position', 'A flat line between gas and fluid shows that the patient is upright.', ['gas', 'level']],
            ['Esophagus', 'Follow the column from top to bottom. The edges should be smooth, and the width should change gradually.', ['esophagus', 'aortic_impression', 'distal']],
            ['Junction', 'Find where the esophagus meets the stomach, and compare its height with the diaphragm.', ['distal', 'junction', 'dome_l']],
            ['Stomach', 'Look at the folds, the two curvatures and the lowest part.', ['body', 'folds', 'notch', 'antrum']],
            ['Around it', 'Finish with the heart, the diaphragm and the liver.', ['aortic_arch', 'heart', 'dome_r', 'dome_l', 'liver']]]),
    'gi-stomach': dict(
        name='Stomach', title='Stomach and duodenum, double contrast', sides=['R', 'L'],
        about='Barium coats the wall, and gas widens the lumen. The patient lies on the back, so barium collects in the fundus and gas fills the front of the body and antrum. The source does not say whether the study was normal.',
        steps=[
            ['Barium and gas', 'White areas are pools of barium. In the gray area between them, gas fills the stomach and a thin layer of barium shows the surface.', ['fundus', 'body', 'antrum']],
            ['Surface', 'Follow the folds of the body, then look at the fine pattern of the mucosa.', ['folds', 'areae', 'curvature']],
            ['Outlet', 'Follow the antrum to the narrow outlet and into the duodenum.', ['antrum', 'pylorus', 'bulb']],
            ['Duodenal loop', 'The loop runs down, turns to the left, crosses the spine and rises again.', ['descending', 'flexure', 'horizontal', 'ascending']],
            ['Jejunum', 'Closely set folds give the jejunum a feathery look.', ['jejunum']]]),
    'gi-smallbowel': dict(
        name='Small bowel', title='Small bowel follow-through', sides=['R', 'L'],
        about='The patient drank contrast agent, and this film was taken after 30 minutes. The patient is turned to one side. The study was done after an intussusception and showed that it had resolved.',
        steps=[
            ['How far?', 'Contrast has filled the jejunum and ileum and has already reached the right colon.', ['jejunum', 'ileum', 'ascending', 'flexure']],
            ['Stomach and duodenum', 'Start at the stomach and follow the contrast into the duodenum.', ['stomach', 'duodenum']],
            ['Jejunum', 'The upper left loops have many folds and look feathery.', ['jejunum', 'folds']],
            ['Ileum', 'The pelvic loops have fewer folds and smoother edges.', ['ileum']],
            ['Outside the body', 'Recognize objects that lie on the patient.', ['artifact']]]),
    'gi-colon': dict(
        name='Colon', title='Colon, single contrast enema', sides=['R', 'L'],
        about='Barium was given through the rectum and fills the whole colon. This colon is longer than usual (dolichocolon), an anatomic variant, so its left part and the sigmoid form extra loops.',
        steps=[
            ['Complete?', 'The whole colon must be filled, from the rectum up to the cecum.', ['rectum', 'cecum', 'ileocecal']],
            ['Rectum and sigmoid', 'Start at the rectum and follow the sigmoid. Its loops overlap, so oblique views are needed as well.', ['rectum', 'sigmoid']],
            ['Left side', 'Follow the descending colon up to the left flexure, the highest point.', ['descending', 'flexure_l', 'overlap']],
            ['Transverse colon', 'It hangs down between the two flexures.', ['transverse', 'haustra']],
            ['Right side', 'Finish with the right flexure, the ascending colon and the cecum.', ['flexure_r', 'ascending', 'cecum']]]),
    'gi-rectum': dict(
        name='Rectum', title='Rectum, lateral view', sides=['Back', 'Front'],
        about='Lateral view of the pelvis from the same barium enema as the colon view. The rectum, which other loops hide in a frontal view, is seen free of overlap.',
        steps=[
            ['Orientation', 'The sacrum lies behind the rectum.', ['sacrum', 'rectum']],
            ['Rectum', 'Follow the front and back walls. They should be smooth.', ['rectum', 'fold']],
            ['Into the sigmoid', 'Above the rectum, the bowel turns forward into the sigmoid.', ['rectosigmoid', 'sigmoid']],
            ['Devices', 'Do not take the balloon of the catheter for a filling defect.', ['balloon', 'tube', 'device']]])}

ITEMS = {
    'gi-swallow': {
        'esophagus': ('Thoracic esophagus', 'Esophagus', 'eso', True, 'The barium column has smooth edges. A single image shows one moment of a swallow, so a narrow part can be peristalsis. Watch several swallows before you call it a stricture.'),
        'aortic_impression': ('Impression of the aortic arch', 'Aortic impression', 'eso', True, 'The aortic arch presses on the left side of the esophagus. The left main bronchus can make a second impression just below, and the left atrium touches the esophagus in front, lower down.'),
        'distal': ('Distal esophagus', 'Distal esophagus', 'eso', True, 'The column tapers here as it passes toward the stomach. Barium between the collapsed folds appears as thin lengthwise lines.'),
        'junction': ('Esophagogastric junction', 'EG junction', 'eso', True, 'The point where the esophagus opens into the stomach. It normally lies at or below the opening in the diaphragm. A junction above it suggests a sliding hiatal hernia.'),
        'gas': ('Gas in the gastric fundus', 'Gas in fundus', 'sto', True, 'In an upright patient, gas rises into the fundus, just below the left side of the diaphragm.'),
        'level': ('Gas-fluid level', 'Gas-fluid level', 'sto', False, 'Fluid forms a flat upper surface when the patient stands and the beam is horizontal. In the stomach this is a normal finding.'),
        'body': ('Gastric body', 'Gastric body', 'sto', True, 'The stomach is not distended, so barium lies between the folds and the edge is irregular. The lesser curvature is on the side of the spine, and the greater curvature is on the outer side.'),
        'folds': ('Gastric folds', 'Gastric folds', 'sto', False, 'The folds are dark lines between streaks of barium. They run mostly along the stomach and flatten when it is distended.'),
        'notch': ('Angular notch', 'Angular notch', 'sto', False, 'The bend of the lesser curvature, where the body passes into the antrum. The position here is an estimate, because the stomach is not distended.'),
        'antrum': ('Gastric antrum, lowest part', 'Antrum', 'sto', True, 'Barium collects here because it is the lowest part in an upright patient. The long J shape is common in slim people. The pylorus and duodenum are not filled in this image.'),
        'aortic_arch': ('Aortic arch', 'Aortic arch', 'near', False, 'The left edge of the arch lies at the same height as its impression on the esophagus.'),
        'heart': ('Left heart border', 'Left heart border', 'near', False, 'The lower thoracic esophagus runs behind the heart. A large left atrium can push it backward, which is seen best from the side.'),
        'dome_r': ('Right hemidiaphragm', 'R hemidiaphragm', 'near', False, 'Only the inner part of the dome is inside the image.'),
        'dome_l': ('Left hemidiaphragm', 'L hemidiaphragm', 'near', False, 'It lies directly above the gas in the fundus. The thin band between lung and gas is the diaphragm together with the stomach wall.'),
        'liver': ('Lower edge of the liver', 'Liver edge', 'near', False, 'Fat below the liver makes its lower edge visible.')},
    'gi-stomach': {
        'esophagus': ('Distal esophagus', 'Distal esophagus', 'eso', False, 'The esophagus is almost empty. A little barium remains between the lengthwise folds.'),
        'junction': ('Esophagogastric junction', 'EG junction', 'eso', False, 'The barium line ends here. The junction itself has no clear edge in this image.'),
        'fundus': ('Barium pool in the fundus and upper body', 'Fundus', 'sto', True, 'The fundus lies farthest back, so barium collects there when the patient lies on the back. A dense pool can hide lesions. Turning the patient moves it away.'),
        'body': ('Gastric body, filled with gas', 'Gastric body', 'sto', True, 'Gas lies in front, and a thin barium layer coats the wall. This is the part of the image where small surface lesions can be seen.'),
        'folds': ('Gastric folds', 'Gastric folds', 'sto', True, 'Smooth, almost parallel folds of the body. They become thinner toward the antrum and flatten with distention. Some of the visible folds are outlined.'),
        'areae': ('Areae gastricae', 'Areae gastricae', 'sto', False, 'A fine net pattern of the normal mucosa. It appears when the barium coating is good. The dot marks a part where it can be seen.'),
        'curvature': ('Greater curvature', 'Greater curvature', 'sto', True, 'A thin white line where barium coats the lower wall. The middle part is hidden by a loop of bowel.'),
        'antrum': ('Gastric antrum', 'Antrum', 'sto', True, 'The last part of the stomach. Here it is filled with barium, so only its outline can be judged.'),
        'pylorus': ('Pylorus', 'Pylorus', 'sto', True, 'The short, narrow channel between stomach and duodenum. Its width changes as the muscle contracts.'),
        'bulb': ('Duodenal bulb', 'Duodenal bulb', 'duo', True, 'The first part of the duodenum, just beyond the pylorus. It has smooth walls. Here it passes into the descending part without a clear border.'),
        'descending': ('Bulb and descending duodenum', 'Descending duodenum', 'duo', True, 'The descending part runs down around the head of the pancreas. The bile duct and the pancreatic duct open on its inner side. Small notches in the outline are folds.'),
        'flexure': ('Lower duodenal flexure', 'Lower flexure', 'duo', False, 'The duodenum turns to the left here.'),
        'horizontal': ('Horizontal duodenum', 'Horizontal duodenum', 'duo', True, 'This part crosses the spine between the superior mesenteric artery in front and the aorta behind. The cross folds are clearly visible.'),
        'ascending': ('Ascending duodenum and first jejunal loop', 'Ascending duodenum', 'duo', False, 'The duodenum rises to the duodenojejunal flexure and continues as the jejunum. The loops overlap here, so the flexure cannot be marked reliably.'),
        'jejunum': ('Proximal jejunum', 'Jejunum', 'bow', True, 'Many closely set folds. The folds look feathery when a loop is only partly filled.')},
    'gi-smallbowel': {
        'stomach': ('Stomach, lower and upper wall', 'Stomach', 'sto', True, 'Contrast agent forms a dense pool in the fundus. Gas fills the lower part, so its wall appears as a thin white line. The two lines mark the greater and the lesser curvature.'),
        'duodenum': ('Duodenum', 'Duodenum', 'duo', True, 'Contrast passes from the stomach to the right into the duodenum. Other loops lie over it, so only the position is marked.'),
        'jejunum': ('Jejunal loops', 'Jejunum', 'bow', True, 'The jejunum lies mainly in the upper left abdomen. It has many folds and looks feathery, above all when it is only partly filled.'),
        'folds': ('Circular folds', 'Circular folds', 'bow', False, 'These thin parallel lines run across the whole loop. They are close together in the jejunum and become fewer toward the ileum.'),
        'ileum': ('Ileal loops in the pelvis', 'Ileum', 'bow', True, 'Two loops are outlined. Their edges look smoother than in the jejunum. There is no sharp border between jejunum and ileum. The terminal ileum cannot be told apart from its neighbors here, so it needs a compression view.'),
        'ascending': ('Ascending colon', 'Ascending colon', 'bow', True, 'Contrast and gas lie between the haustra. When contrast reaches the colon, it has passed through the whole small bowel.'),
        'flexure': ('Right colic flexure', 'Right colic flexure', 'bow', False, 'The colon turns here, below the liver.'),
        'descending': ('Gas in the descending colon', 'Descending colon', 'bow', False, 'Contrast has not reached this part. It contains gas and stool.'),
        'artifact': ('Objects outside the body', 'Objects outside', 'near', False, 'A round electrode with its wire, and a metal object near the left hip. Such objects can hide or imitate a finding.')},
    'gi-colon': {
        'cecum': ('Cecum', 'Cecum', 'bow', True, 'The blind lower end of the right colon. The line shows its lowest wall.'),
        'ileocecal': ('Ileocecal region', 'Ileocecal region', 'bow', False, 'The ileum opens into the inner side of the cecum near here. A little barium next to the dot probably lies in the terminal ileum. The valve itself cannot be seen, so the dot is an estimate.'),
        'ascending': ('Ascending colon', 'Ascending colon', 'bow', True, 'The lines mark the outer wall with its haustra and a short part of the inner wall. The transverse colon hides the rest of the inner wall.'),
        'haustra': ('Folds between haustra', 'Haustral folds', 'bow', False, 'Haustra are the bulges between these folds. Two folds are marked in the right colon and two in the transverse colon.'),
        'flexure_r': ('Right colic flexure', 'Right colic flexure', 'bow', True, 'The colon turns here, below the liver. The two limbs overlap in a frontal view and are separated on an oblique view.'),
        'transverse': ('Transverse colon', 'Transverse colon', 'bow', True, 'It hangs between the two flexures. How far it hangs down differs widely between people.'),
        'overlap': ('Overlapping loops at the left flexure', 'Overlapping loops', 'bow', False, 'The end of the transverse colon and the start of the descending colon form extra loops here. Because they overlap, the lines show only the outer edges.'),
        'flexure_l': ('Left colic flexure', 'Left colic flexure', 'bow', True, 'It usually lies higher than the right flexure, below the spleen. Its top is just cut off in this image.'),
        'descending': ('Descending colon', 'Descending colon', 'bow', True, 'It is narrower and has fewer haustra than the right colon. The border with the sigmoid is not visible, so the lines end at an estimated level below the iliac crest.'),
        'sigmoid': ('Sigmoid colon', 'Sigmoid colon', 'bow', True, 'A long sigmoid can rise out of the pelvis, as here. Its loops overlap, so check any finding in another view.'),
        'rectum': ('Rectum', 'Rectum', 'bow', True, 'The last part of the large bowel. The sigmoid joins it behind other loops, so the lateral view shows this junction better.'),
        'balloon': ('Balloon and tube of the catheter', 'Catheter balloon', 'near', False, 'The balloon is filled with air and looks dark. It keeps the barium in the rectum.')},
    'gi-rectum': {
        'rectum': ('Rectum, front and back wall', 'Rectum', 'bow', True, 'The rectum follows the curve of the sacrum. A widened space between the rectum and sacrum can point to inflammation or a mass.'),
        'fold': ('Fold of the rectum', 'Rectal fold', 'bow', False, 'The wall is indented here. This fits one of the transverse folds of the rectum, which vary in number and position.'),
        'rectosigmoid': ('Rectosigmoid junction', 'Rectosigmoid junction', 'bow', True, 'The rectum becomes the sigmoid near the upper sacrum. There is no sharp border on an X-ray.'),
        'sigmoid': ('Sigmoid colon', 'Sigmoid colon', 'bow', True, 'The sigmoid turns forward from the rectum. Two walls of its first loops are marked.'),
        'balloon': ('Balloon of the catheter', 'Catheter balloon', 'near', False, 'The air-filled balloon looks dark and has rounded edges. It can hide the lowest part of the rectum.'),
        'tube': ('Catheter for the enema', 'Catheter', 'near', False, 'Barium runs through this tube into the rectum.'),
        'sacrum': ('Sacrum', 'Sacrum', 'near', True, 'It lies behind the rectum. Its curve helps to judge the space between bone and bowel.'),
        'device': ('Probable intrauterine device', 'Intrauterine device', 'near', False, 'This straight dense object lies in front of the rectum, where the uterus is expected. The source does not mention it.')}}
