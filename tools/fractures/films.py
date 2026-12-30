"""Which films of FracAtlas the fracture cases use, and how each is cut out.

name: (image number, [left, top, right, bottom] in pixels of the original, options)
mirror: the film shows the other side and is flipped, so that it can be compared
clear:  boxes (pixels of the original) of printed logos and words that lie in the air beside the limb; they are filled from their surroundings
gain:   brightness factor for an underexposed film
"""
CASES = {
    'dr-a': (2311, [820, 678, 1680, 1560], {}),
    'dr-b': (2312, [840, 560, 1560, 1560], {}),
    'sm-a': (2313, [960, 876, 1720, 1720], {}),
    'sm-b': (2314, [560, 860, 1110, 1800], {}),
    'ph-a': (2306, [760, 700, 1820, 1900], {}),
    'ph-b': (2303, [700, 520, 2000, 1600], {}),
    'sc-a': (2359, [1020, 1172, 1800, 2080], {}),
    'sc-b': (2360, [560, 880, 1440, 1900], {}),
    'fo-a': (2318, [860, 860, 1860, 2000], {'clear': [[1364, 700, 1550, 984], [1430, 1002, 1494, 1090], [1346, 1080, 1610, 1146]]}),
    'fo-b': (2319, [1160, 800, 1640, 1860], {'gain': 1.9}),
    'fe-a': (2338, [380, 640, 1400, 1690], {}),
    'fe-b': (2339, [480, 420, 1580, 1560], {}),
    'tb-a': (2320, [1020, 1300, 1515, 2560], {}),
    'tb-b': (2321, [680, 1240, 1300, 2500], {}),
    'an-a': (2347, [560, 818, 1140, 1900], {}),
    'an-b': (2348, [480, 760, 1560, 1880], {}),
}
NORMALS = {
    'n-wrist-a': (122, [900, 680, 1660, 1420], {}),
    'n-wrist-b': (158, [1230, 461, 1870, 1380], {'mirror': True}),
    'n-shoulder': (65, [1300, 640, 2250, 1840], {}),
    'n-elbow-a': (80, [640, 820, 1380, 1800], {}),
    'n-elbow-b': (81, [560, 760, 1560, 1800], {}),
    'n-forearm-a': (15, [980, 1060, 1600, 2180], {'mirror': True}),
    'n-forearm-b': (16, [760, 1260, 1300, 2300], {'mirror': True}),
    'n-hip': (124, [1290, 1180, 2100, 2300], {'mirror': True}),
    'n-tibia-a': (63, [850, 800, 1400, 2060], {}),
    'n-tibia-b': (64, [700, 800, 1400, 2060], {}),
    'n-ankle-a': (28, [680, 1200, 1300, 2300], {}),
    'n-ankle-b': (94, [640, 1250, 1760, 2600], {}),
}
