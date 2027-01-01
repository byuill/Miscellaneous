"""Trim the album borders off the Library of Congress scans and tone them for the slides."""
from PIL import Image, ImageOps
C = {'junior_air': ('2002695918_0', (.006, .01, .985, .945)), 'junior_ship': ('2002695920_0', (.006, .01, .99, .965)),
     'aerial_apr30': ('2002699300_0', (.01, .012, .985, .985)), 'barber': ('2002699301_0', (.04, .06, .945, .86)),
     'kenner': ('2002709262_0', (.07, .105, .94, .885)), 'burnside': ('2002709266_0', (.06, .155, .94, .885)),
     'boils': ('2002709268_0', (.065, .075, .935, .865)), 'bordelon': ('2002709269_0', (.05, .085, .945, .895)),
     'may1': ('2002709271_0', (.055, .12, .95, .9)), 'shovels': ('2002709272_0', (.055, .09, .945, .885)),
     'early': ('2002709273_0', (.055, .1, .95, .9)), 'gap_air': ('2002709274_0', (.05, .065, .94, .84)),
     'three': ('2002709275_0', (.045, .165, .93, .91)), 'first': ('2002709277_0', (.045, .09, .945, .885)),
     'people': ('2002709278_0', (.065, .115, .93, .9)), 'torrent': ('2002699302_0', (.03, .03, .955, .97))}
CUT = {'early': .68, 'may1': .72}   # also save these without the handwriting
for n, (f, b) in C.items():
    im = Image.open(f'photos/{f}.tif')
    if im.mode.startswith('I'): im = im.convert('I').point(lambda v: v / 256)
    im = im.convert('L'); w, h = im.size
    im = im.crop((int(b[0] * w), int(b[1] * h), int(b[2] * w), int(b[3] * h)))
    im = ImageOps.autocontrast(im, cutoff=.4); im.thumbnail((2000, 2000)); im = ImageOps.colorize(im, '#0f0d0b', '#fbf7f0')
    im.save(f'img/{n}.jpg', quality=86)
    if n in CUT: im.crop((0, 0, im.width, int(CUT[n] * im.height))).save(f'img/{n}_top.jpg', quality=88)
