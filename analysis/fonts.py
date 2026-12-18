"""Prepare local OpenType faces with quadratic outlines for vector PDF export."""

import hashlib
from pathlib import Path

from fontTools.ttLib import TTFont, newTable
from fontTools.pens.cu2quPen import Cu2QuPen
from fontTools.pens.ttGlyphPen import TTGlyphPen

FACES = (
    "MyriadPro-Regular.otf",
    "MyriadPro-It.otf",
    "MyriadPro-Bold.otf",
    "MyriadPro-BoldIt.otf",
)
MAX_ERR = 1.0  # font units (1000 per em)


def _to_quadratic(glyphset, max_err=MAX_ERR):
    out = {}
    for name in glyphset.keys():
        tt = TTGlyphPen(glyphset)
        glyphset[name].draw(Cu2QuPen(tt, max_err, reverse_direction=True))
        out[name] = tt.glyph()
    return out


def otf_to_ttf(src, dst):
    f = TTFont(str(src), recalcTimestamp=False)
    assert f.sfntVersion == "OTTO" and "CFF " in f, f"{src} is not a CFF OpenType font"
    order = f.getGlyphOrder()
    f["loca"] = newTable("loca")
    f["glyf"] = glyf = newTable("glyf")
    glyf.glyphOrder = order
    glyf.glyphs = _to_quadratic(f.getGlyphSet())
    del f["CFF "]
    for t in ("VORG",):
        if t in f:
            del f[t]
    glyf.compile(f)
    hmtx = f["hmtx"]  # left side bearing = xMin of the new outline
    for name, g in glyf.glyphs.items():
        adv, _ = hmtx.metrics[name]
        hmtx.metrics[name] = (adv, getattr(g, "xMin", 0) if g.numberOfContours else 0)
    f["maxp"] = maxp = newTable("maxp")
    maxp.tableVersion = 0x00010000
    for k in (
        "maxZones",
        "maxTwilightPoints",
        "maxStorage",
        "maxFunctionDefs",
        "maxInstructionDefs",
        "maxStackElements",
        "maxSizeOfInstructions",
        "maxComponentElements",
    ):
        setattr(maxp, k, 1 if k == "maxZones" else 0)
    maxp.compile(f)
    post = f["post"]
    post.formatType, post.extraNames, post.mapping, post.glyphOrder = 2.0, [], {}, order
    f.sfntVersion = "\000\001\000\000"
    f.save(str(dst))
    return dst


def truetype_faces(font_dir, cache_dir, faces=FACES):
    """Build temporary TrueType faces from local fonts."""
    cache = Path(cache_dir)
    cache.mkdir(parents=True, exist_ok=True)
    out = {}
    for face in faces:
        src = Path(font_dir) / face
        tag = hashlib.sha256(src.read_bytes()).hexdigest()[:12]
        dst = cache / f"{src.stem}.{tag}.ttf"
        if not dst.exists():
            tmp = dst.with_suffix(".tmp")
            otf_to_ttf(src, tmp)
            tmp.replace(dst)
        out[face] = dst
    return out
