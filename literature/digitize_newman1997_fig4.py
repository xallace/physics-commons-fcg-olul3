#!/usr/bin/env python3
"""Digitise Fig. 4 of Newman (1997) from the vector paths of the NTRS PDF.

Source: J. C. Newman, Jr., "Prediction of Crack Growth under Variable-Amplitude Loading in
Thin-Sheet 2024-T3 Aluminum Alloys", Engineering Against Fatigue, University of Sheffield,
March 1997. NASA NTRS 20040110410 (U.S. Government work):
https://ntrs.nasa.gov/api/citations/20040110410/downloads/20040110410.pdf

Fig. 4 (PDF page 7) shows the Dawicke repeated-spike-overload lives (S_UL = S_min) and two
FASTRAN-II curves: solid = constraint-loss option (alpha = 2 to 1), dashed = constant alpha = 2.
The figure is stored as vector paths, so no image digitising is involved: the curve vertices and
symbol centres are read from the PDF drawing commands and mapped to data coordinates with the
axis ticks drawn in the same figure.

Requires PyMuPDF (`pip install pymupdf`); the output JSON is committed, so the comparison script
`compare_published.py` needs only the standard library.

Usage: python digitize_newman1997_fig4.py <20040110410.pdf> [out.json]
"""
import hashlib
import json
import os
import sys

import pymupdf

PDF_SHA256 = "24416d73ab0d80bfbe8521ebc5712c7a3fc1a2d5df9025881c3d0d71b2f43d0a"
PAGE = 6  # 0-based index of PDF page 7

# Axis calibration from the tick marks of Fig. 4 (PDF points):
#   x: major ticks at 165.72 (1.0), 215.76 (1.5), 265.80 (2.0), 315.72 (2.5), 365.76 (3.0), 415.80 (3.5)
#   y: decade ticks at 491.28 (1e3), 443.16 (1e4), 395.16 (1e5), 347.04 (1e6), 299.04 (1e7)
X0, XS = 165.72, (415.80 - 165.72) / 2.5
Y0, YS = 491.28, (491.28 - 299.04) / 4.0


def to_ratio(x):
    return 1.0 + (x - X0) / XS


def to_log10n(y):
    return 3.0 + (Y0 - y) / YS


def main():
    pdf = sys.argv[1]
    out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(__file__), "newman1997_fig4_fastran2.json")
    with open(pdf, "rb") as fp:
        sha = hashlib.sha256(fp.read()).hexdigest()
    if sha != PDF_SHA256:
        raise SystemExit(f"unexpected PDF (sha256 {sha})")
    page = pymupdf.open(pdf)[PAGE]
    drawings = page.get_drawings()

    # tick check: the calibration constants must match the drawn ticks
    xt = sorted(round(g["rect"].x0, 2) for g in drawings
                if len(g["items"]) == 1 and g["items"][0][0] == "l" and g["rect"].width < 0.01
                and 485.0 < g["rect"].y0 < 486.0)
    yt = sorted(round(g["rect"].y0, 2) for g in drawings
                if len(g["items"]) == 1 and g["items"][0][0] == "l" and g["rect"].height < 0.01
                and abs(g["rect"].x0 - 165.84) < 0.01 and abs(g["rect"].x1 - 171.24) < 0.01)
    assert xt == [215.76, 265.8, 315.72, 365.76, 415.8], xt
    assert yt == [299.04, 347.04, 395.16, 443.16], yt

    symbols, solid, dashed = [], [], []
    for i, g in enumerate(drawings):
        r = g["rect"]
        kinds = "".join(it[0] for it in g["items"])
        inside = 299.0 <= r.y0 and r.y1 <= 491.3 and 160.0 <= r.x0 and r.x1 <= 445.0
        # drawing 724 is the legend's "Test" symbol, not a data point
        if "c" in kinds and g.get("fill") == (1.0, 1.0, 1.0) and r.width < 8 and inside and i != 724:
            symbols.append({"ratio": to_ratio((r.x0 + r.x1) / 2), "log10_N": to_log10n((r.y0 + r.y1) / 2)})
        elif kinds == "l":
            a, b = g["items"][0][1], g["items"][0][2]
            seg = [[to_ratio(a.x), to_log10n(a.y)], [to_ratio(b.x), to_log10n(b.y)]]
            # drawing-order ranges of the two curves in this PDF (checked against the legend:
            # solid legend line at log10 N = 4.03, dashed legend segments at 3.76)
            if 116 <= i <= 415 or i == 50:
                solid.extend(seg)
            elif 423 <= i <= 715:
                dashed.extend(seg)

    def clean(pts):
        return [list(p) for p in sorted({(round(x, 5), round(y, 5)) for x, y in pts})]

    res = {
        "source": "Newman (1997), Engineering Against Fatigue, Sheffield; NASA NTRS 20040110410, Fig. 4",
        "pdf_url": "https://ntrs.nasa.gov/api/citations/20040110410/downloads/20040110410.pdf",
        "pdf_sha256": PDF_SHA256,
        "method": "vector paths of PDF page 7 read with PyMuPDF get_drawings(); axes calibrated on the drawn ticks",
        "axis_calibration": {"x_pt_at_ratio_1": X0, "x_pt_per_unit_ratio": XS,
                             "y_pt_at_1e3": Y0, "y_pt_per_decade": YS},
        "curves": {
            "fastran2_constraint_loss_alpha_2_to_1": clean(solid),
            "fastran2_constant_alpha_2": clean(dashed),
        },
        "test_symbols": sorted(symbols, key=lambda s: (round(s["ratio"], 2), s["log10_N"])),
    }
    with open(out, "w", encoding="utf-8", newline="\n") as fp:
        json.dump(res, fp, indent=1)
        fp.write("\n")
    print(f"wrote {out}: {len(res['curves']['fastran2_constraint_loss_alpha_2_to_1'])} solid, "
          f"{len(res['curves']['fastran2_constant_alpha_2'])} dashed vertices, {len(symbols)} symbols")


if __name__ == "__main__":
    main()
