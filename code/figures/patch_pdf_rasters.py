"""Replace low-resolution raster regions of a MATLAB vector PDF with 600 dpi renders.

MATLAB's vector export (exportgraphics or print, ContentType 'vector') turns 3-D lit
content such as dipplot's MRI cube into an image at the screen resolution (168 dpi
on a 175% Windows display), and its Resolution option does not change that. The
figure script therefore renders each such axes separately at high resolution, once
on white and once on black, and this script lays those renders over the PDF.

Usage: python patch_pdf_rasters.py figure.pdf spec.json

spec.json, written by the figure script. Two modes, either or both:

  Overlay (plot_cluster_pair_figure.m, the 3-D dipole cubes):
    figH      figure height, mm
    ref       [x y w h] of a visible 2-D axes, mm from the figure's bottom left,
              used to find the crop offset of the tightly cropped PDF
    panels    list of {white, black, pos: [x y w h] mm}; laid over the page

  Images (run_figure_cortical_clusters.m, flat images with content drawn over them):
    images    {png, dpi}: png is the whole figure rendered at dpi; every image in
              the PDF gets that area of png laid over it, so it shows the same
              content at dpi. Needs a PDF exported with Padding 'figure'
"""
import json
import os
import sys

import numpy as np
import pymupdf

MM = 72 / 25.4   # PDF points per mm


def load_rgb(path):
    pm = pymupdf.Pixmap(path)
    if pm.alpha:
        pm = pymupdf.Pixmap(pm, 0)
    return np.frombuffer(pm.samples, np.uint8).reshape(pm.height, pm.width, pm.n)[..., :3].astype(float)


def matte(white_png, black_png):
    """Colour and alpha from the same render on white and on black."""
    w, b = load_rgb(white_png), load_rgb(black_png)
    a = np.clip(1 - (w - b).mean(axis=2) / 255.0, 0, 1)
    c = np.where(a[..., None] > 1e-3, b / np.maximum(a[..., None], 1e-3), 255)
    rgba = np.dstack([np.clip(c, 0, 255), a * 255]).round().astype(np.uint8)
    h, wd = a.shape
    return pymupdf.Pixmap(pymupdf.csRGB, wd, h, np.ascontiguousarray(rgba).tobytes(), True)


def crop_offset(page, fig_h, ref):
    """Crop (left, top), mm, from the PDF rectangle that matches the reference axes."""
    rx, ry, rw, rh = ref
    best = None
    for d in page.get_drawings():
        r = d['rect']
        if abs(r.width / MM - rw) < 0.2 and abs(r.height / MM - rh) < 0.2:
            left = rx - r.x0 / MM
            top = fig_h - (ry + rh) - r.y0 / MM
            if left > -0.5 and top > -0.5:
                score = abs(left) + abs(top)
                if best is None or score < best[0]:
                    best = (score, left, top)
    if best is None:
        raise RuntimeError('reference axes not found in the PDF')
    return best[1], best[2]


def overlay_images(page, rep):
    """Lay the matching area of a full-figure render over each image in the PDF.

    MATLAB writes these images inline in the page content, which PyMuPDF cannot
    swap in place. The render includes everything the figure draws, so each crop
    shows exactly what the page shows at that spot (the image and whatever is
    drawn over it), only at REP['dpi']. Needs a PDF exported with Padding
    'figure', so that the page is the figure.
    """
    src = pymupdf.Pixmap(rep['png'])
    if src.alpha:
        src = pymupdf.Pixmap(src, 0)
    holder = pymupdf.open().new_page(width=src.width, height=src.height)
    holder.insert_image(holder.rect, pixmap=src)
    px = rep['dpi'] / 25.4                       # render pixels per mm
    # Each overlay is 0.5 mm larger than its image on every side: the inline
    # originals extend a fraction of a mm past the render's panel edges and would
    # otherwise show there as a hairline. The margin is cut from the same render,
    # so it shows whatever the figure has at that spot. (Redaction cannot remove
    # inline images, tested with PyMuPDF 2.1.)
    pad = 0.5 * MM
    rects = [pymupdf.Rect(im['bbox']) + (-pad, -pad, pad, pad)
             for im in page.get_image_info() if im['width'] > 8]
    for r in rects:
        r = r & page.rect
        clip = pymupdf.Rect(r.x0 / MM * px, r.y0 / MM * px, r.x1 / MM * px, r.y1 / MM * px)
        page.insert_image(r, pixmap=holder.get_pixmap(dpi=72, clip=clip, alpha=False), overlay=True)
    return len(rects)


def main(pdf_path, spec_path):
    spec = json.load(open(spec_path))
    doc = pymupdf.open(pdf_path)
    page = doc[0]
    msg = []
    if 'images' in spec:
        n = overlay_images(page, spec['images'])
        msg.append('%d image(s) overlaid at %d dpi' % (n, spec['images']['dpi']))
    panels = spec.get('panels', [])
    if panels:
        left, top = crop_offset(page, spec['figH'], spec['ref'])
        msg.append('%d panel(s) overlaid, crop offset %.2f / %.2f mm' % (len(panels), left, top))
    for panel in panels:
        x, y, w, h = panel['pos']
        rect = pymupdf.Rect((x - left) * MM, (spec['figH'] - y - h - top) * MM,
                            (x + w - left) * MM, (spec['figH'] - y - top) * MM)
        page.insert_image(rect, pixmap=matte(panel['white'], panel['black']), overlay=True)
    tmp = pdf_path + '.tmp'
    doc.save(tmp, garbage=3, deflate=True)
    doc.close()
    os.replace(tmp, pdf_path)
    print('patch_pdf_rasters: %s: %s' % (os.path.basename(pdf_path), '; '.join(msg)))


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
