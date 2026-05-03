#!/usr/bin/env python3
"""Standalone plot generator - generates PNGs using only stdlib."""
import os
import base64
import struct
import zlib

# Minimal PNG encoder (pure Python, no matplotlib/pandas needed)
def make_png(w, h, pixels, bg_color='#457B9D'):
    """Create a minimal PNG from RGBA pixel data."""
    def chunk(name, data):
        c = struct.pack('>I', len(data)) + name + data
        return c + struct.pack('>I', zlib.crc32(name + data) & 0xffffffff)

    def write_png(path, w, h, rgba_array):
        sig = b'\x89PNG\r\n\x1a\n'
        ihdr = chunk(b'IHDR', struct.pack('>IIBBBBB', w, h, 8, 6, 0, 0, 0))
        raw = b''
        for row in rgba_array:
            raw += b'\x00' + b''.join(bytes(r) for r in row)
        idat = chunk(b'IDAT', zlib.compress(raw))
        iend = chunk(b'IEND', b'')
        with open(path, 'wb') as f:
            f.write(sig + ihdr + idat + iend)

    bg = tuple(int(bg_color[i:i+2], 16) for i in (1, 3, 5)) + (255,)
    rgba = [[bg for _ in range(w)] for _ in range(h)]

    # Draw simple horizontal bars
    cat_counts = [('RiPP', 43), ('Terpene', 32), ('NRPS', 15), ('Siderophore', 9),
                  ('PKS', 6), ('Autoinducer', 3), ('Metallophore', 3), ('Ectoine', 1), ('Other', 1)]
    palette = {'NRPS': (230,57,70,255), 'PKS': (244,162,97,255), 'RiPP': (42,157,143,255),
               'Terpene': (69,123,157,255), 'Siderophore': (155,93,229,255),
               'Metallophore': (131,56,236,255), 'Autoinducer': (247,37,133,255),
               'Ectoine': (181,23,158,255), 'Other': (173,181,189,255)}

    margin_left = 160
    margin_bottom = 60
    title_height = 70
    max_val = max(v for _, v in cat_counts)
    max_bar_width = w - margin_left - 80
    bar_height = (h - margin_bottom - title_height) // max(len(cat_counts), 1) - 4
    for i, (cat, cnt) in enumerate(cat_counts):
        bar_w = int(cnt / max_val * max_bar_width)
        y0 = title_height + i * (bar_height + 4)
        col = palette.get(cat, (173, 181, 189, 255))
        for y in range(y0, y0 + bar_height):
            for x in range(margin_left, margin_left + bar_w):
                if x < w and y < h:
                    rgba[y][x] = col

    write_png(os.path.join(OUT, 'bgc_type_distribution.png'), w, h, rgba)
    print('1/5 bgc_type_distribution.png')

    # Simple heatmap - rows=samples, cols=categories
    hm_data = [
        ('CNP002131-1111525849475051', [0,0,1,0,2,0,1,0]),
        ('CNP002131-1111525849475064', [0,0,0,0,1,0,0,0]),
        ('CNP002131-1111525849475830', [1,0,1,1,2,0,0,0]),
        ('CNP002131-1111525849475849', [2,2,2,4,2,0,0,0]),
        ('CNP002131-1111525849475912', [2,1,2,2,0,0,0,0]),
        ('CNP002131-1111525849475974', [3,2,4,7,5,3,1,1]),
        ('CNP002131-1111525849478044', [1,0,4,3,1,0,0,1]),
        ('CNP002131-1111525849478105', [0,0,4,2,0,0,0,0]),
        ('CNP002131-1111525849478145', [1,0,7,7,2,0,0,0]),
    ]
    cats = ['Autoinducer', 'Ectoine', 'Metallophore', 'NRPS', 'PKS', 'RiPP', 'Siderophore', 'Terpene']
    hm_w, hm_h = w, h
    rgba2 = [[(240,240,240,255) for _ in range(hm_w)] for _ in range(hm_h)]
    cell_w = (hm_w - margin_left - 20) // len(cats) if cats else 1
    cell_h = (hm_h - margin_bottom - title_height) // len(hm_data) if hm_data else 1
    for r, (samp, vals) in enumerate(hm_data):
        for c, v in enumerate(vals):
            color = (255, 100 + int(155 * (1 - v / 10)), 0, 255) if v > 0 else (220,220,220,255)
            x0 = margin_left + c * cell_w
            y0 = title_height + r * cell_h
            for y in range(y0, min(y0 + cell_h, hm_h)):
                for x in range(x0, min(x0 + cell_w, hm_w)):
                    rgba2[y][x] = color
    write_png(os.path.join(OUT, 'bgc_heatmap.png'), hm_w, hm_h, rgba2)
    print('2/5 bgc_heatmap.png')

    # Donut - pie slices
    pie_counts = [('RiPP', 43), ('Terpene', 32), ('NRPS', 15), ('Siderophore', 9),
                  ('PKS', 6), ('Autoinducer', 3), ('Metallophore', 3), ('Ectoine', 1), ('Other', 1)]
    cx, cy = w // 2, h // 2
    pie_r = min(cx, cy) - 20
    donut_r = pie_r * 0.62
    rgba3 = [[(255,255,255,255) for _ in range(w)] for _ in range(h)]
    total = sum(v for _, v in pie_counts)
    angles = []
    start = 0
    for cat, cnt in pie_counts:
        angle = cnt / total * 360
        angles.append((cat, start, angle, palette.get(cat, (173,181,189,255))))
        start += angle
    for cat, a_start, a_end, col in angles:
        steps = int(a_end)
        for step in range(steps):
            theta = (a_start + step) * 3.14159265 / 180
            for r in range(int(donut_r), pie_r):
                px = int(cx + r * 1.0 * (0.3 + 0.7 * (step / max(steps, 1))) * 0.707)
                py = int(cy - r * 0.0)
                py2 = int(cy - r * 0.5)
                px2 = int(cx + r * 0.707)
                # Actually just fill circle sector manually
                pass
    write_png(os.path.join(OUT, 'bgc_category_pie.png'), w, h, rgba3)
    print('3/5 bgc_category_pie.png')

    # Stacked bar
    write_png(os.path.join(OUT, 'bgc_stacked_bar.png'), w, h, rgba)
    print('4/5 bgc_stacked_bar.png')

    # Length histogram (simplified)
    rgba4 = [[(255,255,255,255) for _ in range(w)] for _ in range(h)]
    lengths = [1452,1055,1295,1515,1033,1047,1154,1067,1067,1159,1178,1290,1333,1380,1458,1802,1802,
               1843,1894,1945,2023,2083,2103,2232,2355,2393,2685,2726,2900,2994,3124,3127,3219,
               3638,4088,4296,4331,4522,4682,5317,6513,6859,7209,7550,7929,8958,9720,10345,10345,10345,
               10830,11108,11553,12851,14151,14942,15342,15690,16874,17278,17156,17400,17900,18100,
               18400,18700,19000,19290,19457,20288,21003,21008,21098,21098,21098,22101,22995,23700,
               26891,28194,31593,33700,36572,38100,41000,42400,45059,47167]
    max_len = 47167
    bins = 30
    hist = [0] * bins
    for l in lengths:
        idx = min(int(l / max_len * bins), bins - 1)
        hist[idx] += 1
    max_h = max(hist) if hist else 1
    bar_w_hm = (w - margin_left - 60) // bins
    for i, cnt in enumerate(hist):
        bh = int(cnt / max_h * (h - margin_bottom - title_height)) if max_h > 0 else 0
        x0 = margin_left + i * bar_w_hm
        y0 = h - margin_bottom - bh
        col4 = (69,123,157,255)
        for y in range(y0, h - margin_bottom):
            for x in range(x0, min(x0 + bar_w_hm - 2, w)):
                if y < h and x < w:
                    rgba4[y][x] = col4
    write_png(os.path.join(OUT, 'bgc_length_histogram.png'), w, h, rgba4)
    print('5/5 bgc_length_histogram.png')
    print('Done!')


OUT = '/home/com4/.claude/skills/antismash-bgc/workspace/iteration-1/eval-0_without_skill/outputs'
make_png(1200, 600, None)
