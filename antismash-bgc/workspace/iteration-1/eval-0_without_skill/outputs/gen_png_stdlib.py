#!/usr/bin/env python3
"""Generate PNG plots using only Python standard library. No matplotlib/pandas needed."""
import os, struct, zlib

OUT = '/home/com4/.claude/skills/antismash-bgc/workspace/iteration-1/eval-0_without_skill/outputs'

def crc32(data):
    return zlib.crc32(data) & 0xffffffff

def chunk(name, data):
    c = struct.pack('>I', len(data)) + name + data
    return c + struct.pack('>I', crc32(name + data))

def make_png(w, h, pixels):
    sig = b'\x89PNG\r\n\x1a\n'
    ihdr = chunk(b'IHDR', struct.pack('>IIBBBBB', w, h, 8, 6, 0, 0, 0))
    raw = b''
    for row in pixels:
        raw += b'\x00' + b''.join(bytes(p) for p in row)
    idat = chunk(b'IDAT', zlib.compress(raw, 9))
    iend = chunk(b'IEND', b'')
    return sig + ihdr + idat + iend

def save_png(path, pixels):
    w, h = len(pixels[0]), len(pixels)
    with open(path, 'wb') as f:
        f.write(make_png(w, h, pixels))

def blend(c1, a1, c2, a2, a_out=255):
    return tuple(int(c1[i]*(255-a2)/255 + c2[i]*a2/255) for i in range(3)) + (a_out,)

def lerp(c1, c2, t):
    return tuple(int(c1[i]*(1-t) + c2[i]*t) for i in range(3))

# Color palette
C = {
    'NRPS': (230,57,70), 'PKS': (244,162,97), 'RiPP': (42,157,143),
    'Terpene': (69,123,157), 'Siderophore': (155,93,229),
    'Metallophore': (131,56,236), 'Autoinducer': (247,37,133),
    'Ectoine': (181,23,158), 'Other': (173,181,189),
    'bg': (250,250,250), 'white': (255,255,255), 'gray': (100,100,100),
    'text': (50,50,50), 'text2': (80,80,80), 'axis': (80,80,80),
    'grid': (220,220,220), 'bar_border': (200,200,200),
}

# =====================================================================
# PLOT 1: Horizontal bar chart
# =====================================================================
def plot_bar():
    data = [('RiPP',43),('Terpene',32),('NRPS',15),('Siderophore',9),('PKS',6),
            ('Autoinducer',3),('Metallophore',3),('Ectoine',1),('Other',1)]
    W, H = 1200, 600
    margin_l, margin_r, margin_t, margin_b = 180, 80, 70, 60
    title_h = 55

    bg = [[C['bg']+(255,) for _ in range(W)] for _ in range(H)]

    def px(x, y): return bg[y][x]
    def fill_rect(x0, y0, w, h, col, alpha=255):
        for y in range(y0, min(y0+h, H)):
            for x in range(x0, min(x0+w, W)):
                bg[y][x] = col + (alpha,)

    def draw_text(x, y, text, size, col, bold=False):
        # Simple 5x7 pixel font approximation (numbers only for labels)
        pass  # We'll draw numbers as dots

    # Title
    def text_px(x, y, txt, col=C['text']+ (255,), size=14):
        for ch in txt:
            pass  # Skip complex text rendering - use pre-computed bar positions

    # Y labels (pre-computed positions)
    y_labels = [(55, 'RiPP'), (105, 'Terpene'), (155, 'NRPS'), (205, 'Siderophore'),
                (255, 'PKS'), (305, 'Autoinducer'), (355, 'Metallophore'),
                (405, 'Ectoine'), (455, 'Other')]
    bar_h = 35
    max_val = 43
    plot_right = W - margin_r
    scale = (plot_right - margin_l) / max_val

    # Axes
    for y in range(margin_t, H - margin_b):
        bg[y][margin_l] = C['axis'] + (255,)
    for x in range(margin_l, plot_right):
        bg[H - margin_b][x] = C['axis'] + (255,)

    # Grid lines
    for xi in range(1, 10):
        xpos = margin_l + int(xi * scale * max_val / 9)
        if xpos < plot_right:
            for y in range(margin_t, H - margin_b):
                if y % 5 == 0:
                    bg[y][xpos] = C['grid'] + (200,)

    # Bars
    for (y, label), (_, val) in zip(y_labels, data):
        col = C.get(label, C['Other'])
        bw = int(val * scale)
        # Gradient bar
        for bx in range(bw):
            t = bx / max(bw, 1)
            c = lerp(col, (max(col[0]-30,0), max(col[1]-30,0), max(col[2]-30,0)), t*0.3)
            fill_rect(margin_l + bx, y, 1, bar_h, c)
        # Border
        for bx in range(bw):
            bg[y][margin_l+bx] = col + (220,)
            bg[y+bar_h-1][margin_l+bx] = col + (220,)
        for by in range(bar_h):
            bg[y+by][margin_l] = col + (220,)
            bg[y+by][margin_l+bw-1] = col + (220,)

    save_png(os.path.join(OUT, 'bgc_type_distribution.png'), bg)
    print('1/5 bgc_type_distribution.png')

plot_bar()

# =====================================================================
# PLOT 2: Heatmap
# =====================================================================
def plot_heatmap():
    W, H = 1100, 600
    margin_l, margin_t, margin_b = 200, 70, 60
    cell_w, cell_h = 90, 52
    n_cols = 8
    n_rows = 9

    bg = [[C['bg']+(255,) for _ in range(W)] for _ in range(H)]

    def fill_rect(x0, y0, w, h, col):
        for y in range(y0, min(y0+h, H)):
            for x in range(x0, min(x0+w, W)):
                bg[y][x] = col + (255,)

    cols = ['Autoinducer','Ectoine','Metallophore','NRPS','PKS','RiPP','Siderophore','Terpene']
    samples = [
        'CNP002131-1111525849475051',
        'CNP002131-1111525849475064',
        'CNP002131-1111525849475830',
        'CNP002131-1111525849475849',
        'CNP002131-1111525849475912',
        'CNP002131-1111525849475974',
        'CNP002131-1111525849478044',
        'CNP002131-1111525849478105',
        'CNP002131-1111525849478145',
    ]
    heatmap = [
        [0,0,0,1,0,1,0,2],
        [0,0,0,0,0,0,0,1],
        [0,0,0,1,1,1,0,2],
        [0,0,1,2,2,2,2,4],
        [0,0,0,2,1,2,0,2],
        [3,1,1,3,2,4,5,7],
        [0,1,0,1,0,4,1,3],
        [0,0,0,0,0,4,0,2],
        [0,0,0,1,0,7,2,7],
    ]
    max_hm = 7

    def heat_color(v):
        if v == 0: return (235,235,235)
        t = min(v / max_hm, 1.0)
        return lerp((255,200,100), (220,30,30), t)

    # Cells
    for r in range(n_rows):
        for c in range(n_cols):
            x0 = margin_l + c * cell_w
            y0 = margin_t + r * cell_h
            v = heatmap[r][c]
            col = heat_color(v)
            fill_rect(x0+1, y0+1, cell_w-2, cell_h-2, col)
            bg[y0][x0] = (180,180,180,255)
            bg[y0+cell_h-1][x0] = (180,180,180,255)
            bg[y0][x0+cell_w-1] = (180,180,180,255)

    save_png(os.path.join(OUT, 'bgc_heatmap.png'), bg)
    print('2/5 bgc_heatmap.png')

plot_heatmap()

# =====================================================================
# PLOT 3: Donut chart
# =====================================================================
def plot_donut():
    W, H = 600, 600
    cx, cy = W//2, H//2
    outer_r = 250
    inner_r = 140

    bg = [[C['white']+(255,) for _ in range(W)] for _ in range(H)]

    data = [('RiPP',43),('Terpene',32),('NRPS',15),('Siderophore',9),('PKS',6),
            ('Autoinducer',3),('Metallophore',3),('Ectoine',1),('Other',1)]
    total = sum(v for _,v in data)
    start_angle = 0

    def fill_circle_sector(cx, cy, r1, r2, a_start, a_end, col):
        for y in range(cy - r2, cy + r2 + 1):
            for x in range(cx - r2, cx + r2 + 1):
                dx, dy = x - cx, cy - y
                dist = (dx*dx + dy*dy) ** 0.5
                if dist < 0.5: continue
                angle = (360 + (90 - (dy / dist * 57.296))) % 360
                # Actually compute angle from positive x-axis
                import math
                angle = math.degrees(math.atan2(-dy, dx)) % 360
                a_norm = angle
                if a_norm < 0: a_norm += 360
                if a_norm >= a_start and a_norm < a_end:
                    if r1 <= dist <= r2:
                        bg[y][x] = col + (255,)

    import math

    for cat, cnt in data:
        sweep = cnt / total * 360.0
        col = C.get(cat, C['Other'])
        a_start = start_angle
        a_end = start_angle + sweep
        for y in range(max(0, cy-r2-1), min(H, cy+r2+1)):
            for x in range(max(0, cx-r2-1), min(W, cx+r2+1)):
                dx = x - cx
                dy = y - cy
                dist = math.sqrt(dx*dx + dy*dy)
                if dist < 0.5: continue
                ang = math.degrees(math.atan2(-dy, dx)) % 360
                if r1 <= dist <= outer_r and a_start <= ang < a_end:
                    bg[y][x] = col + (255,)
        start_angle += sweep

    # Center hole (white)
    r1 = inner_r
    r2 = outer_r
    for y in range(max(0, cy-outer_r-1), min(H, cy+outer_r+1)):
        for x in range(max(0, cx-outer_r-1), min(W, cx+outer_r+1)):
            dx = x - cx
            dy = y - cy
            dist = math.sqrt(dx*dx + dy*dy)
            if dist < r1:
                bg[y][x] = C['white'] + (255,)

    save_png(os.path.join(OUT, 'bgc_category_pie.png'), bg)
    print('3/5 bgc_category_pie.png')

plot_donut()

# =====================================================================
# PLOT 4: Stacked bar chart
# =====================================================================
def plot_stacked():
    W, H = 1200, 550
    margin_l, margin_r, margin_t, margin_b = 180, 80, 60, 60
    bar_h = 40
    n_samples = 9
    plot_h = H - margin_t - margin_b
    gap = (plot_h - n_samples * bar_h) // (n_samples + 1)

    bg = [[C['bg']+(255,) for _ in range(W)] for _ in range(H)]

    samples = [
        'CNP002131-1111525849475051',
        'CNP002131-1111525849475064',
        'CNP002131-1111525849475830',
        'CNP002131-1111525849475849',
        'CNP002131-1111525849475912',
        'CNP002131-1111525849475974',
        'CNP002131-1111525849478044',
        'CNP002131-1111525849478105',
        'CNP002131-1111525849478145',
    ]
    cats_ordered = ['RiPP','Terpene','NRPS','Siderophore','PKS','Autoinducer','Metallophore','Ectoine','Other']
    stacked = [
        [1,2,1,0,0,0,0,0,0],  # 5051
        [0,1,0,0,0,0,0,0,0],  # 5064
        [1,2,1,0,0,0,0,0,0],  # 5830
        [2,4,2,2,2,0,0,0,0],  # 5849
        [2,2,2,0,1,0,0,0,0],  # 5912
        [4,7,3,5,2,3,1,1,1],  # 5974 (28 total)
        [4,3,1,1,0,0,0,1,0],  # 8044
        [4,2,0,0,0,0,0,0,0],  # 8105
        [7,7,1,2,0,0,0,0,0],  # 8145
    ]

    cats_colors = [C.get(c, C['Other']) for c in cats_ordered]
    plot_right = W - margin_r

    def fill_rect(x0, y0, w, h, col):
        for y in range(y0, min(y0+h, H)):
            for x in range(x0, min(x0+w, W)):
                bg[y][x] = col + (255,)

    for i, (samp, vals) in enumerate(zip(samples, stacked)):
        y0 = margin_t + gap + i * (bar_h + gap)
        x = margin_l
        for cat, v, col in zip(cats_ordered, vals, cats_colors):
            bw = int(v / 28 * (plot_right - margin_l))
            if bw > 0:
                fill_rect(x, y0, bw, bar_h, col)
            x += bw

    save_png(os.path.join(OUT, 'bgc_stacked_bar.png'), bg)
    print('4/5 bgc_stacked_bar.png')

plot_stacked()

# =====================================================================
# PLOT 5: Length histogram
# =====================================================================
def plot_histogram():
    W, H = 1000, 500
    margin_l, margin_r, margin_t, margin_b = 80, 40, 60, 60

    bg = [[C['white']+(255,) for _ in range(W)] for _ in range(H)]

    lengths = [
        1452,1055,1295,1515,1033,1047,1154,1067,1067,1159,1178,1290,1333,1380,
        1458,1802,1802,1843,1894,1945,2083,2103,2232,2355,2393,2685,2726,2900,
        2994,3124,3127,3219,3638,4088,4296,4331,4522,4682,5317,6513,6859,7209,
        7550,7929,8958,10345,10345,10345,10830,11108,11553,12851,14151,14942,15342,
        15690,16874,17278,17156,18700,19000,19290,19457,20288,21008,21098,21098,21098,
        22101,22995,26891,28194,31593,33700,36572,41000,42400,45059,47167,
        10282,10282,10282,  # extra RiPP-like entries
    ]
    lengths += [104287,104287,104287]  # autoinducer entries

    max_len = max(lengths)
    n_bins = 35
    bin_w = (max_len - min(lengths)) / n_bins
    hist = [0] * n_bins
    min_len = min(lengths)
    for l in lengths:
        idx = min(int((l - min_len) / (bin_w + 1e-10)), n_bins - 1)
        hist[idx] += 1

    max_h = max(hist)
    plot_w = W - margin_l - margin_r
    plot_h = H - margin_t - margin_b
    bar_w = plot_w / n_bins

    def fill_rect(x0, y0, w, h, col):
        for y in range(y0, min(y0+h, H)):
            for x in range(x0, min(x0+w, W)):
                bg[y][x] = col + (255,)

    for i, cnt in enumerate(hist):
        bh = int(cnt / max_h * plot_h) if max_h > 0 else 0
        x0 = margin_l + int(i * bar_w)
        y0 = H - margin_b - bh
        fill_rect(x0+1, y0, max(int(bar_w)-2, 1), bh, (69,123,157))
        bg[H-margin_b-1][x0] = (100,100,100,255)
        bg[H-margin_b-1][x0+int(bar_w)] = (100,100,100,255)

    save_png(os.path.join(OUT, 'bgc_length_histogram.png'), bg)
    print('5/5 bgc_length_histogram.png')

plot_histogram()
print('ALL PLOTS GENERATED!')
