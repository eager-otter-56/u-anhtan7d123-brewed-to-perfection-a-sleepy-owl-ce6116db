#!/usr/bin/env python3
"""Sleepy owl barista pouring a crooked-heart latte.

Pure-stdlib procedural illustration, supersampled 2x and downsampled.
Writes entry.png to $MAKEFUN_OUTPUT_DIR if set, else /output.
"""
import math
import os
import struct
import zlib

W = H = 1024
SS = 2
CW, CH = W * SS, H * SS
buf = bytearray(CW * CH * 3)


def C(hexs):
    return tuple(int(hexs[i:i + 2], 16) for i in (1, 3, 5))


_tables = {}


def span(Y, xa, xb, col, a=1.0):
    """Fill one supersampled row span; slice/translate keeps this fast."""
    if Y < 0 or Y >= CH:
        return
    xa = max(0, xa); xb = min(CW, xb)
    if xb <= xa:
        return
    i0 = (Y * CW + xa) * 3
    i1 = (Y * CW + xb) * 3
    if a >= 1.0:
        buf[i0:i1] = bytes(col) * (xb - xa)
    else:
        key = (col, round(a, 3))
        tabs = _tables.get(key)
        if tabs is None:
            ia = 1.0 - a
            tabs = [bytes(int(v * ia + col[k] * a) for v in range(256))
                    for k in range(3)]
            _tables[key] = tabs
        for k in range(3):
            buf[i0 + k:i1:3] = bytes(buf[i0 + k:i1:3]).translate(tabs[k])


def rect(x0, y0, x1, y1, col, a=1.0):
    xa, xb = int(x0 * SS), int(x1 * SS)
    for Y in range(int(y0 * SS), int(y1 * SS)):
        span(Y, xa, xb, col, a)


def ellipse(cx, cy, rx, ry, col, a=1.0, rot=0.0):
    if rot == 0.0:
        for Y in range(int((cy - ry) * SS), int((cy + ry) * SS) + 1):
            yy = (Y / SS - cy) / ry
            if abs(yy) >= 1:
                continue
            dx = rx * math.sqrt(1 - yy * yy)
            span(Y, int((cx - dx) * SS), int((cx + dx) * SS) + 1, col, a)
    else:
        cs, sn = math.cos(rot), math.sin(rot)
        r = max(rx, ry)
        # u=(s*cs+dy*sn)/rx, v=(-s*sn+dy*cs)/ry ; solve u^2+v^2<=1 for s=x-cx
        A = (cs / rx) ** 2 + (sn / ry) ** 2
        for Y in range(int((cy - r) * SS), int((cy + r) * SS) + 1):
            dy = Y / SS - cy
            B = 2 * dy * cs * sn * (1 / rx**2 - 1 / ry**2)
            Cc = (dy * sn / rx) ** 2 + (dy * cs / ry) ** 2 - 1
            disc = B * B - 4 * A * Cc
            if disc < 0:
                continue
            sq = math.sqrt(disc)
            s0, s1 = (-B - sq) / (2 * A), (-B + sq) / (2 * A)
            span(Y, int((cx + s0) * SS), int((cx + s1) * SS) + 1, col, a)


def polygon(pts, col, a=1.0):
    ys = [p[1] for p in pts]
    n = len(pts)
    for Y in range(int(min(ys) * SS), int(max(ys) * SS) + 1):
        y = Y / SS
        xs = []
        for i in range(n):
            x1, y1p = pts[i]
            x2, y2p = pts[(i + 1) % n]
            if (y1p <= y < y2p) or (y2p <= y < y1p):
                xs.append(x1 + (y - y1p) * (x2 - x1) / (y2p - y1p))
        xs.sort()
        for k in range(0, len(xs) - 1, 2):
            span(Y, int(xs[k] * SS), int(xs[k + 1] * SS) + 1, col, a)


def capsule(p, q, w, col, a=1.0):
    r = w / 2.0
    dx, dy = q[0] - p[0], q[1] - p[1]
    L = math.hypot(dx, dy) or 1.0
    y0 = int((min(p[1], q[1]) - r) * SS); y1 = int((max(p[1], q[1]) + r) * SS) + 1
    for Y in range(y0, y1):
        y = Y / SS
        lo, hi = None, None
        for c in (p, q):  # end discs
            ddy = y - c[1]
            if abs(ddy) <= r:
                ddx = math.sqrt(r * r - ddy * ddy)
                lo = c[0] - ddx if lo is None else min(lo, c[0] - ddx)
                hi = c[0] + ddx if hi is None else max(hi, c[0] + ddx)
        # strip: |cross| <= rL and 0 <= dot <= L^2, linear in x
        slo, shi = -1e18, 1e18
        cons = [(dy, dy * p[0] + (y - p[1]) * dx + r * L),
                (-dy, -dy * p[0] - (y - p[1]) * dx + r * L),
                (-dx, -dx * p[0] + (y - p[1]) * dy),
                (dx, dx * p[0] - (y - p[1]) * dy + L * L)]
        ok = True
        for A, B in cons:  # A*x <= B
            if abs(A) < 1e-12:
                if B < 0:
                    ok = False
            elif A > 0:
                shi = min(shi, B / A)
            else:
                slo = max(slo, B / A)
        if ok and slo <= shi:
            lo = slo if lo is None else min(lo, slo)
            hi = shi if hi is None else max(hi, shi)
        if lo is not None:
            span(Y, int(lo * SS), int(hi * SS) + 1, col, a)


def polyline(pts, w, col, a=1.0):
    if isinstance(w, (int, float)):
        w = [w] * (len(pts) - 1)
    for i in range(len(pts) - 1):
        capsule(pts[i], pts[i + 1], w[i], col, a)
    for i, p in enumerate(pts):
        ww = w[min(i, len(w) - 1)] if i else w[0]
        ellipse(p[0], p[1], ww / 2, ww / 2, col, a)


def bez(p0, p1, p2, p3, n=40):
    pts = []
    for i in range(n + 1):
        t = i / n; u = 1 - t
        pts.append((u**3 * p0[0] + 3 * u * u * t * p1[0] + 3 * u * t * t * p2[0] + t**3 * p3[0],
                    u**3 * p0[1] + 3 * u * u * t * p1[1] + 3 * u * t * t * p2[1] + t**3 * p3[1]))
    return pts


def arc(cx, cy, rx, ry, a0, a1, w, col, alpha=1.0, n=48):
    pts = [(cx + rx * math.cos(a0 + (a1 - a0) * i / n),
            cy + ry * math.sin(a0 + (a1 - a0) * i / n)) for i in range(n + 1)]
    polyline(pts, w, col, alpha)


def outline_ellipse(cx, cy, rx, ry, col, w=7, a=1.0):
    arc(cx, cy, rx, ry, 0, 2 * math.pi, w, col, a, 90)


def heart_pts(cx, cy, scale_x, scale_y, crooked=1.0):
    """Lopsided heart: big left lobe, small right lobe, tip bent sideways."""
    pts = []
    for i in range(90):
        t = 2 * math.pi * i / 90
        x = 16 * math.sin(t) ** 3
        y = (13 * math.cos(t) - 5 * math.cos(2 * t) - 2 * math.cos(3 * t)
             - math.cos(4 * t))
        # asymmetry: stretch the left side, squash the right, drag tip right
        if x < 0:
            x *= 1.0 + 0.22 * crooked
            y *= 1.0 + 0.10 * crooked
        else:
            x *= 1.0 - 0.30 * crooked
            y *= 1.0 - 0.16 * crooked
        bend = crooked * 10.0 * max(0.0, -y) / 17.0  # tip drifts right
        pts.append((cx + (x + bend) * scale_x, cy - y * scale_y))
    return pts


# palette
INK = C("#4a2c20")
CREAM = C("#fff3dd")
PAPER = C("#ffe9c4")

# ---------- background: warm morning cafe ----------
top, bot = C("#f9dcab"), C("#eda978")
for Y in range(CH):
    t = Y / CH
    col = tuple(int(top[k] + (bot[k] - top[k]) * t) for k in range(3))
    base = Y * CW * 3
    row = bytes(col) * CW
    buf[base:base + CW * 3] = row

# arched window behind, left
ellipse(300, 300, 265, 265, C("#fff0cd"), 0.85)
rect(35, 300, 565, 760, C("#fff0cd"), 0.85)
ellipse(300, 300, 232, 232, C("#bfe3e0"))
rect(68, 300, 532, 745, C("#bfe3e0"))
ellipse(180, 215, 62, 62, C("#ffd873"))                    # sun
ellipse(180, 215, 92, 92, C("#ffe9a8"), 0.35)
for (x, y, s) in [(390, 190, 1.0), (455, 255, 0.7), (140, 330, 0.8)]:
    ellipse(x, y, 58 * s, 24 * s, C("#ffffff"), 0.75)
    ellipse(x + 34 * s, y + 8 * s, 42 * s, 19 * s, C("#ffffff"), 0.75)
polygon([(68, 745), (68, 610), (220, 540), (360, 640), (532, 560), (532, 745)],
        C("#8fc7a8"), 0.8)                                  # soft hills
rect(288, 80, 312, 745, C("#8a5a3b"))
rect(68, 430, 532, 452, C("#8a5a3b"))
arc(300, 300, 248, 248, math.pi, 2 * math.pi, 16, C("#8a5a3b"))
# sun rays
for pts in [[(120, 120), (620, 760), (760, 760), (300, 90)],
            [(60, 300), (430, 820), (540, 820), (190, 260)]]:
    polygon(pts, C("#fff6d8"), 0.13)

# shelf with cups, upper right (quiet, low contrast)
rect(700, 238, 985, 254, C("#9c6642"))
for x, col in [(735, "#d96f5a"), (805, "#3f8f86"), (875, "#e9b44c"), (940, "#7a9cc4")]:
    polygon([(x - 24, 238), (x + 24, 238), (x + 18, 198), (x - 18, 198)], C(col), 0.9)
    arc(x + 26, 218, 13, 15, -1.2, 1.2, 7, C(col), 0.9)
rect(720, 140, 960, 152, C("#9c6642"), 0.85)
for x in (760, 830, 900):
    ellipse(x, 118, 26, 22, C("#b5794f"), 0.9)              # bean jars
    rect(x - 26, 118, x + 26, 140, C("#b5794f"), 0.9)
    ellipse(x, 98, 27, 9, C("#7c4a2d"), 0.9)

# hanging lamps
for x, y in [(905, 0)]:
    rect(x - 3, 0, x + 3, 92, INK, 0.7)
    polygon([(x - 52, 140), (x + 52, 140), (x + 24, 90), (x - 24, 90)], C("#375f5a"))
    ellipse(x, 148, 20, 15, C("#ffd873"))
    ellipse(x, 170, 86, 60, C("#ffe9a8"), 0.22)

# ---------- owl ----------
OX = 395
# ruffled ear tufts (behind head)
for sgn in (-1, 1):
    base_x = OX + sgn * 150
    pts = [(base_x, 300), (base_x + sgn * 66, 238), (base_x + sgn * 30, 232),
           (base_x + sgn * 88, 168), (base_x + sgn * 34, 176),
           (base_x + sgn * 52, 108), (base_x - sgn * 6, 168),
           (base_x - sgn * 34, 240)]
    polygon(pts, C("#7c4a2d"))
    polyline(pts + [pts[0]], 6, INK, 0.55)
# body
ellipse(OX, 545, 222, 315, C("#96603a"))
ellipse(OX, 545, 222, 315, C("#000000"), 0.0)
outline_ellipse(OX, 545, 219, 312, INK, 8, 0.65)
# side feather scallops
for sgn in (-1, 1):
    for i in range(5):
        y = 430 + i * 74
        x = OX + sgn * (196 - abs(i - 2) * 12)
        arc(x, y, 30, 38, -0.4 if sgn > 0 else math.pi - 2.7,
            2.2 if sgn > 0 else math.pi + 0.4, 6, C("#7c4a2d"), 0.8)
# belly
ellipse(OX, 660, 150, 190, C("#f3d9ae"))
# face disc: two cream lobes
ellipse(OX - 82, 365, 108, 128, CREAM)
ellipse(OX + 82, 365, 108, 128, CREAM)
ellipse(OX, 430, 128, 92, CREAM)
arc(OX - 82, 365, 108, 128, math.pi * 0.55, math.pi * 1.45, 6, C("#c98d5a"), 0.7)
arc(OX + 82, 365, 108, 128, -math.pi * 0.45, math.pi * 0.45, 6, C("#c98d5a"), 0.7)
# stray ruffled feathers on top
polyline(bez((OX - 30, 238), (OX - 70, 160), (OX + 10, 130), (OX + 26, 196)), 13, C("#7c4a2d"))
polyline(bez((OX + 40, 240), (OX + 66, 168), (OX + 128, 168), (OX + 112, 226)), 11, C("#7c4a2d"))
polyline(bez((OX - 110, 262), (OX - 168, 216), (OX - 196, 262), (OX - 158, 300)), 10, C("#7c4a2d"))
# cheek ruffle zigzags
for sgn in (-1, 1):
    pts = []
    for i in range(7):
        pts.append((OX + sgn * (178 + (26 if i % 2 else 0)), 380 + i * 34))
    polyline(pts, 9, C("#7c4a2d"), 0.9)

# apron (teal) over belly
polyline(bez((OX - 84, 548), (OX - 112, 508), (OX - 128, 478), (OX - 132, 448)), 14, C("#2f7f78"))
polyline(bez((OX + 84, 548), (OX + 112, 508), (OX + 128, 478), (OX + 132, 448)), 14, C("#2f7f78"))
ellipse(OX - 84, 544, 11, 11, C("#e9b44c"))  # strap buttons
ellipse(OX + 84, 544, 11, 11, C("#e9b44c"))
apron = [(OX - 96, 540), (OX + 96, 540), (OX + 132, 652), (OX + 158, 845),
         (OX - 158, 845), (OX - 132, 652)]
polygon(apron, C("#2f7f78"))
polyline(apron + [apron[0]], 7, C("#1f5a54"), 0.9)
polygon([(OX - 96, 540), (OX + 96, 540), (OX + 118, 640), (OX - 118, 640)],
        C("#359188"))
polygon([(OX - 132, 636), (OX + 132, 636), (OX + 138, 662), (OX - 138, 662)], C("#e9b44c"))            # waist band
# pocket with stitched heart
pocket = [(OX - 62, 706), (OX + 62, 706), (OX + 52, 796), (OX - 52, 796)]
polygon(pocket, C("#27706a"))
polyline(pocket + [pocket[0]], 5, C("#ffe9c4"), 0.85)
polygon(heart_pts(OX, 752, 1.55, 1.55, crooked=0.25), C("#ffd873"))
# apron bow at side
ellipse(OX - 168, 650, 34, 20, C("#e9b44c"), 1.0, rot=0.6)
ellipse(OX - 168, 682, 30, 18, C("#e9b44c"), 1.0, rot=-0.5)
ellipse(OX - 150, 666, 14, 14, C("#c98d2e"))

# face: blush, eyes, beak
ellipse(OX - 138, 448, 40, 22, C("#f2a18e"), 0.75)
ellipse(OX + 138, 448, 40, 22, C("#f2a18e"), 0.75)
# brows, sleepy slants
polyline(bez((OX - 150, 318), (OX - 105, 292), (OX - 55, 296), (OX - 28, 322)), 13, INK)
polyline(bez((OX + 28, 314), (OX + 62, 292), (OX + 112, 294), (OX + 148, 322)), 13, INK)
for ex, lid in [(OX - 82, 0.50), (OX + 82, 0.28)]:          # left eye half-shut
    ellipse(ex, 378, 47, 52, C("#ffffff"))
    ellipse(ex + 10, 392, 34, 38, C("#33231c"))             # pupil looking down-right
    ellipse(ex + 20, 378, 11, 13, C("#ffffff"))
    ellipse(ex - 2, 402, 5, 6, C("#ffffff"), 0.9)
    # droopy eyelid
    lid_y = 378 - 52 + 104 * lid
    pts = [(ex + 47 * math.cos(math.pi + t), 378 + 52 * math.sin(math.pi + t))
           for t in [i * math.pi / 24 for i in range(25)]]
    polygon(pts + [(ex + 47, lid_y + 14), (ex, lid_y + 26), (ex - 47, lid_y + 14)],
            C("#c98d5a"))
    polyline(bez((ex - 47, lid_y + 12), (ex - 16, lid_y + 30),
                 (ex + 20, lid_y + 30), (ex + 47, lid_y + 10)), 9, INK)
    for k in range(3):                                      # lashes
        lx = ex - 30 + k * 30
        polyline([(lx, lid_y + 24), (lx - 6, lid_y + 40)], 6, INK)
# beak + concentration tongue
polygon([(OX - 26, 438), (OX + 26, 438), (OX, 478)], C("#e8862e"))
polyline([(OX - 26, 438), (OX, 478), (OX + 26, 438)], 5, C("#b45f1a"))
ellipse(OX + 34, 468, 19, 12, C("#ef8fa5"), 1.0, rot=0.5)   # tongue peeking out

# ---------- counter ----------
rect(0, 838, 1024, 1024, C("#8a5a3b"))
rect(0, 820, 1024, 852, C("#b5794f"))
rect(0, 820, 1024, 832, C("#c98d5a"))
for x in (90, 330, 570, 810):
    rect(x, 884, x + 180, 982, C("#7c4a2d"), 0.55)
    polyline([(x, 884), (x + 180, 884), (x + 180, 982), (x, 982), (x, 884)],
             5, C("#6b3f24"), 0.8)
ellipse(745, 958, 215, 34, C("#5e3a22"), 0.45)              # mug shadow

# left wing drooping onto counter, holding a towel
polyline(bez((OX - 185, 585), (OX - 262, 700), (OX - 238, 812), (OX - 168, 838)),
         [88, 82, 74, 66, 58, 50, 44, 38, 34, 30, 27] + [25] * 30, C("#7c4a2d"))
for i in range(3):
    arc(OX - 205 + i * 8, 700 + i * 44, 34, 26, 0.2, 2.6, 6, C("#96603a"), 0.9)

# small bean jar on counter, left
ellipse(96, 782, 44, 40, C("#a9744a"))
rect(52, 782, 140, 824, C("#a9744a"))
ellipse(96, 746, 45, 13, C("#7c4a2d"))
for (x, y) in [(76, 786), (104, 800), (88, 812), (118, 784)]:
    ellipse(x, y, 11, 8, C("#5e3a22"), 1.0, rot=0.6)

# ---------- right wing reaching to pitcher ----------
arm = bez((OX + 128, 648), (OX + 238, 620), (596, 556), (628, 492))
polyline(arm, [76, 72, 68, 63, 58, 53, 49, 45, 42, 39, 36] + [34] * 30, INK, 0.55)
polyline(arm, [64, 60, 56, 51, 46, 42, 38, 34, 31, 28, 26] + [24] * 30, C("#7c4a2d"))
arc(OX + 228, 592, 36, 28, -0.6, 2.2, 6, C("#96603a"), 0.9)
arc(OX + 262, 568, 32, 25, -0.6, 2.2, 6, C("#96603a"), 0.9)

# ---------- milk pitcher, tilted, pouring ----------
PC = (678, 462)
ANG = math.radians(38)                                      # tilt toward mug

def rot_pt(p, c=PC, ang=ANG):
    cs, sn = math.cos(ang), math.sin(ang)
    x, y = p[0] - c[0], p[1] - c[1]
    return (c[0] + x * cs - y * sn, c[1] + x * sn + y * cs)

# handle (behind body), gripped by wing tip
handle = [rot_pt(p) for p in bez((PC[0] - 62, PC[1] - 52), (PC[0] - 128, PC[1] - 40),
                                 (PC[0] - 128, PC[1] + 62), (PC[0] - 58, PC[1] + 72))]
polyline(handle, 17, C("#8d99a6"))
polyline(handle, 8, C("#c3ced8"))
body = [rot_pt(p) for p in [(PC[0] - 66, PC[1] - 78), (PC[0] + 30, PC[1] - 92),
                            (PC[0] + 86, PC[1] - 66), (PC[0] + 66, PC[1] + 66),
                            (PC[0] + 40, PC[1] + 92), (PC[0] - 44, PC[1] + 92),
                            (PC[0] - 68, PC[1] + 60)]]
polygon(body, C("#b9c6d2"))
polyline(body + [body[0]], 6, C("#6e7c8a"))
shade = [rot_pt(p) for p in [(PC[0] + 18, PC[1] - 88), (PC[0] + 86, PC[1] - 66),
                             (PC[0] + 66, PC[1] + 66), (PC[0] + 40, PC[1] + 92),
                             (PC[0] + 6, PC[1] + 92)]]
polygon(shade, C("#93a5b5"), 0.75)
shine = [rot_pt(p) for p in [(PC[0] - 48, PC[1] - 70), (PC[0] - 26, PC[1] - 76),
                             (PC[0] - 30, PC[1] + 78), (PC[0] - 50, PC[1] + 66)]]
polygon(shine, C("#e8f0f5"), 0.85)
# open top with milk surface + spout lip
top_c = rot_pt((PC[0] - 6, PC[1] - 84))
ellipse(top_c[0], top_c[1], 62, 20, C("#7e8f9e"), 1.0, rot=ANG)
ellipse(top_c[0], top_c[1], 54, 16, C("#fffaf0"), 1.0, rot=ANG)
spout = rot_pt((PC[0] + 92, PC[1] - 58))
polygon([rot_pt((PC[0] + 58, PC[1] - 84)), spout, rot_pt((PC[0] + 72, PC[1] - 34))],
        C("#aebccb"))
# feather fingers over handle
for i in range(3):
    fx, fy = 612 + i * 17, 478 + i * 13
    polyline(bez((fx - 16, fy - 20), (fx + 14, fy - 12), (fx + 16, fy + 14), (fx - 6, fy + 24)),
             15, C("#7c4a2d"))

# ---------- mug (foreground) ----------
MX, MTOP = 745, 712
# handle
arc(MX + 168, 822, 58, 72, -1.35, 1.35, 30, C("#c9503c"))
arc(MX + 168, 822, 58, 72, -1.35, 1.35, 13, C("#e0684f"))
# saucer
ellipse(MX, 962, 218, 36, C("#f3e2c2"))
ellipse(MX, 956, 218, 36, CREAM)
ellipse(MX, 956, 150, 24, C("#ecd3ac"))
# body: tapered, rounded bottom
mug = []
for i in range(41):
    t = i / 40
    ang = math.pi * t
    mug.append((MX - 178 * math.cos(ang) * (1 - 0.10 * math.sin(ang)),
                MTOP + 228 * math.sin(ang) ** 0.82))
polygon([(MX - 178, MTOP)] + mug + [(MX + 178, MTOP)], C("#d95f47"))
# shading + stripe
polyline([(MX + 158, 736), (MX + 150, 800), (MX + 124, 856), (MX + 88, 900)],
         30, C("#c9503c"), 0.75)
polygon([(MX - 150, 834), (MX + 150, 834), (MX + 138, 860), (MX - 138, 860)],
        C("#ffe9c4"), 0.9)
ellipse(MX - 116, 786, 24, 52, C("#f08a6d"), 0.8, rot=0.12)
# rim + coffee surface
ellipse(MX, MTOP, 182, 58, C("#f7e7c8"))
ellipse(MX, MTOP, 168, 50, C("#6b3f24"))
ellipse(MX, MTOP - 3, 158, 45, C("#7c4a2d"))
ellipse(MX - 60, MTOP - 14, 66, 16, C("#96603a"), 0.55)     # crema sheen

# milk stream from spout to coffee (over mug rim, under heart)
stream = bez(spout, (spout[0] + 26, spout[1] + 74), (MX - 6, MTOP - 92), (MX - 2, MTOP - 6), 44)
polyline(stream, [13 - 6 * i / 44 for i in range(44)], C("#fffaf0"))
polyline(stream, [5 - 2 * i / 44 for i in range(44)], C("#ffffff"))
ellipse(MX - 2, MTOP - 2, 26, 9, C("#fffaf0"), 0.9)         # splash pool

# THE crooked heart, big and unmistakable on the coffee
heart = heart_pts(MX + 2, MTOP - 4, 6.1, 2.7, crooked=1.15)
polygon(heart, C("#fff6e6"))
polyline(heart + [heart[0]], 4, C("#e8d9bd"), 0.9)
# foam splodges: one escaped blob + drip over the rim (the gag)
ellipse(MX + 128, MTOP + 22, 26, 13, C("#fff6e6"))
ellipse(MX + 152, MTOP + 34, 13, 8, C("#fff6e6"))
ellipse(MX - 138, MTOP + 16, 15, 8, C("#fff6e6"), 0.95)
polyline(bez((MX + 118, MTOP + 40), (MX + 132, MTOP + 84), (MX + 124, MTOP + 118),
             (MX + 130, MTOP + 140)), 15, C("#fff6e6"))
ellipse(MX + 130, MTOP + 146, 12, 15, C("#fff6e6"))
# tiny foam dots trailing the stream's landing
for (x, y, r) in [(MX - 70, MTOP - 30, 8), (MX + 66, MTOP - 34, 7), (MX + 92, MTOP - 8, 6)]:
    ellipse(x, y, r, r * 0.55, C("#fff6e6"), 0.95)

# steam curls
for sx, ph in [(MX + 118, 2)]:
    pts = [(sx + 20 * math.sin(ph + i / 7.0), MTOP - 66 - i * 6.2) for i in range(26)]
    polyline(pts, 10, C("#ffffff"), 0.5)

# ---------- Zzz, sparkles ----------
def zed(cx, cy, s, col):
    polyline([(cx - s, cy - s), (cx + s, cy - s), (cx - s, cy + s), (cx + s, cy + s)],
             max(7, s * 0.34), col, 0.92)
zed(168, 268, 20, C("#2f7f78"))
zed(112, 196, 28, C("#2f7f78"))
zed(58, 108, 38, C("#27706a"))

def sparkle(cx, cy, s, col=C("#ffd873")):
    polygon([(cx, cy - s), (cx + s * 0.24, cy - s * 0.24), (cx + s, cy),
             (cx + s * 0.24, cy + s * 0.24), (cx, cy + s),
             (cx - s * 0.24, cy + s * 0.24), (cx - s, cy),
             (cx - s * 0.24, cy - s * 0.24)], col, 0.95)
sparkle(636, 640, 20)
sparkle(918, 636, 16)
sparkle(884, 560, 12)
sparkle(196, 560, 13)

# soft vignette
for i in range(26):
    a = 0.012
    rect(0, 0, 1024, 8 + i * 2, C("#7c4a2d"), a)
    rect(0, 1016 - i * 2, 1024, 1024, C("#7c4a2d"), a)


def write_png(path):
    raw = bytearray()
    for y in range(H):
        raw.append(0)
        for x in range(W):
            r = g = b = 0
            for dy in range(SS):
                base = ((y * SS + dy) * CW + x * SS) * 3
                for dx in range(SS):
                    i = base + dx * 3
                    r += buf[i]; g += buf[i + 1]; b += buf[i + 2]
            n = SS * SS
            raw += bytes((r // n, g // n, b // n))

    def chunk(tag, data):
        c = struct.pack(">I", len(data)) + tag + data
        return c + struct.pack(">I", zlib.crc32(tag + data) & 0xFFFFFFFF)

    png = (b"\x89PNG\r\n\x1a\n"
           + chunk(b"IHDR", struct.pack(">IIBBBBB", W, H, 8, 2, 0, 0, 0))
           + chunk(b"IDAT", zlib.compress(bytes(raw), 9))
           + chunk(b"IEND", b""))
    with open(path, "wb") as f:
        f.write(png)


def main():
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    os.makedirs(out_dir, exist_ok=True)
    write_png(os.path.join(out_dir, "entry.png"))


if __name__ == "__main__":
    main()
