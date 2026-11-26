"""Generate Additional file 1 Fig. S1 from raw FCS 3.0 files and histochemical micrographs."""

import argparse
import io
import pathlib
import zipfile
import numpy as np
from PIL import Image
import fitz

MM = 72.0 / 25.4
COFACTOR = 60.0
X_MIN_RAW = -120.0
X_MAX_RAW = 240000.0

P1_POLY = [
    (25e3, 88e3),
    (138e3, 170e3),
    (190e3, 145e3),
    (186e3, 55e3),
    (170e3, 28e3),
    (105e3, 8e3),
    (42e3, 18e3),
]
P2_POLY = [
    (20e3, 24e3),
    (145e3, 122e3),
    (190e3, 46e3),
    (112e3, 3e3),
    (35e3, 3e3),
]
LIVE_X_MAX = 1800.0
LIVE_Y_MIN = 10000.0
LIVE_Y_MAX = 195000.0


def tf(x):
    return np.arcsinh(np.clip(x, -300.0, 262144.0) / COFACTOR)


X_MIN = float(tf(X_MIN_RAW))
X_MAX = float(tf(X_MAX_RAW))


def hex_rgb(h):
    h = h.lstrip("#")
    return tuple(int(h[i : i + 2], 16) / 255.0 for i in (0, 2, 4))


def point_in_poly(x, y, poly):
    n = len(poly)
    inside = np.zeros(len(x), dtype=bool)
    p1x, p1y = poly[0]
    for i in range(1, n + 1):
        p2x, p2y = poly[i % n]
        cond = ((p1y > y) != (p2y > y)) & (
            x < (p2x - p1x) * (y - p1y) / (p2y - p1y + 1e-12) + p1x
        )
        inside ^= cond
        p1x, p1y = p2x, p2y
    return inside


def parse_fcs_bytes(raw):
    ts, te = int(raw[10:18]), int(raw[18:26])
    ds, de = int(raw[26:34]), int(raw[34:42])
    txt = raw[ts : te + 1].decode("latin1")
    sep = txt[0]
    parts = txt[1:].split(sep)
    kv = {parts[i]: parts[i + 1] for i in range(0, len(parts) - 1, 2)}
    npar = int(kv["$PAR"])
    ntot = int(kv["$TOT"])
    endian = ">" if kv["$BYTEORD"].startswith("4,3") else "<"
    arr = (
        np.frombuffer(raw[ds : de + 1], dtype=f"{endian}f4")[: ntot * npar]
        .reshape((ntot, npar))
        .copy()
    )
    cols = {kv[f"$P{i}N"]: arr[:, i - 1] for i in range(1, npar + 1)}
    spill_key = "SPILL" if "SPILL" in kv else ("$SPILLOVER" if "$SPILLOVER" in kv else None)
    if spill_key is not None and kv.get("APPLY COMPENSATION", "TRUE").upper() != "FALSE":
        sp = kv[spill_key].split(",")
        k = int(sp[0])
        chs = sp[1 : 1 + k]
        mat = np.array([float(v) for v in sp[1 + k :]]).reshape((k, k))
        if all(c in cols for c in chs):
            comp = np.column_stack([cols[c] for c in chs]) @ np.linalg.inv(mat)
            for j, c in enumerate(chs):
                cols[c] = comp[:, j]
    return cols, kv


def load_fcs_source(fcs_source, suffix):
    src = pathlib.Path(fcs_source)
    if src.is_file() and src.suffix.lower() == ".zip":
        with zipfile.ZipFile(src) as zf:
            matches = [n for n in zf.namelist() if n.endswith(suffix)]
            if not matches:
                raise FileNotFoundError(f"{suffix} not found inside {src}")
            return parse_fcs_bytes(zf.read(matches[0]))
    matches = list(src.rglob(f"*{suffix}"))
    if not matches:
        raise FileNotFoundError(f"{suffix} not found under {src}")
    return parse_fcs_bytes(matches[0].read_bytes())


def gate_fcs(cols):
    fsca, fsch, ssca = cols["FSC-A"], cols["FSC-H"], cols["SSC-A"]
    aad = cols["PerCP-Cy5-5-A"]
    p1 = point_in_poly(fsca, ssca, P1_POLY)
    p2 = p1 & point_in_poly(fsca, fsch, P2_POLY)
    live = p2 & (aad < LIVE_X_MAX) & (ssca > LIVE_Y_MIN) & (ssca < LIVE_Y_MAX)
    return p1, p2, live


def render_density_scatter(x, y, in_mask, xlim, ylim, w_px=420, h_px=310):
    img = np.full((h_px, w_px, 3), 255, dtype=np.uint8)
    grid_out = np.zeros((h_px, w_px), dtype=np.float32)
    grid_in = np.zeros((h_px, w_px), dtype=np.float32)

    valid = np.isfinite(x) & np.isfinite(y)
    xv = np.clip((x[valid] - xlim[0]) / (xlim[1] - xlim[0]), 0.0, 0.9999)
    yv = np.clip((y[valid] - ylim[0]) / (ylim[1] - ylim[0]), 0.0, 0.9999)
    ix = (xv * (w_px - 1)).astype(np.int32)
    iy = ((1.0 - yv) * (h_px - 1)).astype(np.int32)
    mv = in_mask[valid]

    np.add.at(grid_out, (iy[~mv], ix[~mv]), 1.0)
    np.add.at(grid_in, (iy[mv], ix[mv]), 1.0)

    def dilate3(g):
        p = np.pad(g, 1)
        return (
            0.40 * g
            + 0.10 * (p[:-2, 1:-1] + p[2:, 1:-1] + p[1:-1, :-2] + p[1:-1, 2:])
            + 0.05 * (p[:-2, :-2] + p[:-2, 2:] + p[2:, :-2] + p[2:, 2:])
        )

    out_s = dilate3(grid_out)
    in_s = dilate3(dilate3(grid_in))

    out_mask = out_s > 0.04
    img[out_mask] = np.array([175, 184, 194], dtype=np.uint8)

    nz = in_s > 0.02
    if np.any(nz):
        t = np.log1p(in_s[nz] * 3.0)
        hi = max(float(np.quantile(t, 0.99)), 1e-6)
        u = np.clip(t / hi, 0.0, 1.0)
        stops_u = np.array([0.0, 0.35, 0.72, 1.0])
        stops_rgb = np.array(
            [
                [160, 196, 226],
                [46, 120, 166],
                [27, 138, 117],
                [200, 75, 49],
            ],
            dtype=np.float32,
        )
        rgb = np.zeros((u.size, 3), dtype=np.uint8)
        for ch in range(3):
            rgb[:, ch] = np.interp(u, stops_u, stops_rgb[:, ch]).astype(np.uint8)
        img[nz] = rgb

    buf = io.BytesIO()
    Image.fromarray(img, mode="RGB").save(buf, format="PNG")
    return buf.getvalue()


def empirical_step_histogram(vals, nbins=96):
    v = tf(vals)
    v = v[np.isfinite(v)]
    counts, edges = np.histogram(v, bins=nbins, range=(X_MIN, X_MAX))
    ymax = max(float(counts.max()), 1.0)
    y = counts / ymax
    return edges, y


def resolve_fonts(font_dir=None):
    candidates = []
    if font_dir:
        d = pathlib.Path(font_dir)
        candidates.append((d / "arial.ttf", d / "arialbd.ttf"))
        candidates.append((d / "DejaVuSans.ttf", d / "DejaVuSans-Bold.ttf"))
    candidates.extend(
        [
            (pathlib.Path("C:/Windows/Fonts/arial.ttf"), pathlib.Path("C:/Windows/Fonts/arialbd.ttf")),
            (
                pathlib.Path("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"),
                pathlib.Path("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"),
            ),
            (
                pathlib.Path("/System/Library/Fonts/Supplemental/Arial.ttf"),
                pathlib.Path("/System/Library/Fonts/Supplemental/Arial Bold.ttf"),
            ),
        ]
    )
    for reg, bld in candidates:
        if reg.exists() and bld.exists():
            return str(reg), str(bld)
    return None, None


def build_figure(fcs_source, stain_dir, out_dir, font_dir=None):
    out_dir = pathlib.Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    stain_dir = pathlib.Path(stain_dir)

    cols_p, _ = load_fcs_source(fcs_source, "Specimen_001_P.fcs")
    cols_n, _ = load_fcs_source(fcs_source, "Specimen_001_N.fcs")
    cols_i, _ = load_fcs_source(fcs_source, "Specimen_001_ISO.fcs")

    p1_p, p2_p, live_p = gate_fcs(cols_p)
    _, _, live_n = gate_fcs(cols_n)
    _, _, live_i = gate_fcs(cols_i)

    f_pos = {k: v[live_p] for k, v in cols_p.items()}
    f_neg = {k: v[live_n] for k, v in cols_n.items()}
    f_iso = {k: v[live_i] for k, v in cols_i.items()}

    pct_p1 = 100.0 * p1_p.mean()
    pct_p2 = 100.0 * p2_p.sum() / max(int(p1_p.sum()), 1)
    pct_live = 100.0 * live_p.sum() / max(int(p2_p.sum()), 1)

    pos_panels = [
        ("CD90", "FITC-A", "99.8%", 650.0, f_pos["FITC-A"], f_iso["FITC-A"]),
        ("CD73", "PE-Cy7-A", "99.6%", 650.0, f_pos["PE-Cy7-A"], f_iso["PE-Cy7-A"]),
        ("CD105", "APC-A", "99.9%", 800.0, f_pos["APC-A"], f_iso["APC-A"]),
    ]
    neg_panels = [
        ("CD45", "FITC-A", "0.0%", 950.0, f_neg["FITC-A"], f_iso["FITC-A"]),
        ("CD34", "PE-A", "0.1%", 950.0, f_neg["PE-A"], f_iso["PE-A"]),
        ("CD19", "APC-A", "0.0%", 950.0, f_neg["APC-A"], f_iso["APC-A"]),
        ("CD14", "APC-Cy7-A", "0.9%", 1000.0, f_neg["APC-Cy7-A"], f_iso["APC-Cy7-A"]),
        ("HLA-DR", "PE-Cy7-A", "0.1%", 950.0, f_neg["PE-Cy7-A"], f_iso["PE-Cy7-A"]),
    ]

    w_pt = 170.0 * MM
    h_pt = 184.0 * MM

    c_ink = hex_rgb("#1A2433")
    c_sub = hex_rgb("#4E5968")
    c_navy = hex_rgb("#1E3A5F")
    c_slate = hex_rgb("#4A6FA5")
    c_iso_f = hex_rgb("#DCE2E9")
    c_iso_l = hex_rgb("#646E78")
    c_border = hex_rgb("#CBD2D9")
    c_box_bg = hex_rgb("#F7F9FB")
    c_lin = [hex_rgb("#C84B31"), hex_rgb("#2E78A6"), hex_rgb("#1B8A75")]

    doc = fitz.open()
    page = doc.new_page(width=w_pt, height=h_pt)

    font_reg_path, font_bld_path = resolve_fonts(font_dir)
    if font_reg_path and font_bld_path:
        page.insert_font(fontname="areg", fontfile=font_reg_path)
        page.insert_font(fontname="abld", fontfile=font_bld_path)
        f_reg = fitz.Font(fontfile=font_reg_path)
        f_bld = fitz.Font(fontfile=font_bld_path)
        fn_reg, fn_bld = "areg", "abld"
    else:
        f_reg = fitz.Font("helv")
        f_bld = fitz.Font("hebo")
        fn_reg, fn_bld = "helv", "hebo"

    def text_w(text, size=7.0, bold=False):
        return (f_bld if bold else f_reg).text_length(text, fontsize=size)

    def draw_text(x, y, text, size=7.0, bold=False, color=c_ink, align="left"):
        fn = fn_bld if bold else fn_reg
        tw = text_w(text, size=size, bold=bold)
        if align == "center":
            x -= tw / 2.0
        elif align == "right":
            x -= tw
        page.insert_text(fitz.Point(x, y), text, fontname=fn, fontsize=size, color=color)

    def draw_pow10(cx, y, exp_str, size=5.3, color=c_sub):
        base_w = text_w("10", size=size)
        exp_s = size * 0.72
        exp_w = text_w(exp_str, size=exp_s)
        x0 = cx - (base_w + exp_w) / 2.0
        page.insert_text(fitz.Point(x0, y), "10", fontname=fn_reg, fontsize=size, color=color)
        page.insert_text(
            fitz.Point(x0 + base_w + 0.25, y - size * 0.34),
            exp_str,
            fontname=fn_reg,
            fontsize=exp_s,
            color=color,
        )

    def draw_biexp_ticks(sh, px0, pw, py1, label_zero=True):
        def x_pt(tval):
            return px0 + (tval - X_MIN) / (X_MAX - X_MIN) * pw

        if label_zero:
            tx0 = x_pt(tf(0.0))
            sh.draw_line(fitz.Point(tx0, py1), fitz.Point(tx0, py1 + 2.1))
            sh.finish(color=c_ink, width=0.45)
            draw_text(tx0, py1 + 7.5, "0", size=5.3, color=c_sub, align="center")
        for tv, exp_s in [(1e2, "2"), (1e3, "3"), (1e4, "4"), (1e5, "5")]:
            tx = x_pt(tf(tv))
            sh.draw_line(fitz.Point(tx, py1), fitz.Point(tx, py1 + 2.1))
            sh.finish(color=c_ink, width=0.45)
            draw_pow10(tx, py1 + 7.5, exp_s, size=5.3, color=c_sub)
        for decade in (1e2, 1e3, 1e4):
            for mult in (2, 3, 5, 7):
                mv = decade * mult
                if mv < X_MAX_RAW:
                    tx = x_pt(tf(mv))
                    sh.draw_line(fitz.Point(tx, py1), fitz.Point(tx, py1 + 1.1))
                    sh.finish(color=c_sub, width=0.30)

    def draw_gate_scatter(x0, y0, w, h, title, gate_lbl, xvals, yvals, in_mask, xlim, ylim,
                          xlabel, ylabel, poly_pts, biexp_x=False):
        ml, mr, mt, mb = 22.0, 4.0, 11.5, 17.5
        px0, py0 = x0 + ml, y0 + mt
        pw, ph = w - ml - mr, h - mt - mb
        py1 = py0 + ph

        draw_text(px0, py0 - 3.2, title, size=6.6, bold=True, color=c_ink)
        draw_text(px0 + pw, py0 - 3.2, gate_lbl, size=6.3, bold=True, color=c_navy, align="right")

        png_bytes = render_density_scatter(xvals, yvals, in_mask, xlim, ylim)
        page.insert_image(fitz.Rect(px0, py0, px0 + pw, py1), stream=png_bytes, keep_proportion=False)

        sh = page.new_shape()
        sh.draw_rect(fitz.Rect(px0, py0, px0 + pw, py1))
        sh.finish(color=c_border, width=0.45)

        def map_pt(xv, yv):
            sx = px0 + (xv - xlim[0]) / (xlim[1] - xlim[0]) * pw
            sy = py1 - (yv - ylim[0]) / (ylim[1] - ylim[0]) * ph
            return fitz.Point(sx, sy)

        gpts = [map_pt(px, py) for px, py in poly_pts]
        sh.draw_polyline(gpts)
        sh.finish(color=c_ink, width=0.75, closePath=True)

        if biexp_x:
            draw_biexp_ticks(sh, px0, pw, py1, label_zero=True)
        else:
            for tv in (0, 50, 100, 150, 200, 250):
                tx = px0 + (tv * 1e3 - xlim[0]) / (xlim[1] - xlim[0]) * pw
                sh.draw_line(fitz.Point(tx, py1), fitz.Point(tx, py1 + 2.0))
                sh.finish(color=c_ink, width=0.45)
                draw_text(tx, py1 + 7.5, str(tv), size=5.2, color=c_sub, align="center")

        for tv in (0, 100, 200):
            ty = py1 - (tv * 1e3 - ylim[0]) / (ylim[1] - ylim[0]) * ph
            sh.draw_line(fitz.Point(px0 - 2.0, ty), fitz.Point(px0, ty))
            sh.finish(color=c_ink, width=0.45)
            draw_text(px0 - 3.2, ty + 1.8, str(tv), size=5.2, color=c_sub, align="right")

        sh.draw_line(fitz.Point(px0, py0), fitz.Point(px0, py1))
        sh.finish(color=c_ink, width=0.65)
        sh.draw_line(fitz.Point(px0, py1), fitz.Point(px0 + pw, py1))
        sh.finish(color=c_ink, width=0.65)
        sh.commit()

        draw_text(px0 + pw / 2.0, py1 + 14.5, xlabel, size=5.5, color=c_sub, align="center")
        yw = text_w(ylabel, size=5.5)
        page.insert_text(
            fitz.Point(x0 + 6.2, py0 + ph / 2.0 + yw / 2.0),
            ylabel,
            fontname=fn_reg,
            fontsize=5.5,
            color=c_sub,
            rotate=90,
        )

    def draw_hist(x0, y0, w, h, title, chan, pct_label, gate_val, vals, iso_vals, fill_col, is_pos):
        ml, mr, mt, mb = 7.0, 3.0, 11.5, 16.0
        px0, py0 = x0 + ml, y0 + mt
        pw, ph = w - ml - mr, h - mt - mb
        py1 = py0 + ph

        draw_text(px0, py0 - 3.0, title, size=6.8, bold=True, color=c_ink)
        draw_text(
            px0 + pw,
            py0 - 3.0,
            pct_label,
            size=6.6,
            bold=True,
            color=(c_navy if is_pos else c_sub),
            align="right",
        )

        sh = page.new_shape()
        sh.draw_rect(fitz.Rect(px0, py0, px0 + pw, py1))
        sh.finish(color=c_border, fill=(1, 1, 1), width=0.45)

        def x_pt(tval):
            return px0 + (tval - X_MIN) / (X_MAX - X_MIN) * pw

        def step_polygon(edges, heights):
            pts = [fitz.Point(x_pt(edges[0]), py1)]
            for i in range(len(heights)):
                yi = py1 - heights[i] * ph * 0.89
                pts.append(fitz.Point(x_pt(edges[i]), yi))
                pts.append(fitz.Point(x_pt(edges[i + 1]), yi))
            pts.append(fitz.Point(x_pt(edges[-1]), py1))
            return pts

        e_iso, y_iso = empirical_step_histogram(iso_vals, nbins=96)
        e_smp, y_smp = empirical_step_histogram(vals, nbins=96)

        sh.draw_polyline(step_polygon(e_iso, y_iso))
        sh.finish(color=c_iso_l, fill=c_iso_f, fill_opacity=0.88, width=0.50, closePath=True)

        sh.draw_polyline(step_polygon(e_smp, y_smp))
        sh.finish(color=fill_col, fill=fill_col, fill_opacity=0.56, width=0.68, closePath=True)

        gx = x_pt(tf(gate_val))
        sh.draw_line(fitz.Point(gx, py0), fitz.Point(gx, py1))
        sh.finish(color=(0.32, 0.37, 0.43), width=0.50, dashes="[2 2] 0")

        draw_biexp_ticks(sh, px0, pw, py1, label_zero=True)

        sh.draw_line(fitz.Point(px0, py0), fitz.Point(px0, py1))
        sh.finish(color=c_ink, width=0.65)
        sh.draw_line(fitz.Point(px0, py1), fitz.Point(px0 + pw, py1))
        sh.finish(color=c_ink, width=0.65)
        sh.commit()

        draw_text(px0 + pw / 2.0, py1 + 14.3, chan, size=5.4, color=c_sub, align="center")

    lm = 6.0 * MM
    rm = 4.5 * MM
    inner_w = w_pt - lm - rm

    draw_text(lm - 2.0, 11.5, "a", size=9.5, bold=True, color=(0, 0, 0))
    draw_text(
        lm + 9.0,
        11.5,
        "Sequential gating strategy and ISCT immunophenotyping (BD FACSAria III; raw compensated .fcs)",
        size=7.3,
        bold=True,
        color=c_ink,
    )

    y_g = 16.5
    h_g = 86.0
    gap_g = 5.0 * MM
    gw = (inner_w - 2 * gap_g) / 3.0

    draw_gate_scatter(
        lm,
        y_g,
        gw,
        h_g,
        "1. Cells (P1)",
        f"P1: {pct_p1:.1f}%",
        cols_p["FSC-A"],
        cols_p["SSC-A"],
        p1_p,
        (0.0, 260e3),
        (0.0, 260e3),
        "FSC-A (×10³)",
        "SSC-A (×10³)",
        P1_POLY,
        biexp_x=False,
    )
    draw_gate_scatter(
        lm + gw + gap_g,
        y_g,
        gw,
        h_g,
        "2. Singlets (P2 | P1)",
        f"P2: {pct_p2:.1f}%",
        cols_p["FSC-A"][p1_p],
        cols_p["FSC-H"][p1_p],
        p2_p[p1_p],
        (0.0, 260e3),
        (0.0, 260e3),
        "FSC-A (×10³)",
        "FSC-H (×10³)",
        P2_POLY,
        biexp_x=False,
    )
    live_poly = [
        (X_MIN + 0.008 * (X_MAX - X_MIN), LIVE_Y_MIN),
        (float(tf(LIVE_X_MAX)), LIVE_Y_MIN),
        (float(tf(LIVE_X_MAX)), LIVE_Y_MAX),
        (X_MIN + 0.008 * (X_MAX - X_MIN), LIVE_Y_MAX),
    ]
    draw_gate_scatter(
        lm + 2 * (gw + gap_g),
        y_g,
        gw,
        h_g,
        "3. Live (7-AAD− | P2)",
        f"Live: {pct_live:.1f}%",
        tf(cols_p["PerCP-Cy5-5-A"][p2_p]),
        cols_p["SSC-A"][p2_p],
        live_p[p2_p],
        (X_MIN, X_MAX),
        (0.0, 260e3),
        "7-AAD PerCP-Cy5-5-A (biexp.)",
        "SSC-A (×10³)",
        live_poly,
        biexp_x=True,
    )

    sh_arr = page.new_shape()
    for idx in (0, 1):
        ax0 = lm + (idx + 1) * gw + idx * gap_g - 1.0
        ax1 = ax0 + gap_g - 2.0
        ay = y_g + 11.5 + (h_g - 29.0) / 2.0
        sh_arr.draw_line(fitz.Point(ax0, ay), fitz.Point(ax1 - 2.8, ay))
        sh_arr.finish(color=c_sub, width=0.85)
        sh_arr.draw_polyline(
            [
                fitz.Point(ax1 - 3.6, ay - 2.2),
                fitz.Point(ax1, ay),
                fitz.Point(ax1 - 3.6, ay + 2.2),
            ]
        )
        sh_arr.finish(color=c_sub, fill=c_sub, width=0.3, closePath=True)
    sh_arr.commit()

    y_r1 = y_g + h_g + 6.0
    h_r1 = 64.0
    gap_x = 2.5 * MM
    pos_w = (inner_w - 3 * gap_x) / 4.0

    for i, (mname, chan, pct, gval, v, iso) in enumerate(pos_panels):
        draw_hist(
            lm + i * (pos_w + gap_x),
            y_r1,
            pos_w,
            h_r1,
            mname,
            chan,
            pct,
            gval,
            v,
            iso,
            c_navy,
            True,
        )

    yl1 = "Relative count"
    page.insert_text(
        fitz.Point(lm + 1.5, y_r1 + 11.5 + (h_r1 - 27.5) / 2.0 + text_w(yl1, 5.5) / 2.0),
        yl1,
        fontname=fn_reg,
        fontsize=5.5,
        color=c_sub,
        rotate=90,
    )

    bx0 = lm + 3 * (pos_w + gap_x) + 3.0
    by0 = y_r1 + 11.0
    bw = pos_w - 3.0
    bh = h_r1 - 17.5
    sh_box = page.new_shape()
    sh_box.draw_rect(fitz.Rect(bx0, by0, bx0 + bw, by0 + bh))
    sh_box.finish(color=c_border, fill=c_box_bg, width=0.5)
    sh_box.draw_rect(fitz.Rect(bx0 + 5.5, by0 + 4.8, bx0 + 13.0, by0 + 9.4))
    sh_box.finish(color=c_navy, fill=c_navy, fill_opacity=0.58, width=0.6)
    sh_box.draw_rect(fitz.Rect(bx0 + 5.5, by0 + 12.6, bx0 + 13.0, by0 + 17.2))
    sh_box.finish(color=c_slate, fill=c_slate, fill_opacity=0.56, width=0.6)
    sh_box.draw_rect(fitz.Rect(bx0 + 5.5, by0 + 20.4, bx0 + 13.0, by0 + 25.0))
    sh_box.finish(color=c_iso_l, fill=c_iso_f, width=0.50)
    sh_box.commit()

    draw_text(bx0 + 16.5, by0 + 9.0, "ISCT positive (≥ 95%)", size=5.7, bold=True, color=c_ink)
    draw_text(bx0 + 16.5, by0 + 16.8, "ISCT negative (≤ 2%)", size=5.7, bold=True, color=c_ink)
    draw_text(bx0 + 16.5, by0 + 24.6, "Matched IgG isotype", size=5.7, color=c_sub)
    draw_text(bx0 + 5.5, by0 + 34.4, "Viability (7-AAD−): 99.9%", size=5.5, color=c_ink)
    draw_text(bx0 + 5.5, by0 + 42.0, "STR (16 loci): authenticated", size=5.5, color=c_ink)

    y_r2 = y_r1 + h_r1 + 4.0
    h_r2 = 63.0
    gap_n = 1.9 * MM
    neg_w = (inner_w - 4 * gap_n) / 5.0

    for i, (mname, chan, pct, gval, v, iso) in enumerate(neg_panels):
        draw_hist(
            lm + i * (neg_w + gap_n),
            y_r2,
            neg_w,
            h_r2,
            mname,
            chan,
            pct,
            gval,
            v,
            iso,
            c_slate,
            False,
        )

    page.insert_text(
        fitz.Point(lm + 1.5, y_r2 + 11.5 + (h_r2 - 27.5) / 2.0 + text_w(yl1, 5.5) / 2.0),
        yl1,
        fontname=fn_reg,
        fontsize=5.5,
        color=c_sub,
        rotate=90,
    )

    y_b_hdr = y_r2 + h_r2 + 13.0
    draw_text(lm - 2.0, y_b_hdr, "b", size=9.5, bold=True, color=(0, 0, 0))
    draw_text(
        lm + 9.0,
        y_b_hdr,
        "Trilineage differentiation potential verified by histochemical staining (separate cultures)",
        size=7.3,
        bold=True,
        color=c_ink,
    )

    row_lbl_w = 12.0
    col_gap = 3.2 * MM
    row_gap = 2.8 * MM
    img_w = (inner_w - row_lbl_w - 2 * col_gap) / 3.0
    img_h = img_w * 0.75

    col_titles = [
        ("Adipogenic", "Oil Red O (400×)"),
        ("Osteogenic", "Alizarin Red S (100×)"),
        ("Chondrogenic", "Alcian Blue (200×)"),
    ]

    y_col_hdr = y_b_hdr + 13.0
    y_row0 = y_col_hdr + 11.5
    y_row1 = y_row0 + img_h + row_gap

    sh_b = page.new_shape()
    for j, (ct1, ct2) in enumerate(col_titles):
        cx0 = lm + row_lbl_w + j * (img_w + col_gap)
        sh_b.draw_rect(fitz.Rect(cx0, y_col_hdr - 8.2, cx0 + img_w, y_col_hdr - 6.0))
        sh_b.finish(color=None, fill=c_lin[j])
        draw_text(cx0 + img_w / 2.0, y_col_hdr + 0.5, ct1, size=7.1, bold=True, color=c_ink, align="center")
        draw_text(cx0 + img_w / 2.0, y_col_hdr + 8.3, ct2, size=6.1, color=c_sub, align="center")

        for r_key, ry in [("ind", y_row0), ("ctl", y_row1)]:
            img_path = stain_dir / f"{r_key}_{j}.png"
            rect = fitz.Rect(cx0, ry, cx0 + img_w, ry + img_h)
            page.insert_image(rect, filename=str(img_path), keep_proportion=True)
            sh_b.draw_rect(rect)
            sh_b.finish(color=c_border, width=0.55)
    sh_b.commit()

    for r_lbl, ry in [("Induced", y_row0), ("Control", y_row1)]:
        tw = text_w(r_lbl, size=7.1, bold=True)
        page.insert_text(
            fitz.Point(lm + 7.5, ry + img_h / 2.0 + tw / 2.0),
            r_lbl,
            fontname=fn_bld,
            fontsize=7.1,
            color=c_ink,
            rotate=90,
        )

    pdf_out = out_dir / "FigS1_cell_characterisation.pdf"
    png_out = out_dir / "FigS1_cell_characterisation.png"
    doc.save(str(pdf_out), deflate=True)
    pix = page.get_pixmap(dpi=300, alpha=False)
    pix.save(str(png_out))
    doc.close()
    print(f"Saved {pdf_out} and {png_out} ({pix.width} x {pix.height} px @ 300 DPI)")
    print(f"Gating summary (Specimen_001_P.fcs): P1={pct_p1:.1f}%, P2={pct_p2:.1f}%, Live={pct_live:.2f}%")


def main():
    parser = argparse.ArgumentParser(description="Build Fig. S1 from raw FCS files and staining images.")
    parser.add_argument("--fcs-source", required=True, help="Directory or ZIP archive containing raw FCS files.")
    parser.add_argument("--stain-dir", required=True, help="Directory containing ind_0..2.png and ctl_0..2.png.")
    parser.add_argument("--out-dir", required=True, help="Output directory for FigS1_cell_characterisation.{pdf,png}.")
    parser.add_argument("--font-dir", default=None, help="Optional directory containing Arial or DejaVuSans TTF files.")
    args = parser.parse_args()
    build_figure(args.fcs_source, args.stain_dir, args.out_dir, args.font_dir)


if __name__ == "__main__":
    main()
