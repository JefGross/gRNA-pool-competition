from __future__ import annotations

import csv
import html
import math
import argparse
import zipfile
from pathlib import Path

import reportlab
from reportlab.lib.pagesizes import A4, landscape
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.pdfmetrics import stringWidth
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas


GROUPS = [
    ("YPS_P2", "YPS — Passagem 2", (-6.5, 3)),
    ("AA_P2", "AA — Passagem 2", (-13, 4)),
    ("Furfural_P2", "Furfural — Passagem 2", (-13.5, 5)),
    ("HLC30_P2", "HLC30 — Passagem 2", (-15, 6.5)),
]

WIDTH, HEIGHT = 480, 350
PLOT_X, PLOT_Y, PLOT_W, PLOT_H = 62, 62, 398, 190
RED = "#c62828"
GREEN = "#39884d"
GRAY = "#7a7a7a"
MUTED = "#666666"
BORDER = "#c7c7c7"
GRID = "#e5e5e5"
ORANGE = "#cf9758"
FONT = "Arial, Helvetica, sans-serif"
FONT_DIR = Path(reportlab.__file__).resolve().parent / "fonts"
pdfmetrics.registerFont(TTFont("ArialUnicode", str(FONT_DIR / "Vera.ttf")))
pdfmetrics.registerFont(TTFont("ArialUnicode-Bold", str(FONT_DIR / "VeraBd.ttf")))


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def mix_with_white(color: str, opacity: float) -> str:
    rgb = tuple(int(color[i:i + 2], 16) for i in (1, 3, 5))
    mixed = tuple(round(channel * opacity + 255 * (1 - opacity)) for channel in rgb)
    return "#" + "".join(f"{channel:02x}" for channel in mixed)


def nice_step(span: float, count: int = 5) -> float:
    raw = span / count
    power = 10 ** math.floor(math.log10(raw))
    fraction = raw / power
    multiplier = 1 if fraction <= 1 else 2 if fraction <= 2 else 5 if fraction <= 5 else 10
    return multiplier * power


def x_ticks(domain: tuple[float, float]) -> list[float]:
    step = nice_step(domain[1] - domain[0])
    first = math.ceil(domain[0] / step) * step
    values = [domain[0], domain[1]]
    value = first
    while value < domain[1]:
        if value > domain[0]:
            px = PLOT_W * (value - domain[0]) / (domain[1] - domain[0])
            if px >= 36 and PLOT_W - px >= 36:
                values.append(value)
        value += step
    return sorted(set(round(value, 8) for value in values))


def format_num(value: float) -> str:
    if abs(value - round(value)) < 1e-8:
        return str(int(round(value)))
    return f"{value:.1f}".rstrip("0").rstrip(".").replace(".", ",")


def format_x(value: float) -> str:
    label = format_num(value)
    return ("+" + label if value > 0 else label).replace("-", "−")


def signed(value: float) -> str:
    if value > 0:
        return "+" + format_num(value)
    if value < 0:
        return "−" + format_num(abs(value))
    return "0"


def add_line(ops: list[dict], x1: float, y1: float, x2: float, y2: float,
             color: str = BORDER, width: float = 0.8, dash: tuple[float, ...] = ()) -> None:
    ops.append({"kind": "line", "x1": x1, "y1": y1, "x2": x2, "y2": y2,
                "color": color, "width": width, "dash": dash})


def add_rect(ops: list[dict], x: float, y: float, width: float, height: float,
             stroke: str = BORDER, fill: str | None = None) -> None:
    ops.append({"kind": "rect", "x": x, "y": y, "width": width, "height": height,
                "stroke": stroke, "fill": fill})


def add_text(ops: list[dict], x: float, y: float, text: str, *, color: str = MUTED,
             size: float = 9, anchor: str = "start", weight: int = 400,
             rotation: int = 0) -> None:
    ops.append({"kind": "text", "x": x, "y": y, "text": text, "color": color,
                "size": size, "anchor": anchor, "weight": weight, "rotation": rotation})


def add_circle(ops: list[dict], cx: float, cy: float, radius: float, fill: str,
               opacity: float = 1) -> None:
    ops.append({"kind": "circle", "cx": cx, "cy": cy, "r": radius,
                "fill": fill, "opacity": opacity})


def add_polygon(ops: list[dict], points: list[tuple[float, float]], fill: str,
                opacity: float = 1) -> None:
    ops.append({"kind": "polygon", "points": points, "fill": fill, "opacity": opacity})


def draw_triangle(ops: list[dict], x: float, y: float, color: str, direction: str = "up") -> None:
    if direction == "up":
        points = [(x, y - 5), (x - 4.5, y + 3.5), (x + 4.5, y + 3.5)]
    elif direction == "left":
        points = [(x - 5, y), (x + 3.5, y - 4.5), (x + 3.5, y + 4.5)]
    else:
        points = [(x + 5, y), (x - 3.5, y - 4.5), (x - 3.5, y + 4.5)]
    add_polygon(ops, points, color, 0.82)


def point_color(point: dict) -> str:
    if point["fdr"] is not None and point["fdr"] > 0 and point["fdr"] <= 0.05:
        if point["x"] > 1:
            return "red"
        if point["x"] < -1:
            return "green"
    return "gray"


def build_panel_ops(label: str, xdomain: tuple[float, float], points: list[dict], ycap: float) -> list[dict]:
    ops: list[dict] = []
    x0, x1 = xdomain
    ydomain_max = ycap + 0.35
    threshold_y = -math.log10(0.05)
    in_range = lambda point: x0 <= point["x"] <= x1
    sx = lambda value: PLOT_X + (value - x0) * PLOT_W / (x1 - x0)
    sy = lambda value: PLOT_Y + PLOT_H - value * PLOT_H / ydomain_max
    point_y = lambda point: sy(min(-math.log10(point["fdr"]), ycap)) if point["fdr"] is not None and point["fdr"] > 0 else PLOT_Y + PLOT_H + 30
    screen_x = lambda point: sx(max(x0, min(x1, point["x"])))

    invalid_count = sum(point["fdr"] is None or point["fdr"] <= 0 for point in points)
    clipped_count = sum(not in_range(point) for point in points)
    add_text(ops, 12, 20, label, color="#202020", size=14, weight=500)
    add_text(ops, 12, 35,
             f"log2FC {signed(x0)} a {signed(x1)} · N={len(points)} · testes não estimáveis: {invalid_count} · fora da faixa: {clipped_count}",
             color=MUTED, size=8.5)

    add_circle(ops, 15, 50, 3, RED)
    add_text(ops, 22, 53, "log2FC > 1; FDR ≤ 0,05", size=8)
    add_circle(ops, 164, 50, 3, GREEN)
    add_text(ops, 171, 53, "log2FC < −1; FDR ≤ 0,05", size=8)
    add_circle(ops, 332, 50, 3, mix_with_white(GRAY, 0.55))
    add_text(ops, 339, 53, "Demais", size=8)

    add_rect(ops, PLOT_X, PLOT_Y, PLOT_W, PLOT_H)
    for tick in range(0, int(math.floor(ycap)) + 1):
        tick_y = sy(float(tick))
        add_line(ops, PLOT_X, tick_y, PLOT_X + PLOT_W, tick_y,
                 mix_with_white(BORDER, 0.55), 0.7)
        add_text(ops, PLOT_X - 7, tick_y + 3, str(tick), size=9, anchor="end")

    for value in (0, -1, 1):
        if x0 <= value <= x1:
            color = mix_with_white(BORDER, 0.9) if value == 0 else mix_with_white(MUTED, 0.5)
            dash = (2, 3) if value == 0 else (4, 4)
            add_line(ops, sx(value), PLOT_Y, sx(value), PLOT_Y + PLOT_H, color, 0.8, dash)
    add_line(ops, PLOT_X, sy(ycap), PLOT_X + PLOT_W, sy(ycap),
             mix_with_white(MUTED, 0.7), 0.8, (2, 3))
    add_line(ops, PLOT_X, sy(threshold_y), PLOT_X + PLOT_W, sy(threshold_y), ORANGE, 0.8, (5, 4))

    for tick in x_ticks(xdomain):
        tick_x = sx(tick)
        add_line(ops, tick_x, PLOT_Y + PLOT_H, tick_x, PLOT_Y + PLOT_H + 4, BORDER, 0.7)
        add_text(ops, tick_x, PLOT_Y + PLOT_H + 17, format_x(tick), size=9, anchor="middle")
    add_line(ops, PLOT_X, PLOT_Y + PLOT_H, PLOT_X + PLOT_W, PLOT_Y + PLOT_H, BORDER, 0.8)
    add_line(ops, PLOT_X, PLOT_Y, PLOT_X, PLOT_Y + PLOT_H, BORDER, 0.8)
    add_text(ops, PLOT_X + PLOT_W / 2, 328, "Média log2FC vs. T0", color="#3d3d3d", size=10, anchor="middle")
    add_text(ops, 14, PLOT_Y + PLOT_H / 2, "−log10(FDR_BH)", color="#3d3d3d", size=10,
             anchor="middle", rotation=-90)

    for point in points:
        color_name = point_color(point)
        fill = {"red": RED, "green": GREEN, "gray": mix_with_white(GRAY, 0.55)}[color_name]
        if point["fdr"] is None or point["fdr"] <= 0:
            if in_range(point):
                cx, cy = sx(point["x"]), point_y(point)
                add_line(ops, cx - 3, cy - 3, cx + 3, cy + 3, fill, 1.2)
                add_line(ops, cx - 3, cy + 3, cx + 3, cy - 3, fill, 1.2)
            continue
        if not in_range(point):
            draw_triangle(ops, PLOT_X + 6 if point["x"] < x0 else PLOT_X + PLOT_W - 6,
                          point_y(point), fill, "left" if point["x"] < x0 else "right")
        elif -math.log10(point["fdr"]) > ycap:
            draw_triangle(ops, sx(point["x"]), sy(ycap), fill)
        else:
            add_circle(ops, sx(point["x"]), point_y(point), 3, fill,
                       0.82 if color_name != "gray" else 1)

    invalid_y = PLOT_Y + PLOT_H + 30
    add_line(ops, PLOT_X, invalid_y - 8, PLOT_X + PLOT_W, invalid_y - 8,
             mix_with_white(BORDER, 0.55), 0.7)
    add_text(ops, PLOT_X, invalid_y + 14, "Teste não estimável (variância zero)", color=MUTED, size=9)

    red_labels = [point for point in points if point_color(point) == "red" and in_range(point)]
    green_labels = sorted((point for point in points if point_color(point) == "green"), key=lambda point: point["x"])[:4]
    labels = [
        {"point": point, "color": "red", "x": sx(point["x"]), "target_y": point_y(point)}
        for point in red_labels
    ] + [
        {"point": point, "color": "green", "x": screen_x(point), "target_y": point_y(point)}
        for point in green_labels
    ]
    labels.sort(key=lambda item: item["target_y"])
    if labels:
        top, bottom = PLOT_Y + 12, PLOT_Y + PLOT_H - 4
        gap = min(14, (bottom - top) / (len(labels) - 1)) if len(labels) > 1 else 0
        first_y = max(top, min(bottom - gap * (len(labels) - 1), labels[0]["target_y"] - 5)) if len(labels) > 1 else max(top, min(bottom, labels[0]["target_y"] - 5))
        for index, item in enumerate(labels):
            point = item["point"]
            color = RED if item["color"] == "red" else GREEN
            text_width = len(point["gene"]) * 6.5
            anchor = "end" if item["x"] + 7 + text_width > PLOT_W else "start"
            label_x = max(text_width, item["x"] - 7) if anchor == "end" else item["x"] + 7
            add_text(ops, label_x, first_y + gap * index, point["gene"], color=color,
                     size=8, anchor=anchor, weight=500)
    return ops


def svg_for_panel(ops: list[dict]) -> str:
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{WIDTH}px" height="{HEIGHT}px" viewBox="0 0 {WIDTH} {HEIGHT}">',
             f'<title>{html.escape(ops[0]["text"])}</title>',
             f'<desc>Gráfico vetorial de log2FC e FDR para o painel {html.escape(ops[0]["text"])}.</desc>']
    for op in ops:
        if op["kind"] == "line":
            dash = f' stroke-dasharray="{" ".join(map(str, op["dash"]))}"' if op["dash"] else ""
            parts.append(f'<line x1="{op["x1"]:.3f}" y1="{op["y1"]:.3f}" x2="{op["x2"]:.3f}" y2="{op["y2"]:.3f}" stroke="{op["color"]}" stroke-width="{op["width"]}"{dash}/>')
        elif op["kind"] == "rect":
            fill = op["fill"] or "none"
            parts.append(f'<rect x="{op["x"]:.3f}" y="{op["y"]:.3f}" width="{op["width"]:.3f}" height="{op["height"]:.3f}" fill="{fill}" stroke="{op["stroke"]}" stroke-width="0.8"/>')
        elif op["kind"] == "circle":
            parts.append(f'<circle cx="{op["cx"]:.3f}" cy="{op["cy"]:.3f}" r="{op["r"]:.3f}" fill="{op["fill"]}" fill-opacity="{op["opacity"]}"/>')
        elif op["kind"] == "polygon":
            pts = " ".join(f"{x:.3f},{y:.3f}" for x, y in op["points"])
            parts.append(f'<polygon points="{pts}" fill="{op["fill"]}" fill-opacity="{op["opacity"]}"/>')
        elif op["kind"] == "text":
            anchor = {"start": "start", "middle": "middle", "end": "end"}[op["anchor"]]
            transform = f' transform="rotate({op["rotation"]} {op["x"]:.3f} {op["y"]:.3f})"' if op["rotation"] else ""
            weight = "500" if op["weight"] >= 500 else "400"
            parts.append(f'<text x="{op["x"]:.3f}" y="{op["y"]:.3f}" fill="{op["color"]}" font-family="{FONT}" font-size="{op["size"]}px" font-weight="{weight}" text-anchor="{anchor}"{transform}>{html.escape(op["text"])}</text>')
    parts.append("</svg>")
    return "\n".join(parts)


def draw_ops_pdf(pdf: canvas.Canvas, ops: list[dict], scale: float, offset_x: float, offset_y: float) -> None:
    def px(x: float) -> float:
        return offset_x + x * scale

    def py(y: float) -> float:
        return offset_y + (HEIGHT - y) * scale

    for op in ops:
        if op["kind"] == "line":
            pdf.setStrokeColor(op["color"])
            pdf.setLineWidth(op["width"] * scale)
            pdf.setDash([value * scale for value in op["dash"]] if op["dash"] else [])
            pdf.line(px(op["x1"]), py(op["y1"]), px(op["x2"]), py(op["y2"]))
            pdf.setDash([])
        elif op["kind"] == "rect":
            pdf.setLineWidth(0.8 * scale)
            pdf.setStrokeColor(op["stroke"])
            if op["fill"]:
                pdf.setFillColor(op["fill"])
                pdf.rect(px(op["x"]), py(op["y"] + op["height"]), op["width"] * scale, op["height"] * scale, stroke=1, fill=1)
            else:
                pdf.rect(px(op["x"]), py(op["y"] + op["height"]), op["width"] * scale, op["height"] * scale, stroke=1, fill=0)
        elif op["kind"] == "circle":
            fill = op["fill"]
            if op["opacity"] < 1:
                fill = mix_with_white(fill, op["opacity"])
            pdf.setFillColor(fill)
            pdf.circle(px(op["cx"]), py(op["cy"]), op["r"] * scale, stroke=0, fill=1)
        elif op["kind"] == "polygon":
            fill = op["fill"] if op["opacity"] >= 1 else mix_with_white(op["fill"], op["opacity"])
            pdf.setFillColor(fill)
            path = pdf.beginPath()
            path.moveTo(px(op["points"][0][0]), py(op["points"][0][1]))
            for x, y in op["points"][1:]:
                path.lineTo(px(x), py(y))
            path.close()
            pdf.drawPath(path, stroke=0, fill=1)
        elif op["kind"] == "text":
            size = op["size"] * scale
            font = "ArialUnicode-Bold" if op["weight"] >= 500 else "ArialUnicode"
            pdf.setFont(font, size)
            pdf.setFillColor(op["color"])
            x, y = px(op["x"]), py(op["y"])
            width = stringWidth(op["text"], font, size)
            if op["anchor"] == "middle":
                x -= width / 2
            elif op["anchor"] == "end":
                x -= width
            if op["rotation"]:
                pdf.saveState()
                pdf.translate(px(op["x"]), py(op["y"]))
                pdf.rotate(90 if op["rotation"] < 0 else -90)
                tx = -width / 2 if op["anchor"] == "middle" else (-width if op["anchor"] == "end" else 0)
                pdf.drawString(tx, 0, op["text"])
                pdf.restoreState()
            else:
                pdf.drawString(x, y, op["text"])


def main() -> None:
    parser = argparse.ArgumentParser(description="Export P2 volcano panels as SVG and PDF")
    parser.add_argument("--data-dir", type=Path, required=True,
                        help="Directory containing log2foldchange_vs_T0.tsv")
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    DATA_DIR = args.data_dir
    OUT_DIR = args.output_dir
    SVG_DIR = OUT_DIR / "svg_panels"
    PDF_PATH = OUT_DIR / "volcano_log2fc_fdr_panels.pdf"
    ZIP_PATH = OUT_DIR / "volcano_panels_svg.zip"
    log_rows = read_tsv(DATA_DIR / "log2foldchange_vs_T0.tsv")
    all_y = []
    panels = []
    for key, label, xdomain in GROUPS:
        points = []
        for row in log_rows:
            fdr_text = row[f"{key}_fdr_bh"].strip()
            fdr = float(fdr_text) if fdr_text else None
            x = float(row[f"{key}_mean_log2fc"])
            points.append({"gene": row["gene"], "x": x, "fdr": fdr})
            if fdr is not None and fdr > 0:
                all_y.append(-math.log10(fdr))
        panels.append((key, label, xdomain, points))
    ycap = 3.0

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    SVG_DIR.mkdir(parents=True, exist_ok=True)
    pdf_width, pdf_height = landscape(A4)
    pdf = canvas.Canvas(str(PDF_PATH), pagesize=(pdf_width, pdf_height), pageCompression=1)
    pdf.setTitle("Volcano plots - log2FC vs T0")
    pdf.setAuthor("gRNA selection analysis")
    all_svg_paths = []
    for key, label, xdomain, points in panels:
        ops = build_panel_ops(label, xdomain, points, ycap)
        safe_key = key.lower().replace("_", "-")
        svg_path = SVG_DIR / f"volcano-{safe_key}.svg"
        svg_path.write_text(svg_for_panel(ops), encoding="utf-8")
        all_svg_paths.append(svg_path)
        scale = min((pdf_width - 48) / WIDTH, (pdf_height - 48) / HEIGHT)
        offset_x = (pdf_width - WIDTH * scale) / 2
        offset_y = (pdf_height - HEIGHT * scale) / 2
        draw_ops_pdf(pdf, ops, scale, offset_x, offset_y)
        pdf.showPage()
    pdf.save()

    with zipfile.ZipFile(ZIP_PATH, "w", compression=zipfile.ZIP_DEFLATED) as archive:
        for svg_path in all_svg_paths:
            archive.write(svg_path, arcname=svg_path.name)
    print(f"PDF: {PDF_PATH} ({len(panels)} páginas)")
    print(f"SVGs: {len(all_svg_paths)} em {SVG_DIR}")
    print(f"ZIP: {ZIP_PATH}")


if __name__ == "__main__":
    main()
