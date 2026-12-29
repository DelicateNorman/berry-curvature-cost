"""Draw the square-lattice cell, its translated copies and parallel levels."""

from math import cos, pi, sin, sqrt
from pathlib import Path


def levels(q):
    ha = cos(pi / 12) / 2 - q
    hb = 1 / sqrt(2) - q
    phi = [(k * pi / 12) for k in (-7, -3, 1, 5, 9, 13)]
    lines = [(cos(t), sin(t), h) for t, h in zip(phi, [ha, hb, ha, ha, hb, ha])]
    if q >= sin(pi / 12):
        lines = [lines[i] for i in (0, 2, 3, 5)]
    out = []
    for i, (a, b, c) in enumerate(lines):
        d, e, f = lines[i - 1]
        out.append(
            ((c * e - b * f) / (a * e - b * d), (a * f - c * d) / (a * e - b * d))
        )
    return out


def render():
    paper = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="960" height="445" viewBox="0 0 960 445">',
        '<defs><clipPath id="box"><rect width="460" height="392" rx="12"/></clipPath></defs>',
        '<rect width="460" height="392" rx="12" fill="#f2f7f8"/><rect x="500" width="460" height="392" rx="12" fill="#f2f7f8"/>',
    ]

    def draw(x, y, scale, points, stroke, fill="none", weight=2):
        coords = " ".join(f"{x + scale * u:.3f},{y - scale * v:.3f}" for u, v in points)
        paper.append(
            f'<polygon points="{coords}" stroke="{stroke}" stroke-width="{weight}" fill="{fill}" stroke-linejoin="round"/>'
        )

    paper.append('<g clip-path="url(#box)">')
    for i in range(-1, 2):
        for j in range(-1, 2):
            draw(230 + i * 245, 196 - j * 245, 245, levels(0), "#79919b")
    draw(230, 196, 245, levels(0), "#056457", "#d0eee6", 4)
    paper.append(
        '<rect x="107.5" y="73.5" width="245" height="245" stroke="#162f4c" fill="none" stroke-width="2" stroke-dasharray="6,6"/>'
    )
    paper.append("</g>")
    draw(730, 196, 300, levels(0), "#056457", "#e2f1ee", 4)
    for q in (0.065, 0.13, 0.195, 0.32, 0.38, 0.44):
        draw(730, 196, 300, levels(q), "#729b9b")
    draw(730, 196, 300, levels(sin(pi / 12)), "#b45628", "none", 4)
    for x, label in (
        (230, "Fundamental cell and square lattice"),
        (730, "Inner levels and loss of two sides"),
    ):
        paper.append(
            f'<text x="{x}" y="428" text-anchor="middle" fill="#162f4c" font-family="DejaVu Sans" font-size="20">{label}</text>'
        )
    paper.append("</svg>")
    Path("levels.svg").write_text("\n".join(paper) + "\n")


if __name__ == "__main__":
    render()
