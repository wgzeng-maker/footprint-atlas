"""Small accessible SVG primitives shared by the Atlas command-line views."""

from html import escape

INK = "#102d45"
MUTED = "#445f74"
TEAL = "#00746b"
OCHRE = "#9b470b"
PALE = "#d7e0e6"
WIDTH = 1120


class Figure:
    def __init__(self, height, title, description):
        self.svg = [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{WIDTH}" height="{height}" '
            f'viewBox="0 0 {WIDTH} {height}" role="img" aria-labelledby="title desc">',
            f'<title id="title">{escape(title)}</title>',
            f'<desc id="desc">{escape(description)}</desc>',
            '<g font-family="Arial, Helvetica, sans-serif">',
        ]
        self.rect(1, 1, WIDTH - 2, height - 2, "#f7fafc", 16, PALE)

    def rect(self, x, y, w, h, color, radius=0, border="none"):
        self.svg.append(
            f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{color}" '
            f'rx="{radius}" stroke="{border}" stroke-width="1.5"/>'
        )

    def text(self, x, y, value, size=19, color=INK, weight=400, align="start"):
        self.svg.append(
            f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" font-weight="{weight}" '
            f'text-anchor="{align}">{escape(str(value))}</text>'
        )

    def line(self, x, y, end, color=PALE, weight=2, dash="none"):
        self.svg.append(
            f'<path d="M{x} {y} H{end}" stroke="{color}" stroke-width="{weight}" '
            f'stroke-dasharray="{dash}" stroke-linecap="round"/>'
        )

    def dot(self, x, y, protected):
        fill = TEAL if protected else "#ffffff"
        stroke = TEAL if protected else INK
        self.svg.append(
            f'<circle cx="{x}" cy="{y}" r="9" stroke="{stroke}" stroke-width="3" fill="{fill}"/>'
        )

    def render(self):
        return "\n".join(self.svg + ["</g>", "</svg>", ""])
