"""Draw Ori's app icon: the wordmark's ring as a plasmid, in Ori's colours.

A cream rounded tile (--surface, #fbfaf7) carrying a ring in the accent green
(--accent, #17604a) with one feature arc in the lighter green (#5fae8f) and
an arrowhead on its end, the way the map draws a forward feature. Drawn at
1024 px and scaled down, so the small sizes stay crisp.

    uv run --no-project --with pillow python tools/make_icon.py

Writes ori-app/icons/ori.png (512 px, for the window and taskbar) and
ori-app/icons/ori.ico (16-256 px, for the executable and the installer).
"""
import math
import os
from PIL import Image, ImageDraw

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "ori-app", "icons"))

S = 1024
CREAM, ACCENT, FEATURE = (251, 250, 247, 255), (23, 96, 74, 255), (95, 174, 143, 255)


def draw():
    im = Image.new("RGBA", (S, S), (0, 0, 0, 0))
    d = ImageDraw.Draw(im)
    pad = 40
    d.rounded_rectangle([pad, pad, S - pad, S - pad], radius=200, fill=CREAM)

    # The feature sits on top of the ring, so the ring is drawn a little below
    # the tile's centre to balance the pair.
    cx, cy, r, w = S / 2, S / 2 + 34, 262, 60  # centre, ring radius, ring width
    d.ellipse([cx - r, cy - r, cx + r, cy + r], outline=ACCENT, width=w)

    # A feature on the outside of the ring, clockwise over the top.
    fr, fw = r + 86, 64
    start, end = -150, -14  # degrees; 0 is 3 o'clock, negative is up
    d.arc([cx - fr, cy - fr, cx + fr, cy + fr], start=start, end=end, fill=FEATURE, width=fw)
    # Its arrowhead, pointing along the ring at the end of the arc.
    a = math.radians(end)
    tip = a + math.radians(13)  # the point, a little further round the ring
    flare = 24                  # how far the head's base sticks out past the arc

    def at(radius, angle):
        return (cx + radius * math.cos(angle), cy + radius * math.sin(angle))
    d.polygon([at(fr - fw / 2 - flare, a), at(fr + fw / 2 + flare, a), at(fr, tip)], fill=FEATURE)
    return im


def main():
    os.makedirs(OUT, exist_ok=True)
    big = draw()
    big.resize((512, 512), Image.LANCZOS).save(os.path.join(OUT, "ori.png"))
    sizes = [(n, n) for n in (16, 24, 32, 48, 64, 128, 256)]
    big.resize((256, 256), Image.LANCZOS).save(os.path.join(OUT, "ori.ico"), sizes=sizes)
    print("wrote", os.path.join(OUT, "ori.png"), "and ori.ico")


if __name__ == "__main__":
    main()
