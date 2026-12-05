"""Build images/covers-wall.jpg, one image with the cover of every book, and
images/covers/<book>.jpg, a 3:4 thumbnail of each cover for the READMEs'
cover gallery, so that every cover there has the same size.

The books are taken in the order of the results table in README.md. A book
with no printed cover (the free online books) gets a plain title card,
written to books/<book>/cover.jpg once and kept from then on. A book whose
only image is a landscape banner (books/<book>/banner.jpg) gets the banner at
the top of its title card.

    python tools/cover_wall.py
"""

from __future__ import annotations

import re
import textwrap
from pathlib import Path

from PIL import Image, ImageDraw, ImageFilter, ImageFont

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "images" / "covers-wall.jpg"
THUMBS = ROOT / "images" / "covers"
THUMB_W, THUMB_H = 180, 240
FONT = "/System/Library/Fonts/Avenir Next.ttc"

# Title cards for books with no printed cover: (title, authors, background).
TITLE_CARDS = {
    "colonescu-poe-with-r": (
        "Principles of Econometrics with R",
        "Constantin Colonescu",
        (31, 58, 96),
    ),
    "barrett-causal-inference-in-r": (
        "Causal Inference in R",
        "Malcolm Barrett, Lucy D'Agostino McGowan, Travis Gerke",
        (122, 45, 52),
    ),
    "facure-brave-and-true": (
        "Causal Inference for the Brave and True",
        "Matheus Facure",
        (40, 36, 34),
    ),
    "turrell-coding-for-economists": (
        "Coding for Economists",
        "Arthur Turrell",
        (38, 44, 58),
    ),
}

COLS, CELL_W, CELL_H, GAP, PAD = 7, 210, 280, 14, 28


def font(size: int, index: int) -> ImageFont.FreeTypeFont:
    # Avenir Next.ttc: 0 Bold, 7 Regular.
    return ImageFont.truetype(FONT, size, index=index)


def title_card(path: Path, title: str, authors: str, bg: tuple[int, int, int]) -> None:
    w, h = 400, 500
    img = Image.new("RGB", (w, h), bg)
    d = ImageDraw.Draw(img)
    d.rectangle([0, 0, w, 14], fill=(240, 130, 40))
    y, size = 70, 40
    banner = path.with_name("banner.jpg")
    if banner.exists():
        b = Image.open(banner).convert("RGB")
        b = b.resize((w, round(b.height * w / b.width)), Image.LANCZOS)
        img.paste(b, (0, 14))
        y, size = 14 + b.height + 28, 34
    for line in textwrap.wrap(title, 16 if size == 40 else 19):
        d.text((36, y), line, font=font(size, 0), fill="white")
        y += size + 10
    y += 20
    for line in textwrap.wrap(authors, 28):
        d.text((36, y), line, font=font(21, 7), fill=(225, 230, 238))
        y += 30
    d.text((36, max(h - 60, y + 6)), "Free online book", font=font(19, 7), fill=(200, 208, 220))
    img.save(path, quality=90)


def book_order() -> list[str]:
    text = (ROOT / "README.md").read_text(encoding="utf-8")
    table = text.split("## 复现结果", 1)[1].split("\n## ", 1)[0]
    return list(dict.fromkeys(re.findall(r"books/([a-z0-9-]+)/", table)))


def fit(img: Image.Image, w: int = CELL_W, h: int = CELL_H) -> Image.Image:
    """Scale and centre-crop to w x h, as CSS object-fit: cover does."""
    scale = max(w / img.width, h / img.height)
    img = img.resize((round(img.width * scale), round(img.height * scale)), Image.LANCZOS)
    left, top = (img.width - w) // 2, (img.height - h) // 2
    return img.crop((left, top, left + w, top + h))


def main() -> None:
    books = book_order()
    for book, (title, authors, bg) in TITLE_CARDS.items():
        path = ROOT / "books" / book / "cover.jpg"
        if not path.exists():
            title_card(path, title, authors, bg)

    rows = -(-len(books) // COLS)
    W = 2 * PAD + COLS * CELL_W + (COLS - 1) * GAP
    H = 2 * PAD + rows * CELL_H + (rows - 1) * GAP
    wall = Image.new("RGB", (W, H), (246, 246, 243))
    shadow = Image.new("L", (W, H), 0)
    mask = Image.new("L", (CELL_W, CELL_H), 0)
    ImageDraw.Draw(mask).rounded_rectangle([0, 0, CELL_W - 1, CELL_H - 1], 8, fill=255)

    spots = []
    for i, book in enumerate(books):
        x = PAD + (i % COLS) * (CELL_W + GAP)
        y = PAD + (i // COLS) * (CELL_H + GAP)
        ImageDraw.Draw(shadow).rounded_rectangle(
            [x, y + 4, x + CELL_W, y + CELL_H + 4], 8, fill=90
        )
        spots.append((book, x, y))
    shadow = shadow.filter(ImageFilter.GaussianBlur(6))
    wall.paste((40, 44, 52), mask=shadow)

    THUMBS.mkdir(exist_ok=True)
    for old in set(THUMBS.glob("*.jpg")) - {THUMBS / f"{b}.jpg" for b in books}:
        old.unlink()
    for book, x, y in spots:
        cover = Image.open(ROOT / "books" / book / "cover.jpg").convert("RGB")
        wall.paste(fit(cover), (x, y), mask)
        fit(cover, THUMB_W, THUMB_H).save(THUMBS / f"{book}.jpg", quality=85, optimize=True)

    wall.save(OUT, quality=85, optimize=True, progressive=True)
    print(f"{len(books)} covers -> {OUT.relative_to(ROOT)} ({W}x{H}) and {THUMBS.relative_to(ROOT)}/")


if __name__ == "__main__":
    main()
