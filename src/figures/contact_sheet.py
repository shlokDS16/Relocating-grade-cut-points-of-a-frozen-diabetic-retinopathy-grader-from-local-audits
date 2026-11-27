"""Contact sheet and greyscale copies of all figures (figures/_contact_sheet.png, figures/_<name>_grey.png)."""
from pathlib import Path
from PIL import Image, ImageOps
F = Path(__file__).resolve().parents[2] / "figures"
names = sorted(p for p in F.glob("fig*.png"))
ths = []
for p in names:
    im = Image.open(p).convert("RGB")
    ImageOps.grayscale(im).save(F / ("_" + p.stem + "_grey.png"))
    im.thumbnail((700, 520)); ths.append((p.stem, im))
cols = 3; rows = (len(ths) + cols - 1) // cols
sheet = Image.new("RGB", (cols * 720, rows * 540), "white")
from PIL import ImageDraw
d = ImageDraw.Draw(sheet)
for i, (n, im) in enumerate(ths):
    x, y = (i % cols) * 720 + 10, (i // cols) * 540 + 16
    d.text((x, y - 12), n, fill="black"); sheet.paste(im, (x, y))
sheet.save(F / "_contact_sheet.png"); print(len(ths), "figures")
