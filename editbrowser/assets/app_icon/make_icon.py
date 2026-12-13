"""EditBrowser app icon (F4, Dec 13 2026): the gene editing view, with blue exons (#3f7fbf, the app's gene blue) and white plus-strand chevrons (none under the cursor),
a teal intron with its two edge handles, the drag cursor on the right handle, and two
split reads (blunt at the splice sites). Needs F4_src.svg next to it: python3 make_icon.py"""
import io, os, re
import cairosvg
from PIL import Image
here = os.path.dirname(os.path.abspath(__file__))
big = open(os.path.join(here, "F4_src.svg")).read()
# 16/32 px: drop the thin white strand chevrons, which only blur at that size
small = re.sub(r'<path d="[^"]*" fill="none" stroke="#ffffff" stroke-width="6"[^>]*/>', "", big)
os.makedirs("app_icon", exist_ok=True)
open("app_icon/editbrowser.svg", "w").write(big)
open("app_icon/editbrowser_small.svg", "w").write(small)
open("app_icon/editbrowser_full.svg", "w").write(big)
def png(svg, px):
    return Image.open(io.BytesIO(cairosvg.svg2png(bytestring=svg.encode(), output_width=px, output_height=px))).convert("RGBA")
for px in (16, 32, 64, 128, 256, 512, 1024):
    png(small if px <= 32 else big, px).save(f"app_icon/editbrowser_{px}.png")
master = png(big, 1024)
master.save("app_icon/editbrowser.icns", append_images=[png(small, 16), png(small, 32), png(big, 64), png(big, 128), png(big, 256), png(big, 512)])
def tight(svg, px):  # Windows .ico: the tile without the macOS margin
    return png(svg, 1024).crop((92, 92, 932, 932)).resize((px, px), Image.LANCZOS)
ico = [tight(small if p <= 32 else big, p) for p in (16, 24, 32, 48, 64, 128, 256)]
ico[-1].save("app_icon/editbrowser.ico", sizes=[(i.width, i.height) for i in ico], append_images=ico[:-1])
