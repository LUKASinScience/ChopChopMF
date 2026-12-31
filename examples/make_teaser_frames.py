"""Make the frames of the ChopChopMF teaser (run inside ChimeraX with a graphics window, internet for the model fetch):
    runscript examples/make_teaser_frames.py <output folder>
Each scene = graphics window on the left + the real tool window on the right + a caption. Then:
    ffmpeg -framerate 8 -i <folder>/f%04d.png -vf "scale=640:-1:flags=lanczos,split[a][b];[a]palettegen=max_colors=96[p];[b][p]paletteuse" teaser.gif
"""
import os, sys
from chimerax.core.commands import run
from PIL import Image, ImageDraw, ImageFont
from Qt.QtCore import QBuffer, QIODevice

out = sys.argv[1] if len(sys.argv) > 1 else os.path.expanduser("~/teaser_frames")
os.makedirs(out, exist_ok=True)
for f in os.listdir(out):
    if f.endswith(".png"):
        os.remove(os.path.join(out, f))
W, H, CAP, GW = 800, 460, 44, 416
bi = session.toolshed.find_bundle("ChimeraX-ChopChopMF", session.logger, installed=True)
frame_no = [0]
try:
    FONT = ImageFont.truetype("/System/Library/Fonts/Helvetica.ttc", 22)
except Exception:
    FONT = ImageFont.load_default()

def grab_tool(tool):
    pm = tool.tool_window.ui_area.grab()
    buf = QBuffer(); buf.open(QIODevice.OpenModeFlag.WriteOnly); pm.save(buf, "PNG")
    import io
    return Image.open(io.BytesIO(bytes(buf.data()))).convert("RGB")

def frame(caption, tool_img, turn=0):
    if turn:
        run(session, f"turn y {turn} center #1")
    gfx = session.main_view.image(GW, GW).convert("RGB")
    im = Image.new("RGB", (W, H), (255, 255, 255))
    d = ImageDraw.Draw(im)
    im.paste(gfx, (0, CAP))
    if tool_img is not None:
        r = (W - GW - 12) / tool_img.width
        t = tool_img.resize((int(tool_img.width * r), int(tool_img.height * r)), Image.LANCZOS)
        im.paste(t, (GW + 6, CAP + max(0, (H - CAP - t.height) // 2)))
    d.rectangle([0, 0, W, CAP - 1], fill=(17, 24, 39))
    d.text((14, 9), caption, fill=(255, 255, 255), font=FONT)
    im.save(os.path.join(out, f"f{frame_no[0]:04d}.png")); frame_no[0] += 1

def scene(caption, tool_img, n=12, turn=4):
    for _ in range(n):
        frame(caption, tool_img, turn)

ICON = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "docs", "assets", "logo.png")

def title_card(n=10):
    im = Image.new("RGB", (W, H), (255, 255, 255))
    ic = Image.open(ICON).convert("RGBA"); ic.thumbnail((220, 220))
    im.paste(ic, ((W - ic.width) // 2, 70), ic)
    d = ImageDraw.Draw(im)
    big = ImageFont.truetype("/System/Library/Fonts/Helvetica.ttc", 44)
    d.text((W // 2, 320), "ChopChopMF", fill=(17, 24, 39), font=big, anchor="mm")
    d.text((W // 2, 370), "Structure analysis for UCSF ChimeraX", fill=(90, 90, 90), font=FONT, anchor="mm")
    for _ in range(n):
        im.save(os.path.join(out, f"f{frame_no[0]:04d}.png")); frame_no[0] += 1

def tool(name):
    t = bi.run_provider(session, name, session.toolbar)
    session.ui.processEvents() if hasattr(session.ui, "processEvents") else None
    return t

def fresh_egfr():
    run(session, "close session")
    run(session, "windowsize 440 440")
    run(session, "alphafold fetch P00533")
    run(session, "alphafold pae #1 uniprotId P00533")
    run(session, "view")
    run(session, "zoom 0.95")

title_card()
# 1. Crop
fresh_egfr()
t = tool("Crop Structure")
t.residue_input.setText("697-1000")
scene("Crop Structure: keep residues 697-1000 of EGFR", grab_tool(t), 8)
t.toggle_preview(); scene("Crop Structure: preview what will be deleted", grab_tool(t), 8)
t.toggle_preview() if t.preview_active else None
t.crop_structure(); run(session, "view"); run(session, "zoom 0.95")
scene("Crop Structure: ChopChop Crop", grab_tool(t), 12)
# 2. PAE domains
fresh_egfr(); run(session, "alphafold pae #1 colorDomains true")
t = tool("PAE Analysis"); scene("PAE Analysis: pseudo-rigid domains from the PAE matrix", grab_tool(t), 14)
# 3. Investigate
fresh_egfr(); run(session, "chopchop domains #1"); run(session, "chopchop disulfides #1")
t = tool("Investigate"); scene("Investigate: one board for all annotations and scores", grab_tool(t), 12)
# 4. Kinome
fresh_egfr(); run(session, "chopchop kinome #1")
t = tool("Phospho Sites"); scene("Phospho Sites + AlphaFold Kinome", grab_tool(t), 14)
# 5. Structure Compare (hemoglobin chains A and C)
run(session, "close session"); run(session, "windowsize 440 440"); run(session, "open 4hhb"); run(session, "color #1 bychain"); run(session, "view")
run(session, "chopchop asymmetry #1 A C")
t = tool("Structure Compare"); scene("Structure Compare and chain asymmetry (PDB 4hhb)", grab_tool(t), 12)
# 6. PDBePISA
run(session, "close session"); run(session, "windowsize 440 440"); run(session, "open 4hhb"); run(session, "color #1 bychain"); run(session, "view")
t = tool("PDBePISA"); scene("PDBePISA: interface residues from the PISA XML", grab_tool(t), 12)
# 7. Foldseek
fresh_egfr()
t = tool("Foldseek Analysis"); scene("Foldseek Analysis: structural search from ChimeraX", grab_tool(t), 12)
title_card()
session.logger.info(f"teaser frames: {frame_no[0]} in {out}")
