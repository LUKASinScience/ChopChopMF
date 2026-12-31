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

ICONS = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src", "icons")
CUR_ICON = [None]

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
    x = 14
    if CUR_ICON[0]:
        ic = Image.open(os.path.join(ICONS, CUR_ICON[0])).convert("RGBA"); ic.thumbnail((34, 34))
        d.rectangle([8, 4, 48, 40], fill=(255, 255, 255)); im.paste(ic, (11, 5), ic); x = 58
    d.text((x, 9), caption, fill=(255, 255, 255), font=FONT)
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
    run(session, "close session"); run(session, "graphics silhouettes false"); run(session, "lighting default")
    run(session, "windowsize 440 440")
    run(session, "alphafold fetch P00533")
    run(session, "alphafold pae #1 uniprotId P00533")
    run(session, "view")
    run(session, "zoom 0.95")

title_card()

def run_scene(icon, caption, setup, tool_name, n=7, after=None):
    CUR_ICON[0] = icon
    try:
        setup()
        t = tool(tool_name)
        if after:
            after(t)
        scene(caption, grab_tool(t), n)
    except Exception as e:
        session.logger.warning(f"scene '{caption}' skipped: {e}")

def egfr(): fresh_egfr()
def hb():
    run(session, "close session"); run(session, "graphics silhouettes false"); run(session, "lighting default"); run(session, "windowsize 440 440"); run(session, "open 4hhb")
    run(session, "color #1 bychain"); run(session, "view")
def egfr_cmds(*cmds):
    def f():
        fresh_egfr()
        for c in cmds: run(session, c)
    return f

def align_setup():
    run(session, "close session"); run(session, "graphics silhouettes false"); run(session, "lighting default"); run(session, "windowsize 440 440"); run(session, "open 1m17")
    run(session, "view")
def align_after(t):
    t.text1.setText("P00533"); t.align(); run(session, "view")
def crop_after(t):
    t.residue_input.setText("697-1000"); t.crop_structure(); run(session, "view"); run(session, "zoom 0.95")

# 1 Alignment
run_scene("ChopAlignIcon.png", "1 Alignment - Sequence: align a UniProt ID, colour conservation", align_setup, "Sequence", 12, align_after)
run_scene("ChopMissenseIcon.png", "1 Alignment - Missense: AlphaMissense pathogenicity on the model", egfr, "Missense")
# 2 Fetch
run_scene("ChopGetMissense.png", "2 Fetch - AlphaMissense: hotspot data by UniProt ID", egfr, "AlphaMissense")
run_scene("AlphaFoldIconChop.png", "2 Fetch - AlphaFold2: model and confidence from the AlphaFold DB", egfr, "AlphaFold2")
# 3 Modify
run_scene("crop.png", "3 Modify - Crop Structure: keep residues 697-1000", egfr, "Crop Structure", 12, crop_after)
run_scene("copyicon.png", "3 Modify - Duplicate Structure: copy a model", egfr, "Duplicate Structure")
# 4 Analyze
run_scene("pae_icon.png", "4 Analyze - PAE Analysis: pseudo-rigid domains", egfr_cmds("alphafold pae #1 colorDomains true"), "PAE Analysis")
run_scene("pisa.png", "4 Analyze - PDBePISA: interfaces from the PISA XML (4hhb)", hb, "PDBePISA")
run_scene("foldseeklogo.png", "4 Analyze - Foldseek: structural search from ChimeraX", egfr, "Foldseek Analysis")
run_scene("investigate.png", "4 Analyze - Investigate: one board for annotations and scores", egfr_cmds("chopchop domains #1", "chopchop disulfides #1"), "Investigate")
run_scene("batch_analysis.png", "4 Analyze - Batch Analysis: many structures, one table", egfr, "Batch Analysis")
run_scene("structure_compare_icon.png", "4 Analyze - Structure Compare: chain asymmetry (4hhb)", lambda: (hb(), run(session, "chopchop asymmetry #1 A C")), "Structure Compare")
# 5 Cell biology
run_scene("phospho_icon.png", "5 Cell Biology - Phospho Sites + AlphaFold Kinome", egfr_cmds("chopchop kinome #1"), "Phospho Sites")
run_scene("signal_icon.png", "5 Cell Biology - Signal Peptide", egfr_cmds("chopchop signalpeptide #1"), "Signal Peptide")
run_scene("tm_helix_icon.png", "5 Cell Biology - TM Helix", egfr_cmds("chopchop tmhelix #1"), "TM Helix")
run_scene("glyco_disulfide_icon.png", "5 Cell Biology - Glyco and Disulfide", egfr_cmds("chopchop glycosites #1", "chopchop disulfides #1"), "Glyco and Disulfide")
# 6 Setup
run_scene("setup_icon.png", "6 Setup - Download folder and options", egfr, "Setup")
CUR_ICON[0] = None
title_card()
session.logger.info(f"teaser frames: {frame_no[0]} in {out}")
