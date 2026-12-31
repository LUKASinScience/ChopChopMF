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
    imgs = [] if tool_img is None else (tool_img if isinstance(tool_img, list) else [tool_img])
    if imgs:
        pw, ph = W - GW - 12, H - CAP - 6
        rs = [pw / i.width for i in imgs]
        tot = sum(i.height * r for i, r in zip(imgs, rs)) + 4 * (len(imgs) - 1)
        k = min(1.0, ph / tot)
        y = CAP + 3
        for i, r in zip(imgs, rs):
            t = i.resize((max(1, int(i.width * r * k)), max(1, int(i.height * r * k))), Image.LANCZOS)
            im.paste(t, (GW + 6 + (pw - t.width) // 2, y)); y += t.height + 4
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


from Qt.QtWidgets import QApplication

def pump(n=3):
    for _ in range(n):
        QApplication.processEvents()

def grab_widget(w):
    pm = w.grab()
    buf = QBuffer(); buf.open(QIODevice.OpenModeFlag.WriteOnly); pm.save(buf, "PNG")
    import io
    return Image.open(io.BytesIO(bytes(buf.data()))).convert("RGB")

def latest_tool(sub):
    for t in reversed(list(session.tools.list())):
        if sub.lower() in (getattr(t, "display_name", "") or "").lower():
            return t

def top_dialog():
    from Qt.QtWidgets import QDialog
    ds = [w for w in QApplication.topLevelWidgets() if isinstance(w, QDialog) and w.isVisible()]
    return ds[-1] if ds else None

def hold(session_widgets):
    """Pump events and grab the widgets that session_widgets() returns."""
    pump()
    return [grab_widget(w) for w in session_widgets() if w is not None]

def beat(caption, widgets, n=8, turn=4):
    try:
        imgs = hold(widgets)
    except Exception as e:
        session.logger.warning(f"grab failed for '{caption}': {e}"); imgs = []
    scene(caption, imgs, n, turn)

SKIPPED = []
def safe(label, fn):
    try:
        fn()
    except Exception as e:
        import traceback
        SKIPPED.append(label); session.logger.warning(f"beat '{label}' skipped: {e}\n{traceback.format_exc()[-400:]}")

def ui(t): return t.tool_window.ui_area
def fit(t, w=430, h=560):
    tw = t.tool_window
    tw.floating = True; pump()
    tw._dock_widget.resize(w, h); pump()
    return t

def tool(name):
    t = bi.run_provider(session, name, session.toolbar); fit(t); return t
def reset():
    run(session, "close session"); run(session, "set bgColor white"); run(session, "graphics silhouettes false"); run(session, "lighting default"); run(session, "windowsize 440 440")
def settle(): pump(5); run(session, "wait 1")

HERE = os.path.dirname(os.path.abspath(__file__))
PISA_CSV = os.path.join(HERE, "..", "tests", "data", "pisa_4hhb_interface1.csv")
MOUSE_EGFR = "Q01279"

title_card()

# ---------- 1 Alignment ----------
def sc_sequence():
    CUR_ICON[0] = "ChopAlignIcon.png"
    reset(); run(session, "open 1m17"); run(session, "view")
    t = tool("Sequence")
    beat("1 Alignment - Sequence: open the kinase domain 1m17", lambda: [ui(t)], 8)
    t.text1.setText("P00533"); pump()
    beat("1 Alignment - Sequence: enter the UniProt ID P00533 (EGFR)", lambda: [ui(t)], 8)
    t.align(); run(session, "view"); settle()
    names = [getattr(x, "display_name", None) for x in session.tools.list()]
    session.logger.info("tools after align: " + str(names))
    sv = [x for x in session.tools.list() if "sequence viewer" in (getattr(x, "display_name", "") or "").lower() or "alignment" in (getattr(x, "display_name", "") or "").lower()]
    if sv: fit(sv[-1], 560, 220)
    beat("1 Alignment - Sequence: MUSCLE alignment, conserved residues coloured", lambda: [ui(sv[-1]) if sv else None, ui(t)], 14)
safe("sequence", sc_sequence)

def sc_missense():
    CUR_ICON[0] = "ChopMissenseIcon.png"
    reset(); run(session, f"alphafold fetch {MOUSE_EGFR}"); run(session, "view"); run(session, "zoom 0.95")
    t = tool("Missense")
    beat("1 Alignment - Missense: a mouse model (Egfr, AlphaFold DB)", lambda: [ui(t)], 8)
    t.uniprot_input.setText("P00533"); pump()
    beat("1 Alignment - Missense: align to the human ortholog P00533", lambda: [ui(t)], 8)
    t.fetch_align_and_color(); settle()
    beat("1 Alignment - Missense: AlphaMissense scores on conserved residues (rest yellow)", lambda: [ui(t)], 14)
safe("missense", sc_missense)

# ---------- 2 Fetch ----------
def sc_alphafold():
    CUR_ICON[0] = "AlphaFoldIconChop.png"
    reset()
    t = tool("AlphaFold2")
    beat("2 Fetch - AlphaFold2: no model yet", lambda: [ui(t)], 6, 0)
    run(session, "alphafold fetch P00533"); run(session, "view"); run(session, "zoom 0.95"); t._refresh_model_list(); settle()
    beat("2 Fetch - alphafold fetch P00533: EGFR from the AlphaFold DB", lambda: [ui(t)], 8)
    run(session, "alphafold pae #1 uniprotId P00533"); settle()
    beat("2 Fetch - AlphaFold2: coloured by pLDDT, PAE loaded", lambda: [ui(t)], 10)
safe("alphafold", sc_alphafold)

def sc_alphamissense():
    CUR_ICON[0] = "ChopGetMissense.png"
    reset(); run(session, "alphafold fetch P00533"); run(session, "view"); run(session, "zoom 0.95")
    t = tool("AlphaMissense"); t._refresh_model_list()
    t.uniprot_input.setText("P00533"); pump()
    beat("2 Fetch - AlphaMissense: UniProt ID P00533 for the open model", lambda: [ui(t)], 8)
    t.run_script(); settle()
    beat("2 Fetch - AlphaMissense: pathogenicity scores coloured on EGFR", lambda: [ui(t)], 14)
safe("alphamissense", sc_alphamissense)

# ---------- 3 Modify ----------
def sc_crop():
    CUR_ICON[0] = "crop.png"
    reset(); run(session, "alphafold fetch P00533"); run(session, "view"); run(session, "zoom 0.95")
    t = tool("Crop Structure"); t._refresh_crop_models(); pump()
    beat("3 Modify - Crop Structure: full EGFR model, 1210 residues", lambda: [ui(t)], 8)
    t.residue_input.setText("697-1000"); pump()
    beat("3 Modify - Crop Structure: keep residues 697-1000 (kinase domain)", lambda: [ui(t)], 8)
    t.toggle_preview(); pump()
    beat("3 Modify - Hide Deletion Preview: what would be removed disappears", lambda: [ui(t)], 12)
    t.toggle_preview(); pump()
    t.crop_structure(); run(session, "view"); run(session, "zoom 0.95"); settle()
    beat("3 Modify - ChopChop Crop: only the kinase domain is left", lambda: [ui(t)], 14)
    u = bi.run_provider(session, "Undo", session.toolbar); settle()
    beat("6 Undo - one click brings the removed residues back", lambda: [], 12)
safe("crop", sc_crop)

def sc_duplicate():
    CUR_ICON[0] = "copyicon.png"
    reset(); run(session, "open 1m17"); run(session, "view")
    t = tool("Duplicate Structure")
    beat("3 Modify - Duplicate Structure: copy a model to keep the original", lambda: [ui(t)], 8)
    run(session, "combine #1 modelId 2 name copy"); run(session, "color #2 orange target c"); run(session, "move x 20 models #2"); run(session, "view"); settle()
    beat("3 Modify - Duplicate Structure: the copy (orange) next to the original", lambda: [ui(t)], 10)
safe("duplicate", sc_duplicate)

# ---------- 4 Analyze ----------
def sc_pae():
    CUR_ICON[0] = "pae_icon.png"
    reset(); run(session, "alphafold fetch P00533"); run(session, "alphafold pae #1 uniprotId P00533"); run(session, "view"); run(session, "zoom 0.95")
    t = tool("PAE Analysis")
    beat("4 Analyze - PAE Analysis: a predicted model with its PAE matrix", lambda: [ui(t)], 8)
    run(session, "alphafold pae #1 colorDomains true"); settle()
    beat("4 Analyze - PAE Analysis: pseudo-rigid domains coloured on the model", lambda: [ui(t)], 12)
safe("pae", sc_pae)

def sc_pisa():
    CUR_ICON[0] = "pisa.png"
    reset(); run(session, "open 4hhb"); run(session, "color #1 bychain"); run(session, "view")
    t = tool("PDBePISA")
    beat("4 Analyze - PDBePISA: hemoglobin 4hhb and the PISA interface table (CSV)", lambda: [ui(t)], 8)
    res, defattr = t.parse_pdbepisa_xml(PISA_CSV)
    t.run_chimerax_commands(t.generate_commands(res, "1")); settle()
    beat("4 Analyze - PDBePISA: interface residues D/C selected and coloured", lambda: [ui(t)], 14)
    run(session, "select clear")
    from chimerax.chopchop_mf.pdbepisa import read_pisa_residues
    t.dg_xml_data["interface1.csv"] = read_pisa_residues(PISA_CSV); t.dg_xml_paths["interface1.csv"] = PISA_CSV
    t.dg_selector.addItem("interface1.csv"); t.active_dg_file = "interface1.csv"; t.dg_selector.setCurrentText("interface1.csv")
    t.tabs.setCurrentIndex(1); pump()
    beat("4 Analyze - PDBePISA dG: load the interface CSV", lambda: [ui(t)], 8)
    t.apply_dg_coloring(); settle()
    beat("4 Analyze - PDBePISA dG: stabilising and destabilising residues coloured", lambda: [ui(t)], 14)
safe("pisa", sc_pisa)

def sc_foldseek():
    CUR_ICON[0] = "foldseeklogo.png"
    reset(); run(session, "open 4hhb"); run(session, "view")
    t = tool("Foldseek Analysis"); t._refresh_model_list(); pump()
    beat("4 Analyze - Foldseek: pick model and chain, then search", lambda: [ui(t)], 8)
    t._run_foldseek()
    import time
    t0 = time.time()
    while time.time() - t0 < 480:
        run(session, "wait 5"); pump()  # frames drive the search polling; takes about 3-4 minutes
        if any((getattr(x, "display_name", "") or "") == "Similar Structures" for x in session.tools.list()):
            break
    time.sleep(3); pump(); settle()
    session.logger.info("tools after foldseek: " + str([getattr(x, "display_name", None) for x in session.tools.list()]))
    ft = [fit(x, 560, 460) for x in session.tools.list() if (getattr(x, "display_name", "") or "") == "Similar Structures"]
    beat("4 Analyze - Foldseek: structurally similar hits from the PDB", lambda: [ui(ft[-1])] if ft else [ui(t)], 14)
safe("foldseek", sc_foldseek)

def sc_investigate():
    CUR_ICON[0] = "investigate.png"
    reset(); run(session, "alphafold fetch P00533"); run(session, "view"); run(session, "zoom 0.95")
    run(session, "alphafold pae #1 uniprotId P00533"); run(session, "chopchop domains #1"); run(session, "chopchop disulfides #1"); run(session, "chopchop signalpeptide #1")
    t = tool("Investigate"); pump()
    beat("4 Analyze - Investigate: one board for everything computed on EGFR", lambda: [ui(t)], 8)
    run(session, "select #1:31"); settle()
    beat("4 Analyze - Investigate: Ctrl+click a residue for its dossier", lambda: [ui(t)], 10)
    t._open_chart_window(); settle()
    d = top_dialog()
    if d: d.resize(900, 520); pump(); run(session, "wait 2"); pump()
    beat("4 Analyze - Investigate: the Chart lists every residue and every value", lambda: [top_dialog()], 14, 0)
    d = top_dialog()
    if d: d.close()
safe("investigate", sc_investigate)

def sc_batch():
    CUR_ICON[0] = "batch_analysis.png"
    reset(); run(session, "open 4hhb"); run(session, "view")
    t = tool("Batch Analysis")
    beat("4 Analyze - Batch Analysis: interface scores for many models, one table", lambda: [ui(t)], 12)
safe("batch", sc_batch)

def sc_compare():
    CUR_ICON[0] = "structure_compare_icon.png"
    reset(); run(session, "open 4hhb"); run(session, "open 1a3n"); run(session, "color #1 tan target c"); run(session, "color #2 hotpink target c"); run(session, "view")
    t = tool("Structure Compare"); t._refresh_model_lists(); pump()
    beat("4 Analyze - Structure Compare: two hemoglobin models (4hhb, 1a3n)", lambda: [ui(t)], 8)
    t._run(); settle()
    beat("4 Analyze - Structure Compare: superposed, RMSD reported", lambda: [ui(t)], 10)
    t._show_results(); settle()
    beat("4 Analyze - Structure Compare: per-residue deviations", lambda: [top_dialog(), ui(t)], 12)
    d = top_dialog()
    if d: d.close()
safe("compare", sc_compare)

# ---------- 5 Cell Biology ----------
def sc_phospho():
    CUR_ICON[0] = "phospho_icon.png"
    reset(); run(session, "alphafold fetch P00533"); run(session, "view"); run(session, "zoom 0.95")
    t = tool("Phospho Sites"); t._refresh_chain_list(); pump()
    beat("5 Cell Biology - Phospho Sites: find Ser/Thr/Tyr sites with motifs", lambda: [ui(t)], 8)
    t._run(); settle()
    beat("5 Cell Biology - Phospho Sites: sites marked on the structure", lambda: [ui(t)], 10)
    t._show_results(); settle()
    beat("5 Cell Biology - Phospho Sites: table of predicted sites", lambda: [top_dialog(), ui(t)], 10, 0)
    d = top_dialog()
    if d: d.close()
    t._fetch_kinome(); run(session, "wait 8"); settle()
    t._show_worm(); settle()
    beat("5 Cell Biology - AlphaFold Kinome: worm plot, thickness = trust score", lambda: [ui(t)], 14)
safe("phospho", sc_phospho)

def sc_cell(icon, name, runner, caption, afid="P00533", results=True):
    def f():
        CUR_ICON[0] = icon
        reset(); run(session, f"alphafold fetch {afid}"); run(session, "view"); run(session, "zoom 0.95")
        t = tool(name)
        beat(f"5 Cell Biology - {name}: open the tool on a model", lambda: [ui(t)], 7)
        runner(t); settle()
        beat(f"5 Cell Biology - {caption}", lambda: [ui(t)], 12)
        if results:
            t._show_results(); settle()
            beat(f"5 Cell Biology - {name}: results table", lambda: [top_dialog(), ui(t)], 10, 0)
            d = top_dialog()
            if d: d.close()
    return f
safe("signal", sc_cell("signal_icon.png", "Signal Peptide", lambda t: t._run(), "Signal Peptide: N-terminal signal peptide marked"))
safe("tm", sc_cell("tm_helix_icon.png", "TM Helix", lambda t: t._run(), "TM Helix: transmembrane helices highlighted", "P07550"))
def glyco_run(t):
    t._run_glyco(); pump()
def glyco_run2(t):
    glyco_run(t); t._run_disulfides()
safe("glyco", sc_cell("glyco_disulfide_icon.png", "Glyco and Disulfide", glyco_run2, "Glyco and Disulfide: N-glycosylation sequons and disulfide candidates", results=False))

# ---------- 6 Setup ----------
def sc_setup():
    CUR_ICON[0] = "setup_icon.png"
    reset(); run(session, "alphafold fetch P00533"); run(session, "view"); run(session, "zoom 0.95")
    t = tool("Setup")
    beat("7 Setup - download, export and session folders in one place", lambda: [ui(t)], 10)
safe("setup", sc_setup)

CUR_ICON[0] = None
title_card()
session.logger.info(f"teaser frames: {frame_no[0]} in {out}; skipped beats: {SKIPPED}")
