########################### CODE DESCRIPTION ################################
# PURPOSE: -------------------------------------------------------------------
# Generate the SPARTAN global RCFM pie-chart world map for the website:
# donut pies (values read from the published per-site pie PDFs), site
# markers, arrows, species legend and date stamp.
#
# Input: ---------------------------------------------------------------------
# Site_Sampling/Site_details.xlsx
# Public_Data/RCFM/Pie_spec_plots_OC/$SiteCode_PM25_RCFMavg.pdf
# Public_Data/Documents/fonts/*.ttf (optional; drop Arial ttf files here)
#
# Output: --------------------------------------------------------------------
# Public_Data/Chemical_Filter_Data/Plots/Website_RCFM_PieMap_Site_Location/
#     SPARTAN_RCFM_website_pie_map_$YYYY-MM.pdf (vector) and .png (800 dpi)
# Public_Data/Data_Processing_Records/Pie_map/*_PieMap_Record.txt
#
# Suppliment: ----------------------------------------------------------------
# Pie positions are hardcoded in PIE_LAYOUT (figure fractions); adding or
# moving a site means editing that dict.
#
# To re-process: --------------------------------------------------------------
# Just re-run; outputs are stamped with the run month.
#
# Created by: -----------------------------------------------------------------
# Nidhi Anchan, July 2026
###############################################################################
"""
RCFM_pie_map.py

Generates the SPARTAN global RCFM pie-chart map:
  - World map (country outlines) with active/retired site markers
  - One donut pie per site placed around the map border (positions below),
    redrawn from the values stored in the per-site pie PDFs
    ({Site_Code}_PM25_RCFMavg.pdf), so the map pies always match the
    published pies without any Illustrator post-processing:
        * no white background / clipping mask
        * outer pie diameter 0.5 in, inner white circle 0.25 in
        * 0.25 pt black borders on outer and inner circle
        * 8 pt centered fonts; number slightly above center
  - Arrows from each pie to its site location
  - Species legend, PM2.5 pie legend, Active/Retired legend
  - "As of <Month>, <Year>" stamp (auto-updates from run date)
  - Saves the figure as PDF and writes a processing record that logs,
    pie by pie, each component and the component sum vs. the center
    (gravimetric) value for verification.

Requires: pandas, numpy, matplotlib, cartopy (Natural Earth outlines), pypdf
"""

import os
import re
import logging
from datetime import datetime

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.patches import ConnectionPatch, Rectangle

from matplotlib import font_manager as _fm
_font_dir = None  # set after direc is known; see below
matplotlib.rcParams['font.sans-serif'] = ['Arial', 'Helvetica', 'Liberation Sans', 'Nimbus Sans', 'DejaVu Sans']
matplotlib.rcParams['font.family'] = 'sans-serif'
matplotlib.rcParams['pdf.fonttype'] = 42   # embed TrueType: text stays TEXT in Illustrator
matplotlib.rcParams['svg.fonttype'] = 'none'  # SVG: keep words as single text elements

import cartopy.io.shapereader as shpreader  # country outlines

try:
    from pypdf import PdfReader
    HAVE_PYPDF = True
except ImportError:
    HAVE_PYPDF = False   # stdlib extractor below is used instead
import zlib

import spt_utils as su  # common functions are defined here

# ============================
# Initial Setup and Configuration
# ============================

debug_mode = 0  # 0 for standard mode, 1 for debug mode
direc = su.find_root_dir(debug_mode)

# ============================
# Directory & File Paths
# ============================
direc_output = os.path.join(direc, 'Public_Data')

# register shared-drive fonts so the map uses Arial even on Linux/compute1.
# Group convention (see f_utils): Public_Data/.fonts ; Documents/fonts kept
# as a secondary location for compatibility.
_n_fonts = 0
for _fd in (os.path.join(direc_output, '.fonts'),
            os.path.join(direc_output, 'Documents', 'fonts')):
    if os.path.isdir(_fd):
        for _f in sorted(os.listdir(_fd)):
            if _f.lower().endswith(('.ttf', '.otf', '.ttc')):
                try:
                    _fm.fontManager.addfont(os.path.join(_fd, _f))
                    _n_fonts += 1
                except Exception as _e:
                    print(f'Could not add font {_f}: {_e}')
if _n_fonts == 0:
    print('No fonts registered from shared drive; Arial will fall back '
          'to DejaVu Sans if not installed system-wide.')

# location of per-site pie PDFs (OC + RM, no OM version)
pie_dir = os.path.join(direc_output, 'RCFM', 'Pie_spec_plots_OC')

# site details spreadsheet (adjust if it lives elsewhere in your tree)
site_details_candidates = [
    os.path.join(direc, 'Site_Sampling', 'Site_details.xlsx'),
    os.path.join(direc, 'Analysis_Data', 'Site_Sampling', 'Site_details.xlsx'),
    os.path.join(direc, 'Site_details.xlsx'),
]

log_file_path = os.path.join(
    direc_output, 'Data_Processing_Records', 'Pie_map',
    datetime.now().strftime('%Y-%m-%d-%H%M%S') + '_PieMap_Record.txt')

out_pdf = os.path.join(direc_output, 'Chemical_Filter_Data', 'Plots',
                       'Website_RCFM_PieMap_Site_Location',
                       f'SPARTAN_RCFM_website_pie_map_{datetime.now():%Y-%m-%d}.pdf')
out_png = out_pdf.replace('.pdf', '.png')
PNG_DPI = 800

os.makedirs(os.path.dirname(log_file_path), exist_ok=True)
su.setup_logging(log_file_path)
# setup_logging uses DEBUG level; keep matplotlib's findfont spam out
logging.getLogger('matplotlib').setLevel(logging.WARNING)
logging.getLogger('PIL').setLevel(logging.WARNING)
logging.getLogger('fontTools').setLevel(logging.WARNING)  # font-subsetting spam from pdf.fonttype=42

# ============================
# Figure constants
# ============================
FIG_W, FIG_H = 8.56, 5.80           # inches (derived: 0.5 in pie = 100 px in the 1712 px reference)
PIE_D_IN = 0.50                     # outer pie diameter, inches
INNER_D_IN = 0.25                   # inner white circle diameter, inches
EDGE_PT = 0.25                      # border line width, points
FONT_PT = 8                         # center number font, points
TITLE_PT = 6                      # site-name (title) font, points
ARROW_COLOR = '#1f2d7b'
ACTIVE_COLOR = '#2b3a94'
RETIRED_FACE = '#3d3d3d'
RETIRED_EDGE = '#9a9a9a'

PIE_RX = PIE_D_IN / 2 / FIG_W       # pie radius in figure fraction (x)
PIE_RY = PIE_D_IN / 2 / FIG_H       # pie radius in figure fraction (y)

# Species: (label in pie PDF, legend name, RGB color).
# Order and colors copied verbatim from f_utils.rcfm_OC_wRM (the function
# that generates the Pie_spec_plots_OC pies), so map and pies always agree.
SPECIES = [
    ('BC',        'Black Carbon', (35, 31, 32)),      # BC (black)
    ('TEO',       'TEO',          (128, 130, 133)),   # TEO (grey)
    ('Fine Soil', 'Dust',         (252, 238, 30)),    # Fine Soil (yellow)
    ('Sodium',    'Sodium',       (57, 84, 165)),     # Na
    ('Chloride',  'Chloride',     (56, 170, 165)),    # Cl
    ('Potassium', 'Potassium',    (180, 132, 212)),   # purple K
    ('Nitrate',   'Nitrate',      (245, 126, 32)),    # Nitrate (orange)
    ('Ammonium',  'Ammonium',     (240, 103, 166)),   # Ammonium (pink)
    ('Sulfate',   'Sulfate',      (237, 48, 41)),     # Sulfate (red)
    ('PBW',       'Water',        (109, 207, 246)),   # PBW (water/blue)
    ('OC',        'Org. Carbon',  (55, 98, 60)),      # OC (dark green)
    ('RM',        'Residual',     (80, 184, 72)),     # RM (green)
]
SPECIES = [(lab, name, tuple(c / 255 for c in rgb))
           for lab, name, rgb in SPECIES]

# ============================
# Pie placement (figure fraction, x right / y up).
# Tweak individual entries here to nudge any pie.
# ============================
PIE_LAYOUT = {
    # ---- top row, left to right ----
    'CAKE': (0.035, 0.871), 'USSL': (0.112, 0.871), 'CADO': (0.189, 0.871),
    'CASH': (0.266, 0.871), 'CAHA': (0.343, 0.871), 'ILNZ': (0.420, 0.871),
    'ILHA': (0.497, 0.871), 'AEAZ': (0.574, 0.871), 'INDH': (0.651, 0.871),
    'INKA': (0.728, 0.871), 'BDDU': (0.805, 0.871), 'CHTS': (0.882, 0.871),
    'KRSE': (0.958, 0.871),
    # ---- left column ----
    'USPA': (0.038, 0.735), 'USNO': (0.038, 0.608), 'MXMC': (0.144, 0.534),
    # ---- right column ----
    'KRUL': (0.958, 0.735), 'TWTA': (0.958, 0.608),
    'TWKA': (0.958, 0.475), 'PHMO': (0.958, 0.335),
    # ---- interior pies ----
    'PRFJ': (0.399, 0.669), 'CLST': (0.193, 0.394),
    'NGIL': (0.450, 0.455), 'INJA': (0.664, 0.455),
    # ---- bottom row, left to right ----
    'CLTA': (0.193, 0.200), 'ARCB': (0.263, 0.200), 'BIBU': (0.341, 0.200),
    'ZAJB': (0.409, 0.200), 'ZAPR': (0.484, 0.200), 'ETBI': (0.550, 0.200),
    'ETAD': (0.626, 0.200), 'VNHN': (0.691, 0.200), 'SGSU': (0.774, 0.200),
    'IDBD': (0.869, 0.200), 'AUMN': (0.958, 0.200),
}

# Title placement relative to pie center (figure fraction). Titles sit just
# above the pie; bottom-row titles sit below (as in the reference figure).
TITLE_DY = PIE_RY + 0.012
TITLE_TEXTS = []          # collected for post-hoc width fitting
DUST_LABEL = []           # Dust legend text handle (SVG stroke treatment)
MAX_TITLE_W = 0.074       # max title width, figure fraction (slot ~0.077)
TITLE_BELOW = {'CLTA', 'ARCB', 'BIBU', 'ZAJB', 'ZAPR', 'ETBI', 'ETAD',
               'VNHN', 'SGSU', 'IDBD', 'AUMN',
               'PRFJ', 'CLST', 'NGIL', 'INJA'}   # interior pies: label below
LEFT_COL = {}    # titles left-aligned to figure edge
RIGHT_COL = {'KRUL', 'TWTA', 'TWKA', 'PHMO'}  # titles right-aligned to edge


# ============================
# Helpers
# ============================
LAT_MIN, LAT_MAX = -58.0, 76.0   # top cropped (was 84): empty Arctic removed
# --- derived map geometry: change LAT_MAX above and everything follows ---
MAP_X0, MAP_Y0, MAP_W = 0.058, 0.250, 0.876
MAP_H = 0.605 * (LAT_MAX - LAT_MIN) / 142.0   # keeps original deg-per-inch scale
MAP_TOP = MAP_Y0 + MAP_H
TOP_ROW = {'CAKE', 'USSL', 'CADO', 'CASH', 'CAHA', 'ILNZ', 'ILHA', 'AEAZ',
           'INDH', 'INKA', 'BDDU', 'CHTS', 'KRSE'}
TOP_ROW_GAP = 0.050    # gap between map top and top pie row centers


def proj_y(lat):
    """Equirectangular: the pie-map reference base is linear in latitude.
    (The website dot map uses Miller, but that is a different figure.)"""
    return np.asarray(lat, dtype=float)


def load_country_outlines():
    """Country outlines from Natural Earth 110m (NaN-separated arrays)."""
    lons, lats = [], []
    shp = shpreader.natural_earth(resolution='110m', category='cultural',
                                  name='admin_0_countries')
    for geom in shpreader.Reader(shp).geometries():
        for p in getattr(geom, 'geoms', [geom]):
            x, y = p.exterior.xy
            lons.append(np.append(np.asarray(x), np.nan))
            lats.append(np.append(np.asarray(y), np.nan))
    return np.concatenate(lons), np.concatenate(lats)


def read_site_details():
    for p in site_details_candidates:
        if os.path.exists(p):
            logging.info(f'Site details: {p}')
            df = pd.read_excel(p)
            df = df.loc[:, ~df.columns.duplicated()]
            df = df.rename(columns={'Status plot': 'Status_plot'})
            df = df.dropna(subset=['Latitude', 'Longitude'])
            return df
    raise FileNotFoundError('Site_details.xlsx not found in: '
                            + '; '.join(site_details_candidates))


def _pdf_text_stdlib(pdf_path):
    """Minimal text extractor for matplotlib-generated PDFs (no external
    libraries: zlib + re only). Reads (...)Tj / TJ strings per BT..ET block."""
    raw = open(pdf_path, 'rb').read()
    lines = []

    def unescape(b):
        b = re.sub(rb'\\([0-7]{1,3})',
                   lambda m: bytes([int(m.group(1), 8)]), b)
        return (b.replace(rb'\(', b'(').replace(rb'\)', b')')
                 .replace(rb'\\', b'\\'))

    for m in re.finditer(rb'stream\r?\n(.*?)endstream', raw, re.DOTALL):
        data = m.group(1)
        try:
            data = zlib.decompress(data)
        except zlib.error:
            pass
        for bt in re.finditer(rb'BT(.*?)ET', data, re.DOTALL):
            parts = [unescape(sm.group(0)[1:-1]) for sm in
                     re.finditer(rb'\((?:\\.|[^\\()])*\)', bt.group(1))]
            if parts:
                joined = b''.join(parts)
                if b'\x00' in joined:            # UTF-16BE glyph encoding
                    line = joined.decode('utf-16-be', errors='ignore')
                else:
                    line = joined.decode('latin-1')
                if line.strip():
                    lines.append(line.strip())
    return '\n'.join(lines)


def parse_pie_pdf(pdf_path):
    """Read title, center value and species values out of a pie PDF."""
    if HAVE_PYPDF:
        text = PdfReader(pdf_path).pages[0].extract_text()
    else:
        text = _pdf_text_stdlib(pdf_path)
    comps, title, center = {}, None, None
    for raw in text.splitlines():
        line = raw.strip()
        if not line:
            continue
        m = re.match(r'^([A-Za-z][A-Za-z .]*?):\s*(-?\d+\.?\d*)$', line)
        if m:
            comps[m.group(1).strip()] = float(m.group(2))
        elif re.match(r'^-?\d+\.?\d*$', line):
            center = float(line)
        elif title is None:
            title = line
    return title, center, comps


def add_pie(fig, site, xf, yf, title, center, comps):
    """Draw one donut pie centered at figure fraction (xf, yf)."""
    ax = fig.add_axes([xf - PIE_RX, yf - PIE_RY, 2 * PIE_RX, 2 * PIE_RY])
    ax.set_gid(f'pie_{site}')          # SVG: whole pie = one group
    ax.set_aspect('equal')
    ax.axis('off')

    if comps:
        vals = [max(comps.get(lab, 0.0), 0.0) for lab, _, _ in SPECIES]
        colors = [c for _, _, c in SPECIES]
    else:
        # placeholder pie (no public speciation yet): white segments
        vals = [1] * 8
        colors = ['white'] * 8

    ax.pie(vals, colors=colors, startangle=90, counterclock=True,
           radius=1.0,
           wedgeprops=dict(width=1.0 - INNER_D_IN / PIE_D_IN,
                           edgecolor='black', linewidth=EDGE_PT,
                           antialiased=True))
    ax.set_xlim(-1, 1)
    ax.set_ylim(-1, 1)   # radius-1 pie spans the full 0.5 in axes
    # opaque white inner circle (0.25 in) so the map never shows through
    ax.add_patch(plt.Circle((0, 0), INNER_D_IN / PIE_D_IN, facecolor='white',
                            edgecolor='black', linewidth=EDGE_PT, zorder=3))
    # --- 4) center number, visually centered ---
    if center is not None:
        # y=-0.06: compensates digit em-box so the number LOOKS centered
        ax.text(0, -0.06, f'{center:.0f}', ha='center', va='center',
                fontsize=FONT_PT, fontweight='bold', color='black', zorder=4)

    # title above (or below for the bottom row)
    dy = -TITLE_DY if site in TITLE_BELOW else TITLE_DY
    va = 'top' if site in TITLE_BELOW else 'bottom'
    if site in LEFT_COL:       # keep long names inside the page
        tx, ha = 0.004, 'left'
    elif site in RIGHT_COL:
        tx, ha = xf, 'center'   # centered over the pie, as in the reference
    else:
        tx, ha = xf, 'center'
    t = fig.text(tx, yf + dy, title, ha=ha, va=va,
                 fontsize=TITLE_PT, fontweight='bold')
    t.set_gid(f'title_{site}')         # SVG: title = one element
    TITLE_TEXTS.append(t)

    # verification log: each component + running sum vs center value
    if comps:
        parts = ', '.join(f'{k}={v:g}' for k, v in comps.items())
        total = sum(comps.values())
        diff = '' if center is None else f' | center={center:g} | diff={total - center:+.2f}'
        logging.info(f'{site} ({title}): {parts} | SUM={total:.2f}{diff}')
        if center is not None and abs(total - center) > 1.5:
            logging.warning(
                f'{site}: |SUM - center| = {abs(total - center):.2f}. '
                'Check the site pie PDF')
    else:
        logging.warning(f'{site} ({title}): no species values found - '
                        'placeholder pie drawn')
    return ax


def add_arrow(fig, ax_map, xf, yf, lon, lat, site=''):
    con = ConnectionPatch(
        xyA=(xf, yf), coordsA=fig.transFigure,
        xyB=(lon, proj_y(lat)), coordsB=ax_map.transData,
        arrowstyle='-|>', mutation_scale=7,
        shrinkA=PIE_D_IN / 2 * 72 + 2,  # start at pie edge
        shrinkB=4,                      # stop at the marker edge
        color=ARROW_COLOR, linewidth=0.5, zorder=3)
    con.set_gid(f'arrow_{site}')       # SVG: arrow = one element
    fig.add_artist(con)


def add_legend(fig):
    # stacked species color bars, bottom-left
    x0, w = 0.004, 0.146 #w=width of the legend
    y_top, y_bot = 0.374, 0.03 #y coordinates of the legend
    n = len(SPECIES)
    hh = (y_top - y_bot) / n
    ax = fig.add_axes([0, 0, 1, 1], frameon=False)
    ax.set_axis_off()
    ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    for i, (_, name, color) in enumerate(SPECIES):
        y = y_top - (i + 1) * hh
        ax.add_patch(Rectangle((x0, y), w, hh, facecolor=color,
                               edgecolor='none'))
        effects = ([pe.withStroke(linewidth=1.3, foreground='black')]
                   if name == 'Dust' else None)   # only Dust is outlined
        lbl = ax.text(x0 + w / 2, y + hh / 2, name, ha='center', va='center',
                      fontsize=11, color='white', path_effects=effects)
        if name == 'Dust':
            lbl.set_gid('legend_label_Dust')
            DUST_LABEL.append(lbl)   # handle for single-object SVG export
    ax.add_patch(Rectangle((x0, y_bot), w, y_top - y_bot, facecolor='none',
                           edgecolor='black', linewidth=0.75))
    # Active / Retired markers
    ax.scatter([0.020], [0.440], s=45, color=ACTIVE_COLOR,
               transform=ax.transAxes, clip_on=False)
    ax.text(0.033, 0.440, 'Active', va='center', fontsize=6.5,
            fontweight='bold')
    ax.scatter([0.020], [0.407], s=62, facecolor=RETIRED_EDGE,
               edgecolor= RETIRED_EDGE, linewidth=0.5)     # grey ring
    ax.scatter([0.020], [0.407], s=18, color=RETIRED_FACE)  # black dot inside
    ax.text(0.033, 0.407, 'Retired', va='center', fontsize=6.5,
            fontweight='bold')
    return ax


def add_pm25_legend_pie(fig, xf=0.113, yf=0.432):
    """White segmented donut labeled PM2.5 (legend for the pies)."""
    ax = fig.add_axes([xf - PIE_RX * 1.0, yf - PIE_RY * 1.0,
                       2.1 * PIE_RX, 2.1 * PIE_RY])
    ax.set_aspect('equal'); ax.axis('off')
    ax.pie([18, 8, 14, 6, 20, 10, 24], colors=['white'] * 7,
           startangle=90, counterclock=True, radius=1.0,
           wedgeprops=dict(width=1.0 - INNER_D_IN / PIE_D_IN,
                           edgecolor='black', linewidth=EDGE_PT))
    ax.set_xlim(-1, 1)
    ax.set_ylim(-1, 1)
    ax.add_patch(plt.Circle((0, 0), INNER_D_IN / PIE_D_IN, facecolor='white',
                            edgecolor='black', linewidth=EDGE_PT, zorder=3))
    ax.text(0, 0, 'PM2.5', ha='center', va='center', fontsize= 5.9, fontweight='bold',
            zorder=4)


# ============================
# Main
# ============================
def main():
    logging.info('=== SPARTAN RCFM pie map ===')
    sites = read_site_details()

    fig = plt.figure(figsize=(FIG_W, FIG_H))

    # ---- world map (equirectangular, matching the reference figure) ----
    ax_map = fig.add_axes([MAP_X0, MAP_Y0, MAP_W, MAP_H])
    olons, olats = load_country_outlines()
    ax_map.plot(olons, proj_y(olats), color=(0.05, 0.05, 0.05),
                linewidth=0.4, solid_joinstyle='round')
    ax_map.set_xlim(-180, 180)
    ax_map.set_ylim(proj_y(LAT_MIN), proj_y(LAT_MAX))
    ax_map.set_aspect('auto')  # stretch to fill the box, as in the reference
    ax_map.axis('off')
    ax_map.set_facecolor('none')

    # ---- site markers ----
    for _, s in sites.iterrows():
        sp = s.get('Status_plot', np.nan)
        status = -1 if pd.isna(sp) else int(sp)
        x, y = s.Longitude, proj_y(s.Latitude)
        if status == 1:      # active: blue fill, black edge
            ax_map.scatter(x, y, s=42, facecolor=ACTIVE_COLOR,
                           edgecolor=ACTIVE_COLOR, linewidth=0.8, zorder=4)
        elif status == 0:    # retired: dark fill, grey edge
            ax_map.scatter(x, y, s=42, facecolor=RETIRED_FACE,
                           edgecolor=RETIRED_EDGE, linewidth=1.7, zorder=4)
        elif status == 2:    # future/planned: not plotted (as in .m script)
            logging.info(f'{s.Site_Code}: status 2 (future site) - not plotted')
        else:
            logging.warning(f'{s.Site_Code}: Status plot missing - skipped')

    # ---- pies + arrows ----
    site_idx = sites.set_index('Site_Code')
    for code, (xf, yf) in PIE_LAYOUT.items():
        if code not in site_idx.index:
            logging.warning(f'{code}: in PIE_LAYOUT but not in Site_details '
                            '- skipped')
            continue
        s = site_idx.loc[code]
        if code in TOP_ROW:
            yf = MAP_TOP + TOP_ROW_GAP   # top pies follow the (cropped) map top
        pdf_path = os.path.join(pie_dir, f'{code}_PM25_RCFMavg.pdf')
        if os.path.exists(pdf_path):
            title, center, comps = parse_pie_pdf(pdf_path)
            title = title or s.City
        else:
            logging.warning(f'{code}: pie PDF not found ({pdf_path}) - '
                            'drawing placeholder')
            title, center, comps = s.City, None, {}
        add_arrow(fig, ax_map, xf, yf, s.Longitude, s.Latitude, code)
        add_pie(fig, code, xf, yf, title, center, comps)

    # shrink any title wider than its slot (font-independent overlap guard)
    fig.canvas.draw()
    for t in TITLE_TEXTS:
        bb = t.get_window_extent()
        wfrac = bb.width / (FIG_W * fig.dpi)
        if wfrac > MAX_TITLE_W:
            t.set_fontsize(t.get_fontsize() * MAX_TITLE_W / wfrac)
            logging.info(f"Title '{t.get_text()}' shrunk to "
                         f"{t.get_fontsize():.1f} pt to avoid overlap")

    # ---- legends + date stamp ----
    add_legend(fig)
    add_pm25_legend_pie(fig)
    fig.text(0.985, 0.045, f'As of {datetime.now():%B, %Y}',
             ha='right', va='bottom', fontsize=16, fontstyle='italic')

    os.makedirs(os.path.dirname(out_pdf), exist_ok=True)
    fig.savefig(out_pdf, format='pdf')
    logging.info(f'Saved: {out_pdf}')
    fig.savefig(out_png, dpi=PNG_DPI)
    logging.info(f'Saved: {out_png} ({PNG_DPI} dpi)')
    out_svg = out_pdf.replace('.pdf', '.svg')
    # For SVG: render Dust as ONE text object; outline is added as a native
    # SVG stroke below (PDF/PNG keep the path-effect outline, saved above).
    for lbl in DUST_LABEL:
        lbl.set_path_effects([])
    fig.savefig(out_svg, format='svg', dpi=72)  # px==pt so Illustrator reports true point sizes
    for lbl in DUST_LABEL:   # restore in case of later saves
        lbl.set_path_effects([pe.withStroke(linewidth=1.3, foreground='black')])
    svg = open(out_svg).read()
    # some matplotlib versions write only the generic 'sans-serif' family in
    # SVG text styles; name Arial explicitly so Illustrator doesn't substitute
    svg = svg.replace("'sans-serif'", "'Arial', sans-serif")
    # Illustrator ignores the CSS 'font:' shorthand that some matplotlib
    # versions emit (and falls back to 12 pt); expand it to explicit
    # font-style / font-weight / font-size / font-family properties.
    def _expand_font(m):
        style, size, fam = m.group(1) or '', m.group(2), m.group(3)
        parts = []
        if 'italic' in style:
            parts.append('font-style: italic')
        wm = re.search(r'(\d{3})', style)
        if wm:
            parts.append(f'font-weight: {wm.group(1)}')
        parts.append(f'font-size: {size}px')
        parts.append(f'font-family: {fam.strip()}')
        return '; '.join(parts)
    svg = re.sub(r'font:\s*((?:italic\s+)?(?:\d{3}\s+)?)([\d.]+)px\s+([^;"}]+)',
                 _expand_font, svg)
    svg, n = re.subn(r'(<g id="legend_label_Dust"[^>]*>)',
                     r'\1<g style="stroke:#000000;stroke-width:0.55;'
                     r'paint-order:stroke;stroke-linejoin:round">', svg, count=1)
    if n:
        # close the extra group before legend_label_Dust's own </g>
        i = svg.index('id="legend_label_Dust"')
        j = svg.index('</g>', i)
        svg = svg[:j] + '</g>' + svg[j:]
        open(out_svg, 'w').write(svg)
        logging.info('Dust label: single text object with native SVG outline')
    else:
        logging.warning('Dust label gid not found in SVG - outline left as-is')
        open(out_svg, 'w').write(svg)   # still persist the font fixes
    logging.info(f'Saved: {out_svg} (grouped elements; open this one in '
                 'Illustrator for editing)')
    plt.close(fig)


if __name__ == '__main__':
    main()