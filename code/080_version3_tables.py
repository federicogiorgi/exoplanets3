# Step 080. Tables for version 3, as separate files (the manuscript is not touched). In: steps 044, 062, 074 to 079. Out: results/version3_material/
import csv, json, numpy as np
from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_CELL_VERTICAL_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Pt
RES = 'results/'; OUT = RES + 'version3_material/'; F = lambda v: float(v) if v not in ('', None, 'nan', 'null') else np.nan; rd = lambda f: list(csv.DictReader(open(RES + f, encoding='utf8'), delimiter='\t')); C = rd('079_candidates.tsv')
# 1. the main table: candidates with one period
MAIN = [r for r in C if r['evidence'].startswith('three')]
def pm(v, e): v, e = F(v), F(e); n = max(0, int(-np.floor(np.log10(e))) + (1 if e / 10**np.floor(np.log10(e)) < 2 else 0)); return f'{v:.{n}f} ± {e:.{n}f}'
HEAD = ['Star', 'Spectral class', 'Distance (pc)', 'TESS mag', 'Period (days)', 'Dips', 'Depth (%)', 'Duration (h)', 'Size (Earth radii)', 'Companion temperature (K)', 'Look']
rows = [[r['tic'], r['spectral_class'] + ('' if r['spectral_class_source'].startswith('published') else ' ᵃ'), f"{F(r['distance_pc']):.0f}", f"{F(r['tess_mag']):.1f}", '282.5 ᵇ' if r['tic'] == '233236594' else pm(r['period_d'], r['period_error_d']), r['dips'], pm(r['depth_percent'], r['depth_error_percent']), pm(r['duration_h'], r['duration_error_h']), pm(r['size_earth'], r['size_error_earth']), r['companion_temperature_k'], r['look']] for r in MAIN]
d = Document(); s = d.sections[0]; s.page_width, s.page_height = Cm(29.7), Cm(21); s.left_margin = s.right_margin = Cm(1.6); s.top_margin = s.bottom_margin = Cm(1.4); st = d.styles['Normal']; st.font.name = 'Palatino Linotype'; st.font.size = Pt(9); st.element.rPr.rFonts.set(qn('w:eastAsia'), 'Palatino Linotype')
def line(cell, **k):
    p = cell._tc.get_or_add_tcPr(); b = p.find(qn('w:tcBorders')); 
    if b is None: b = OxmlElement('w:tcBorders'); p.append(b)
    for e, z in k.items(): x = OxmlElement('w:' + e); [x.set(qn('w:' + a), v) for a, v in (('val', 'single'), ('sz', str(z)), ('color', '000000'))]; b.append(x)
def put(cell, text, bold=False): p = cell.paragraphs[0]; p.alignment = WD_ALIGN_PARAGRAPH.CENTER; p.paragraph_format.space_after = Pt(0); q = p.add_run(text); q.bold = bold; cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
p = d.add_paragraph(); q = p.add_run('Draft. '); q.bold = True; p.add_run('Candidates with three or more dips and one period. The drawings show the color and the relative size of each star (left) beside the Sun (right).')
W = [3.2, 2.0, 1.9, 1.5, 3.8, 1.2, 2.9, 2.5, 2.5, 2.6, 1.9]; t = d.add_table(rows=1 + len(rows), cols=len(HEAD)); t.alignment = WD_TABLE_ALIGNMENT.CENTER; t.autofit = False
for j, h in enumerate(HEAD): put(t.rows[0].cells[j], h, True); line(t.rows[0].cells[j], top=8, bottom=4)
for i, r in enumerate(rows):
    for j, v in enumerate(r):
        c = t.rows[i + 1].cells[j]
        if j: put(c, v)
        else: p = c.paragraphs[0]; p.alignment = WD_ALIGN_PARAGRAPH.CENTER; p.paragraph_format.space_after = Pt(0); p.paragraph_format.space_before = Pt(1); p.paragraph_format.line_spacing = 1; p.add_run().add_picture(f'{OUT}star_pictures/without_words/TIC_{v}.png', width=Cm(2.05)); pic = p.runs[0]._r.xpath('.//wp:docPr')[0]; pic.set('descr', f'Drawing of TIC {v} beside the Sun'); p = c.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.CENTER; p.paragraph_format.space_after = Pt(1); p.paragraph_format.line_spacing = .9; q = p.add_run(f'TIC {v}'); q.font.size = Pt(8.5); c.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
        if i == len(rows) - 1: line(c, bottom=8)
for r in t.rows:
    x = OxmlElement('w:cantSplit'); r._tr.get_or_add_trPr().append(x)
    for j, w in enumerate(W): r.cells[j].width = Cm(w)
h = OxmlElement('w:tblHeader'); t.rows[0]._tr.get_or_add_trPr().append(h)
p = d.add_paragraph(); p.paragraph_format.space_before = Pt(4); q = p.add_run('ᵃ Estimated from the temperature. ᵇ The dips do not follow a strictly constant period: 282.51 days per orbit between 2020 and 2024, then 282.30. Size: size of the dark body, from the depth of the dip and the radius of the star. Companion temperature: of a dark body on a round orbit that gives back all the light it receives. Look: how clear the dips are to the eye of the author. None of these objects is a confirmed planet; the larger ones could be brown dwarfs or very small stars.'); q.font.size = Pt(8); d.save(OUT + 'Table_main_candidates.docx')
# 2. data tables in the style of the supplement
def table(name, R, cols): w = csv.writer(open(OUT + name, 'w', newline='', encoding='utf8')); w.writerow(cols); w.writerows([[r.get(c, '') for c in cols] for r in R]); return name, len(R), cols
A = table('Table_candidates.csv', C, list(C[0])); LB = {r['tic']: r for r in rd('044_labels.tsv')}; CC = {r['tic']: r for r in C}; FT = {r['tic']: r for r in rd('078_fits.tsv')}; SH = {r['tic']: r for r in rd('045_shapes.tsv')}; import re; page = open(OUT + 'Supplementary_Page_S1.html', encoding='utf8').read(); D = {str(q['tic']): q for q in json.loads(re.search(r'const D=(\[.*?\]);const REVIEW', page, re.S).group(1).replace('<\\/', '</'))}; O = []
for t_, q in D.items(): l, f = LB[t_], FT[t_]; O.append(dict(tic=t_, result=q['kind'], reason=q['facts']['Result'].split('. ', 1)[1], look=CC[t_]['look'] if t_ in CC else '', ra_deg=l['ra'], dec_deg=l['dec'], tess_mag=l['tmag'], star_radius_sun='' if l['radius'] == 'nan' else l['radius'], depth_percent=f['new_depth_percent'], duration_h=f['new_hours'], size_earth='' if SH[t_]['size'] == 'nan' else SH[t_]['size'], dip_times_btjd=l['times'], sectors_with_dips=l['in_sectors'], sectors_observed=l['sectors'], possible_periods=l['periods'], possible_periods_d=l['list'], lost_light=q['facts'].get('Place of the lost light', '')))
B = table('Table_open_stars.csv', O, list(O[0])); print(A[:2], B[:2]); [print(r) for r in rows]
