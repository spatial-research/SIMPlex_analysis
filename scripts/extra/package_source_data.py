"""Package the per-panel Source Data CSVs into one .xlsx file per figure (one sheet per panel).

Run from the repo root after the scripts/extra/source_data_*.R scripts:
    python3 scripts/extra/package_source_data.py

Input:  data/source_data/panels/*.csv. The file names carry the panel labels used by the analysis
        scripts (e.g. Fig2_e_...); resources/source_data_panel_map.csv maps each label to its figure
        and panel in the manuscript (e.g. Fig2_e -> Fig. 1g).
Output: data/source_data/Source Data <figure>.xlsx (one sheet per panel; each table of the panel is
        written below a bold title, data tables first, then n, then statistics),
        data/source_data/statistics_summary.csv (all *_stats.csv tables with manuscript labels),
        data/source_data/source_data_manifest.csv (file sizes; files must stay under 30 MB).
Python standard library only (no Excel library needed).
"""
import csv
import os
import re
import zipfile
from collections import defaultdict
from xml.sax.saxutils import escape

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PANELS = os.path.join(ROOT, 'data', 'source_data', 'panels')
OUT = os.path.join(ROOT, 'data', 'source_data')
MAP = os.path.join(ROOT, 'resources', 'source_data_panel_map.csv')
MAX_MB = 30
csv.field_size_limit(10 ** 8)

# Panel labels in file names: Fig2_e_..., EDF10_c_d_... (two panels); a trailing _n / _stats is not a panel.
TOKEN = re.compile(r'(Fig|EDF)(\d+)_([a-z])(?:_([a-z])(?=_))?(?=_|\.)')
LABEL_IN_CELL = re.compile(r'\b(?:Fig|EDF)\d+_[a-z]\b')
NUMBER = re.compile(r'^-?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?$')


def load_map():
    with open(MAP, newline='') as fh:
        return {r['analysis_label']: (r['figure'], r['panel']) for r in csv.DictReader(fh)}


def panel_labels(fname):
    out = []
    for t in TOKEN.finditer(fname):
        for letter in [t.group(3)] + ([t.group(4)] if t.group(4) else []):
            out.append(f'{t.group(1)}{t.group(2)}_{letter}')
    return out


def table_title(fname):
    """File name without its panel labels, e.g. Fig2_e_scc_decon_vs_UCell.csv -> 'scc decon vs UCell'."""
    stem = TOKEN.sub('', fname[:-4]).strip('_')
    return re.sub(r'_+', ' ', stem) or 'data'


def table_rank(fname):
    return 2 if fname.endswith('_stats.csv') else 1 if fname.endswith('_n.csv') else 0


def col_name(i):
    s = ''
    i += 1
    while i:
        i, r = divmod(i - 1, 26)
        s = chr(65 + r) + s
    return s


def cell(ref, value, style=0):
    st = f' s="{style}"' if style else ''
    if value == '':
        return ''
    if NUMBER.match(value) and not re.match(r'^-?0\d', value):
        return f'<c r="{ref}"{st}><v>{value}</v></c>'
    return f'<c r="{ref}"{st} t="inlineStr"><is><t xml:space="preserve">{escape(value)}</t></is></c>'


def sheet_xml(blocks):
    """blocks: list of (title, header, rows). Returns worksheet XML and the number of rows written."""
    lines, r = [], 0

    def row(values, style=0):
        nonlocal r
        r += 1
        cells = ''.join(cell(f'{col_name(i)}{r}', v, style) for i, v in enumerate(values))
        lines.append(f'<row r="{r}">{cells}</row>')

    for k, (title, header, rows) in enumerate(blocks):
        if k:
            r += 1  # blank row between tables
        row([title], 1)
        row(header, 1)
        for values in rows:
            row(values)
    body = ''.join(lines)
    return ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
            f'<sheetData>{body}</sheetData></worksheet>'), r


def write_xlsx(path, sheets):
    """sheets: list of (sheet name, worksheet xml)."""
    ns = 'http://schemas.openxmlformats.org/'
    ct = ''.join(f'<Override PartName="/xl/worksheets/sheet{i}.xml" ContentType="application/'
                 'vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>' for i in range(1, len(sheets) + 1))
    files = {
        '[Content_Types].xml': '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            f'<Types xmlns="{ns}package/2006/content-types">'
            '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
            '<Default Extension="xml" ContentType="application/xml"/>'
            '<Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>'
            '<Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>'
            f'{ct}</Types>',
        '_rels/.rels': '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            f'<Relationships xmlns="{ns}package/2006/relationships">'
            f'<Relationship Id="rId1" Type="{ns}officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/>'
            '</Relationships>',
        'xl/workbook.xml': '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            f'<workbook xmlns="{ns}spreadsheetml/2006/main" xmlns:r="{ns}officeDocument/2006/relationships"><sheets>'
            + ''.join(f'<sheet name="{escape(n)}" sheetId="{i}" r:id="rId{i}"/>' for i, (n, _) in enumerate(sheets, 1))
            + '</sheets></workbook>',
        'xl/_rels/workbook.xml.rels': '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            f'<Relationships xmlns="{ns}package/2006/relationships">'
            + ''.join(f'<Relationship Id="rId{i}" Type="{ns}officeDocument/2006/relationships/worksheet" '
                      f'Target="worksheets/sheet{i}.xml"/>' for i in range(1, len(sheets) + 1))
            + f'<Relationship Id="rId{len(sheets) + 1}" Type="{ns}officeDocument/2006/relationships/styles" Target="styles.xml"/>'
            '</Relationships>',
        'xl/styles.xml': '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            f'<styleSheet xmlns="{ns}spreadsheetml/2006/main">'
            '<fonts count="2"><font><sz val="11"/><name val="Arial"/></font><font><b/><sz val="11"/><name val="Arial"/></font></fonts>'
            '<fills count="2"><fill><patternFill patternType="none"/></fill><fill><patternFill patternType="gray125"/></fill></fills>'
            '<borders count="1"><border><left/><right/><top/><bottom/><diagonal/></border></borders>'
            '<cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs>'
            '<cellXfs count="2"><xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/>'
            '<xf numFmtId="0" fontId="1" fillId="0" borderId="0" xfId="0" applyFont="1"/></cellXfs>'
            '</styleSheet>',
    }
    for i, (_, xml) in enumerate(sheets, 1):
        files[f'xl/worksheets/sheet{i}.xml'] = xml
    with zipfile.ZipFile(path, 'w', zipfile.ZIP_DEFLATED) as z:
        for name, data in files.items():
            z.writestr(name, data)


def main():
    pmap = load_map()
    full = lambda lab: f'{pmap[lab][0]}{pmap[lab][1]}'  # e.g. 'Fig. 1g'
    relabel = lambda s: LABEL_IN_CELL.sub(lambda m: full(m.group(0)) if m.group(0) in pmap else m.group(0), s)

    by_panel = defaultdict(list)  # (figure, panel) -> csv files
    for f in sorted(os.listdir(PANELS)):
        if not f.endswith('.csv') or f.startswith('tool_versions'):
            continue
        labels = panel_labels(f)
        if not labels:
            raise SystemExit(f'no panel label in file name: {f}')
        for lab in labels:
            if lab not in pmap:
                raise SystemExit(f'{f}: label {lab} missing from {MAP}')
            by_panel[pmap[lab]].append(f)

    figures = defaultdict(list)
    for (fig, panel), files in by_panel.items():
        figures[fig].append((panel, sorted(files, key=lambda f: (table_rank(f), f))))

    for f in os.listdir(OUT):  # remove outputs of earlier runs
        if f.startswith('Source Data ') and f.endswith(('.xlsx', '.zip')):
            os.remove(os.path.join(OUT, f))

    manifest, stats = [], []
    for fig in sorted(figures, key=lambda s: (s.startswith('Extended'), int(re.search(r'\d+', s).group()))):
        sheets, n_tables, n_rows = [], 0, 0
        for panel, files in sorted(figures[fig]):
            blocks = []
            for f in files:
                with open(os.path.join(PANELS, f), newline='') as fh:
                    rows = [[relabel(v) for v in r] for r in csv.reader(fh)]
                blocks.append((table_title(f), rows[0], rows[1:]))
                if f.endswith('_stats.csv'):
                    stats.append((fig, panel, f, rows))
            xml, nr = sheet_xml(blocks)
            sheets.append((f'{fig}{panel}', xml))
            n_tables += len(blocks)
            n_rows += nr
        path = os.path.join(OUT, f'Source Data {fig}.xlsx')
        write_xlsx(path, sheets)
        mb = os.path.getsize(path) / 1e6
        manifest.append([os.path.basename(path), f'{mb:.2f}', len(sheets), n_tables, n_rows, mb >= MAX_MB])
        print(f'{os.path.basename(path)}: {len(sheets)} sheets, {n_tables} tables, {mb:.2f} MB')
        if mb >= MAX_MB:
            print(f'  WARNING: over {MAX_MB} MB')

    with open(os.path.join(OUT, 'source_data_manifest.csv'), 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['file', 'size_mb', 'sheets', 'tables', 'rows', f'over_{MAX_MB}mb'])
        w.writerows(manifest)

    cols = ['figure', 'panel', 'source_file']
    for *_, rows in stats:
        cols += [c for c in rows[0] if c not in cols]
    with open(os.path.join(OUT, 'statistics_summary.csv'), 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        for fig, panel, f, rows in stats:
            for r in rows[1:]:
                d = dict(zip(rows[0], r), figure=fig, panel=panel, source_file=f)
                w.writerow([d.get(c, '') for c in cols])
    for f in ('file_sizes.csv',):  # replaced by source_data_manifest.csv
        if os.path.exists(os.path.join(OUT, f)):
            os.remove(os.path.join(OUT, f))


if __name__ == '__main__':
    main()
