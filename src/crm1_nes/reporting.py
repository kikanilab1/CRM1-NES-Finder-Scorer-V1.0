"""Reporting-only layout for the byte-preserved manuscript engine.
No candidate selection, scores, class labels, or consensus calculations are changed.
"""
import math, os, re, json, tempfile, ntpath
from copy import copy
from collections import defaultdict
from pathlib import Path
from openpyxl import load_workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.comments import Comment
from openpyxl.utils import get_column_letter
from .NES_CRM1_AIO_v3_0_RC1_4_Manuscript import SCORING_SCHEMA_VERSION, CLASSIFICATION_SCHEMA_VERSION, _MODEL_FILE_RE

def read_af3_json_metadata(cif_path):
    """Read only exact companion AF3 JSONs. A job seed list is not a per-model seed mapping."""
    out = {"iPTM": None, "pTM": None, "AF3_Model_Seeds": None,
           "Confidence_JSON": None, "Seed_JSON": None, "Metadata_Note": ""}
    filename = os.path.basename(cif_path)
    match = _MODEL_FILE_RE.search(filename)
    if not match:
        out["Metadata_Note"] = "No canonical AF3 model filename; metadata not matched"
        return out
    prefix = filename[:match.start()]
    stem = (prefix + "_") if prefix else ""
    duplicate = re.search(r"(\[\d+\])\.cif$", filename, re.I)
    suffix = duplicate.group(1) if duplicate else ""
    parent = os.path.dirname(os.path.abspath(cif_path))
    notes = []
    confidence = os.path.join(parent, stem + "summary_confidences_" + match.group(1) + suffix + ".json")
    request = os.path.join(parent, stem + "job_request" + suffix + ".json")
    if os.path.isfile(confidence):
        out["Confidence_JSON"] = confidence
        try:
            with open(confidence, encoding="utf-8-sig") as f:
                payload = json.load(f)
            for source, dest in (("iptm", "iPTM"), ("ptm", "pTM")):
                value = payload.get(source)
                if isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value) and 0 <= value <= 1:
                    out[dest] = float(value)
                else:
                    notes.append(source + " missing/invalid")
        except (OSError, ValueError, AttributeError, TypeError) as exc:
            notes.append("Confidence JSON unreadable: " + type(exc).__name__)
    else:
        notes.append("Exact summary-confidence JSON missing")
    if os.path.isfile(request):
        out["Seed_JSON"] = request
        try:
            with open(request, encoding="utf-8-sig") as f:
                payload = json.load(f)
            if isinstance(payload, list):
                if len(payload) != 1:
                    raise ValueError("Ambiguous job request")
                payload = payload[0]
            seeds = payload.get("modelSeeds")
            if isinstance(seeds, list) and seeds and all(
                (isinstance(x, int) and not isinstance(x, bool) and x >= 0) or
                (isinstance(x, str) and re.fullmatch(r"[0-9]+", x)) for x in seeds):
                out["AF3_Model_Seeds"] = ", ".join(str(x) for x in seeds)
            else:
                notes.append("modelSeeds missing/invalid")
        except (OSError, ValueError, AttributeError, TypeError) as exc:
            notes.append("Job request JSON unreadable/ambiguous: " + type(exc).__name__)
    else:
        notes.append("Exact job-request JSON missing")
    out["Metadata_Note"] = "; ".join(notes)
    return out

def _write_readme_worksheet(workbook) -> None:
    """Approved workbook guide; reporting only, never used by the scorer."""
    from openpyxl.styles import Alignment, Font, PatternFill, Border, Side
    from openpyxl.utils import get_column_letter

    ws = workbook.create_sheet("README", 0)
    ws.sheet_view.showGridLines = False
    ws.sheet_view.zoomScale = 85
    ws.sheet_properties.tabColor = "1F4E78"
    for letter, width in zip("ABCD", (39, 15, 64, 68)):
        ws.column_dimensions[letter].width = width
    def band(row, text, fill="1F4E78", color="FFFFFF", height=27, size=12):
        ws.merge_cells(start_row=row, start_column=1, end_row=row, end_column=4)
        cell = ws.cell(row, 1, text)
        cell.fill = PatternFill("solid", fgColor=fill)
        cell.font = Font(name="Calibri", size=size, bold=True, color=color)
        cell.alignment = Alignment(vertical="center", wrap_text=True, indent=1)
        ws.row_dimensions[row].height = height
    band(1, "CRM1-NES Finder & Scorer | RC1.4", height=36, size=19)
    band(2, "Developed by Kikanilab (www.kikanilab.org)", "E4EFF8", "1F4E78", 28, 13)
    ws["A2"].hyperlink = "https://www.kikanilab.org"
    ws["A2"].font = Font(name="Calibri", bold=True, color="1F4E78", size=13, underline="single")
    band(3, "Department of Biology, University of Kentucky", "FFFFFF", "334155", 23, 11)
    band(4, f"Workbook guide | Scoring schema {SCORING_SCHEMA_VERSION} | Classification schema {CLASSIFICATION_SCHEMA_VERSION}", "EDF2F7", "334155", 27, 11)
    geometry = any("NES_Geometry_Score_15" in [c.value for c in sheet[1]] for sheet in workbook.worksheets if sheet.title != "README")
    if geometry:
        band(5, "Geometry-only / ModelCIF mode: no consensus /23 score. Geometry score is /15; the two confidence terms are omitted from this separate geometry score. Standard base score requires verified pLDDT.", "FFF2D3", "6B4F15", 40, 11)
    else:
        band(5, "Standard confidence-supported scoring: use verified residue pLDDT, never experimental B-factors. Classification and AF3 summary metadata do not add score points.", "F3F7FA", "334155", 30, 11)
    band(7, "01  |  How NES scores are calculated")
    for col, value in enumerate(("Score field (Consensus_ prefix in results)", "Points", "Calculation", "Underlying measurement / interpretation"), 1):
        cell=ws.cell(8,col,value)
        cell.fill=PatternFill("solid",fgColor="B8DDBF")
        cell.font=Font(name="Calibri",bold=True,color="173F26",size=11)
        cell.alignment=Alignment(vertical="center",wrap_text=True)
    ws.row_dimensions[8].height=30
    score_rows = [('Length_Score',
  '0–2',
  '0: <5 residues; 1: 5–7 residues; 2: ≥8 residues.',
  'Length is the inclusive start-to-end NES residue span.'),
 ('pLDDT_Score',
  '0–2',
  '0: mean pLDDT <50; 1: 50–<70; 2: ≥70.',
  'Mean cargo NES Cα B-factor values, assumed to encode AF3 pLDDT.'),
 ('Contact_Score',
  '0–1',
  '1 if ≥3 CRM1 groove residues contact the NES; otherwise 0.',
  'Heavy-atom distance ≤5.2 Å. Count distinct CRM1 residues, not atom pairs.'),
 ('Exposure_Score',
  '0–1',
  '1 if mean NES pLDDT ≥50; otherwise 0.',
  'Legacy name: confidence-support term, NOT solvent exposure or SASA.'),
 ('HBond_Score',
  '0–6',
  'Sum of the six binary polar-contact flags (one point per site).',
  'E529, K537, K560, T564, K568, E575 (human-equivalent numbering). Compatible donor/acceptor atoms ≤4.0 Å; '
  'no angle test.'),
 ('Pocket_Score',
  '0–5',
  'One point for each distinct scoring pocket occupied by a strict hydrophobic anchor.',
  'I/L/V/F/M only; nearest pocket center within 4.9 Å. A/T extensions do not add scoring-pocket '
  'points.'),
 ('Structure_Score',
  '0–1',
  '1 if scoring Pocket_Count ≥3; otherwise 0.',
  'Pocket-count support term; not a separate secondary-structure test.'),
 ('Base_Score',
  '0–18',
  'Sum of the seven score components above.',
  "Consensus_Base_Score is the representative model's base score."),
 ('Reproducibility_Score',
  '0–5',
  'Minimum of Reproducibility_Count and 5.',
  'One point per supporting model within the selected same-region cluster, including the representative.'),
 ('Total_Score',
  '0–23',
  'Consensus_Base_Score + Reproducibility_Score.',
  'No class, iPTM, pTM, seed or cluster variability bonus.')]
    for row, values in enumerate(score_rows, 9):
        total = values[0] in ("Base_Score", "Total_Score", "Reproducibility_Score")
        for col, value in enumerate(values, 1):
            cell=ws.cell(row,col,value)
            cell.fill=PatternFill("solid",fgColor="D7EBDD" if total else ("F0F8F0" if row%2 else "FFFFFF"))
            cell.font=Font(name="Calibri",size=11,bold=total or col==1,color="173F26" if total else "233245")
            cell.alignment=Alignment(vertical="center",horizontal="center" if col==2 else "left",wrap_text=True)
            cell.border=Border(bottom=Side(style="hair",color="DDE5EB"))
        ws.row_dimensions[row].height=56 if values[0]=="HBond_Score" else 42
    sections = [('02  |  Consensus and reproducibility',
  [('Consensus_Model_Indices',
    'Zero-based diffusion model indices (0–4) supporting the selected region, not AF3 random seeds. Stored with structural metadata.'),
   ('Same-region grouping',
    'Candidates must originate from the same cargo chain, share at least 5 residues and overlap by ≥80% of '
    'the shorter interval. Exact pocket identity or class is not required.'),
   ('Representative model',
    'Highest base score within a cluster. Winning cluster maximizes representative base score + '
    'reproducibility score; ties favor more models, then higher base score, then longer representative NES.'),
   ('Cluster statistics',
    'Describe only models in the winning cluster: mean, sample SD, CV where provided, minimum, maximum and '
    'valid count. They do not contribute extra points.')]),
 ('03  |  Classification independent of scoring',
  [('Manuscript classification', 'RC1.4 with a single P0 correction: canonical off-register P0 <1.5 Å prevents core-only classification. No dual-register fields. Assigned anchor maps retain supplemental P0. See docs/CLASSIFICATION.md.'),
   ('Consensus_NES_Class', 'Modal class among contributing models; ties favor the representative. Pocket maps describe the representative model and may differ from the modal class.'),
   ('Orientation and spacing', 'Spacing counts intervening residues. Physical spacing is in pocket-number order; oriented spacing follows the peptide N-to-C direction. Undefined is not an exclusion or a score penalty.')]),
 ('04  |  Workbook colors and metadata',
  [('Pale yellow — NES identity', 'File, consensus sequence and residue range.'),
   ('Green — scoring',
    'Scores, counts, polar-contact flags and reference groove RMSD (diagnostic, not scored).'),
   ('Blue — classification', 'Pocket assignments, RC1.4-P0 class and assigned-anchor spacing, orientation and reasons.'),
   ('Gray — structure metadata',
    'Model indices, raw score inputs, structural diagnostics, cluster statistics and job provenance.'),
   ('Representative_iPTM / pTM',
    "Global AF3 iptm / ptm from the representative model's summary-confidence JSON; not chain-pair metrics. "
    'Missing values remain blank.'),
   ('AF3_Model_Seeds',
    'Job-level modelSeeds from matching request JSON, not diffusion model indices. Missing or unresolved '
    'values remain blank.'),
   ('Score interpretation',
    '≥18 is the atlas screening threshold, not proof of NES functionality. Scores depend on supporting '
    'sample count; experimental validation is independent.'),
   ('Prediction-group traceability',
    'File uses the exact CIF parent folder name when unique; actual job seeds or numeric suffixes distinguish colliding names. '
    'Source_Folder always preserves the exact immediate parent folder name. Original relative paths and internal group IDs remain in diagnostic sheets.')])]
    row=20
    color_map={"Pale yellow — NES identity":"F5E5B7", "Green — scoring":"B8DDBF", "Blue — classification":"B7D4F0", "Gray — structure metadata":"D5D9DE"}
    for title, items in sections:
        band(row,title); row+=1
        for label, text in items:
            ws.merge_cells(start_row=row,start_column=2,end_row=row,end_column=4)
            a=ws.cell(row,1,label); b=ws.cell(row,2,text)
            a.fill=PatternFill("solid",fgColor=color_map.get(label,"E9EFF4"))
            b.fill=PatternFill("solid",fgColor="F7F9FC" if row%2 else "FFFFFF")
            a.font=Font(name="Calibri",size=11,bold=True,color="233245")
            b.font=Font(name="Calibri",size=11,color="233245")
            for cell in (a,b):
                cell.alignment=Alignment(vertical="center",wrap_text=True)
                cell.border=Border(bottom=Side(style="hair",color="DDE5EB"))
            ws.row_dimensions[row].height=42 if len(text)>145 else 32
            row+=1
        row+=1
    band(row, "Source: RC1.4 engine — score_components, length_score, plddt_score, exposure_score_from_plddt, build_consensus_df, same_cluster_sets. Presentation metadata are added after analysis.", "EDF2F7", "475569", 30, 10)
    ws.freeze_panes="A8"
    workbook.active=0

IDENTITY = ['File','Consensus_Sequence','Consensus_Residue_Range']
SCORE = ['Reproducibility_Count','Consensus_Base_Score','Reproducibility_Score','Consensus_Total_Score','Consensus_Length_Score','Consensus_pLDDT_Score','Consensus_Contact_Score','Consensus_Exposure_Score','Consensus_HBond_Score','Consensus_Pocket_Count','Consensus_Pocket_Score','Consensus_Structure_Score']
CLASS = ['Consensus_Pocket_Engagement', 'Consensus_Classification_Pocket_Engagement', 'Consensus_Pockets_Unoccupied', 'Consensus_Classification_Spacing_Physical', 'Consensus_Classification_Spacing_Oriented', 'Consensus_Classification_Orientation', 'Consensus_NES_Class', 'Consensus_Extended_Reason']
META = ['Representative_Model_Index','Representative_iPTM','Representative_pTM','AF3_Model_Seeds']
LOG_META = ['iPTM','pTM','AF3_Model_Seeds','Confidence_JSON','Seed_JSON','Metadata_Note']
PALETTE = [('F5E5B7','FFFBEE','493B1B'),('B8DDBF','F0F8F0','173F26'),('B7D4F0','F0F6FC','173D63'),('D5D9DE','F5F6F7','374151')]

def records(ws):
    it=ws.values; keys=next(it,())
    return [dict(zip(keys, row)) for row in it]

def key(row):
    return (row.get('Prediction_Group_ID'), row.get('File'))

def valid_index(v):
    return isinstance(v,int) and not isinstance(v,bool) and 0<=v<=4

def consensus_layout(ws, maps, model_sources):
    """Use the engine's own exported representative index, never infer from scores."""
    cols=[c.value for c in ws[1]]
    if not all(x in cols for x in IDENTITY): return
    old=records(ws)
    representatives=defaultdict(set)
    for row in maps:
        idx=row.get('Pocket_Map_Model_Index')
        if valid_index(idx): representatives[key(row)].add(idx)
    scoring=[c for c in SCORE if c in cols]+[c for c in cols if isinstance(c,str) and (c.startswith('Consensus_HBond_to_') or c.endswith('Groove_RMSD_A'))]
    classification=[c for c in CLASS if c in cols]
    fixed=IDENTITY+scoring+classification
    metadata=META+[c for c in cols if c not in fixed and c not in META]
    order=fixed+metadata
    for row in old:
        k=key(row); indices=representatives[k]
        rep=next(iter(indices)) if len(indices)==1 and row.get('Consensus_Sequence') else None
        sources=model_sources.get(k, [])
        matches=[x for idx,x in sources if idx==rep] if rep is not None else []
        info=matches[0] if len(matches)==1 else {}
        seeds={x.get('AF3_Model_Seeds') for _,x in sources if x.get('AF3_Model_Seeds')}
        row.update(Representative_Model_Index=rep, Representative_iPTM=info.get('iPTM'),Representative_pTM=info.get('pTM'),AF3_Model_Seeds=next(iter(seeds)) if len(seeds)==1 else None)
    # No source cells removed: every original named column and row is retained.
    ws.delete_rows(1,ws.max_row)
    ws.append(order)
    for row in old: ws.append([row.get(c) for c in order])
    from openpyxl.worksheet.dimensions import ColumnDimension
    ws.column_dimensions.clear()
    for group,columns in enumerate([IDENTITY,scoring,classification,metadata]):
        h,b,f=PALETTE[group]
        for name in columns:
            j=order.index(name)+1; letter=get_column_letter(j)
            cell=ws.cell(1,j);cell.fill=PatternFill('solid',fgColor=h);cell.font=Font(name='Calibri',bold=True,color=f);cell.alignment=Alignment(horizontal='center',vertical='center',wrap_text=True)
            width=19
            if 'Sequence' in name:width=34
            elif name=='File':width=32
            elif any(t in name for t in ('Engagement','Reason','Folder','Prefix')):width=38
            elif 'Cluster' in name:width=24
            elif name=='AF3_Model_Seeds':width=24
            ws.column_dimensions[letter].width=width
            if group==3:ws.column_dimensions[letter].outlineLevel=1
            for r in range(2,ws.max_row+1):
                c=ws.cell(r,j);c.fill=PatternFill('solid',fgColor=b)
                if name in ('Representative_iPTM','Representative_pTM'):c.number_format='0.00'
            if name in ('Representative_iPTM','Representative_pTM'):
                cell.comment=Comment('Global AF3 summary confidence from the exact representative model companion JSON. Metadata only; not a chain-pair metric or score input. Blank if absent.','CRM1-NES Finder & Scorer')
            if name=='AF3_Model_Seeds':cell.comment=Comment('Job request modelSeeds, not diffusion indices. Blank if missing or conflicting.','CRM1-NES Finder & Scorer')
            if name=='Representative_Model_Index':cell.comment=Comment('Copied from the original engine Pocket_Map_Model_Index; not inferred from scores.','CRM1-NES Finder & Scorer')
    ws.sheet_properties.outlinePr.summaryRight=False
    ws.sheet_properties.tabColor='1F4E78'
    ws.freeze_panes='D2';ws.row_dimensions[1].height=42;ws.sheet_view.showGridLines=False
    ws.auto_filter.ref=ws.dimensions

# Internal identifiers and source bookkeeping are available in the diagnostic sheets.
_GROUP_BOOKKEEPING = frozenset((
    'Prediction_Group_ID', 'Prediction_Group_Folder', 'Prediction_Group_Prefix',
    'Group_Status', 'Discovered_Models', 'Retained_Models', 'Analysis_Errors',
    '6CIT_Prediction_Group_ID', 'hCRM1_Prediction_Group_ID',
))

def trim_group_bookkeeping(book):
    """Remove duplicate group bookkeeping only after all report metadata are joined."""
    for ws in book.worksheets:
        if ws.title == 'Cross_Scaffold' or ws.title.endswith(('_Consensus', '_PocketMap', '_PerModel')) or ws.title in ('Consensus', 'PocketMap', 'PerModel'):
            header_row = 2 if ws.title.endswith('PerModel') and ws.cell(1,2).value == 'Model_0' else 1
            remove = [c.column for c in ws[header_row] if c.value in _GROUP_BOOKKEEPING]
            if not remove:
                continue
            # Engine merges only model headings before the group metadata. Do not
            # silently shift or corrupt a merged scientific header in other layouts.
            if any(r.max_col >= min(remove) for r in ws.merged_cells.ranges):
                raise ValueError('Unexpected merged header overlapping group metadata: ' + ws.title)
            kept = [i for i in range(1, ws.max_column+1) if i not in remove]
            dims = [(new, copy(ws.column_dimensions[get_column_letter(old)]))
                    for new, old in enumerate(kept, 1)
                    if get_column_letter(old) in ws.column_dimensions]
            for col in reversed(remove):
                ws.delete_cols(col)
            ws.column_dimensions.clear()
            for new, dim in dims:
                letter = get_column_letter(new)
                dim.index = letter
                dim.min = dim.max = new
                ws.column_dimensions[letter] = dim
            if ws.auto_filter.ref:
                from openpyxl.utils.cell import range_boundaries
                a,b,c,d = range_boundaries(ws.auto_filter.ref)
                ws.auto_filter.ref = f'{get_column_letter(a)}{b}:{get_column_letter(c-sum(i<=c for i in remove))}{d}'


def use_source_folder_labels(book):
    """Presentation only, after all scientific joins. Never change group identity.

    File is the exact CIF parent directory name for unique folders. If multiple
    groups have the same name within a scaffold, disambiguate the display label
    with the actual job seed (when available) or a deterministic integer. The
    Source_Folder column is always the literal parent directory name, including
    case, spaces and punctuation. Existing relative paths and group IDs remain
    in the diagnostic worksheets. Windows and POSIX run logs are supported.
    """
    if 'Prediction_Groups' not in book.sheetnames or 'Run_Log' not in book.sheetnames:
        return
    groups = book['Prediction_Groups']; log = book['Run_Log']
    group_rows = records(groups); log_rows = records(log)
    if not group_rows or 'Prediction_Group_ID' not in group_rows[0]:
        return
    def group_key(row):
        return (row.get('Scaffold'), row.get('Prediction_Group_ID'))
    def parent_name(path):
        return ntpath.basename(ntpath.dirname(str(path))) if path else None
    names = defaultdict(set); seeds = defaultdict(set)
    for row in log_rows:
        k = group_key(row)
        name = parent_name(row.get('File'))
        if name: names[k].add(name)
        seed = str(row.get('AF3_Model_Seeds') or '').strip()
        if re.fullmatch(r'[0-9]+', seed): seeds[k].add(seed)
    by_scaffold = defaultdict(list)
    for row in group_rows:
        k = group_key(row)
        candidates = names[k]
        if len(candidates) != 1:
            raise ValueError(f'Cannot resolve exact CIF parent folder for group {k}: {candidates}')
        by_scaffold[k[0]].append((row, next(iter(candidates))))
    labels = {}; source_names = {}
    for scaffold, entries in by_scaffold.items():
        counts = defaultdict(int)
        for _, name in entries: counts[name.casefold()] += 1
        # Reserve all original names, including those with numeric endings.
        used = set(counts)
        for row, name in sorted(entries, key=lambda x: (x[1].casefold(), str(x[0].get('Prediction_Group_Folder')), str(x[0].get('Prediction_Group_Prefix')), str(x[0].get('Prediction_Group_ID')))):
            k = group_key(row); label = name
            if counts[name.casefold()] > 1:
                seed = next(iter(seeds[k])) if len(seeds[k]) == 1 else None
                base = f'{name}_{seed}' if seed else name
                label = base
                i = 1
                while label.casefold() in used:
                    label = f'{base}_{i}'; i += 1
                used.add(label.casefold())
            old_label = row.get('File')
            labels[(scaffold, old_label)] = label
            source_names[(scaffold, old_label)] = name
    def add_source(ws, header_row, title, values):
        col = ws.max_column + 1
        h = ws.cell(header_row, col, title)
        h.fill = PatternFill('solid', fgColor='F5E5B7')
        h.font = Font(name='Calibri', bold=True, color='493B1B')
        h.alignment = Alignment(wrap_text=True, vertical='center')
        h.comment = Comment('Exact immediate parent directory of the original CIF file(s). Never shortened or suffixed.', 'CRM1-NES Finder & Scorer')
        ws.column_dimensions[get_column_letter(col)].width = 45
        for i, value in enumerate(values, header_row + 1):
            cell = ws.cell(i, col, value)
            cell.fill = PatternFill('solid', fgColor='FFFBEE')
        if ws.auto_filter.ref:
            from openpyxl.utils.cell import range_boundaries
            a,b,c,d = range_boundaries(ws.auto_filter.ref)
            ws.auto_filter.ref = f'{get_column_letter(a)}{b}:{get_column_letter(col)}{d}'
    def update(ws, header, label_field, scaffold, source_field):
        cols = {c.value:c.column for c in ws[header] if c.value is not None}
        if label_field not in cols: return
        col = cols[label_field]; values = []
        for r in range(header+1, ws.max_row+1):
            cell = ws.cell(r,col)
            sc = ws.cell(r,cols['Scaffold']).value if scaffold is None and 'Scaffold' in cols else scaffold
            k = (sc, cell.value)
            values.append(source_names.get(k))
            if k in labels: cell.value = labels[k]
        add_source(ws, header, source_field, values)
        if label_field == 'File':
            dim = ws.column_dimensions[get_column_letter(col)]
            dim.width = max(dim.width or 0, min(55, max((len(str(ws.cell(r,col).value or '')) for r in range(header+1,ws.max_row+1)), default=0)+2))
    for sc in ('6CIT', 'hCRM1'):
        for suffix in ('PerModel','Consensus','PocketMap'):
            title = f'{sc}_{suffix}'
            if title in book.sheetnames:
                ws = book[title]
                header = 2 if suffix == 'PerModel' and ws.cell(1,2).value == 'Model_0' else 1
                update(ws, header, 'File', sc, 'Source_Folder')
    if 'Cross_Scaffold' in book.sheetnames:
        ws = book['Cross_Scaffold']
        for sc in ('6CIT','hCRM1'):
            update(ws, 1, f'{sc}_File', sc, f'{sc}_Source_Folder')
    update(groups, 1, 'File', None, 'Source_Folder')
    # Run_Log.File is the full original coordinate path; never rewrite it.
    cols = {c.value:c.column for c in log[1] if c.value is not None}
    for r, row in enumerate(log_rows, 2):
        k = (row.get('Scaffold'), row.get('Group_File_Label'))
        if k in labels: log.cell(r, cols['Group_File_Label'], labels[k])
    add_source(log, 1, 'Source_Folder', [parent_name(row.get('File')) for row in log_rows])

def format_report(path, *, sources=None):
    """Apply once after a successful analysis. Sources for manifest/single mode are explicit (model index, path) pairs."""
    path=Path(path);book=load_workbook(path)
    if 'README' in book.sheetnames: raise ValueError('Workbook is already formatted')
    grouped=defaultdict(list)
    if 'Run_Log' in book.sheetnames:
        log=book['Run_Log']; rows=records(log)
        if 'Used_In_PerModel' in [c.value for c in log[1]]:
            col=log.max_column+1
            for j,name in enumerate(LOG_META,col):log.cell(1,j,name)
            for i,row in enumerate(rows,2):
                info=read_af3_json_metadata(str(row.get('File') or ''))
                for j,name in enumerate(LOG_META,col):log.cell(i,j,info.get(name))
                if row.get('Used_In_PerModel') is True:
                    grouped[(row.get('Prediction_Group_ID'),row.get('Group_File_Label'))].append((row.get('Model_Index'),info))
            for j in range(col,col+len(LOG_META)):
                cell=log.cell(1,j);cell.fill=PatternFill('solid',fgColor='D5D9DE');cell.font=Font(bold=True,color='374151');cell.alignment=Alignment(wrap_text=True,vertical='center');log.column_dimensions[get_column_letter(j)].width=24 if j<col+3 else 45
    for ws in list(book.worksheets):
        if ws.title=='Consensus' or ws.title.endswith('_Consensus'):
            name=ws.title.replace('Consensus','PocketMap')
            maps=records(book[name]) if name in book.sheetnames else []
            if sources is not None:
                for row in records(ws):grouped[key(row)]=[(idx,read_af3_json_metadata(str(p))) for idx,p in sources]
            consensus_layout(ws,maps,grouped)
    trim_group_bookkeeping(book)
    use_source_folder_labels(book)
    _write_readme_worksheet(book)
    # Write atomically: a formatting failure leaves the original engine output intact.
    fd,tmp=tempfile.mkstemp(suffix='.xlsx',dir=path.parent);os.close(fd)
    try:
        book.save(tmp);os.replace(tmp,path)
    finally:
        book.close()
        if os.path.exists(tmp):os.unlink(tmp)
