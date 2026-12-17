"""Explicit geometry-only or named ModelCIF pLDDT single-structure analysis."""
import argparse, json
from pathlib import Path
import pandas as pd
from .geometry_analysis import analyze,core
from .cli import digest,REFS
from .structures import parse,validate

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('structure');p.add_argument('--crm1-chain');p.add_argument('--cargo-chains',help='semicolon-separated author chain IDs');p.add_argument('--reference',choices=['auto','6CIT','hCRM1'],default='auto');p.add_argument('--confidence',choices=['none','auto','modelcif','bfactor-plddt'],default='none');p.add_argument('--out',required=True);p.add_argument('--no-plots',action='store_true');a=p.parse_args(argv)
    path=Path(a.structure).resolve();out=Path(a.out).resolve()
    if out.exists():raise ValueError('Output directory already exists')
    result=analyze(path,confidence=a.confidence,receptor=a.crm1_chain,reference=a.reference,cargo=a.cargo_chains.split(';') if a.cargo_chains else None)
    out.mkdir(parents=True)
    rows=[]
    for c in result['candidates']:
        flat=core._candidate_to_flat(c)
        rows.append({k:v for k,v in flat.items() if isinstance(v,(str,int,float,bool,type(None)))} | {k:c.get(k) for k in ['NES_Geometry_Score_15','Geometry_Score_Max','Confidence_Source','Confidence_Coverage','Base_Score_Max','Geometry_Quality','Residue_Coverage']})
    metadata={k:v for k,v in result.items() if k not in ('candidates','selected','groove_by_number','hydrophobe_distances','support_sites')}
    metadata.update(engine=core.__version__,scoring=core.SCORING_SCHEMA_VERSION,classification=core.CLASSIFICATION_SCHEMA_VERSION,input_sha256=digest(path),engine_sha256=digest(core.__file__),reference_hashes={x:digest(REFS/x) for x in ('6CIT.cif','3GJX.cif')})
    pd.DataFrame(rows).to_csv(out/'candidates.csv',index=False)
    core.safe_to_excel_multi({'Selected':pd.DataFrame(rows[:1]),'Candidates':pd.DataFrame(rows),'Run_Log':pd.DataFrame([{'Field':k,'Value':json.dumps(v,default=str)} for k,v in metadata.items()])},str(out/'geometry_results.xlsx'))
    from .reporting import format_report
    format_report(out/'geometry_results.xlsx')
    if result['selected'] and not a.no_plots:
        core.save_groove_map_png(str(out/'groove.png'),result['selected'],result['groove_by_number'],result['support_sites'],path.stem)
        core.save_pocket_schematic_png(str(out/'pockets.png'),result['selected'],path.stem)
    (out/'provenance.json').write_text(json.dumps(metadata,indent=2,default=str))
    print('Completed:',out,'; /15 geometry score; no consensus /23 score in this mode')
