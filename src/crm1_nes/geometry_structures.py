"""Structure loading and conservative confidence handling."""
from pathlib import Path
import math
from Bio.PDB import MMCIFParser, PDBParser, MMCIF2Dict
from . import NES_CRM1_AIO_v3_0_RC1_4_Manuscript as core

EXTENSIONS = {'.cif', '.mmcif', '.pdb', '.ent'}

def load_structure(path, model_index=None):
    path = Path(path)
    if path.suffix.lower() not in EXTENSIONS:
        raise ValueError(f'Unsupported structure extension: {path.suffix}')
    cif = path.suffix.lower() in {'.cif','.mmcif'}
    parser = MMCIFParser(QUIET=True) if cif else PDBParser(QUIET=True, PERMISSIVE=False)
    models = list(parser.get_structure(path.stem, str(path)).get_models())
    if model_index is None and len(models) != 1:
        raise ValueError('Multiple coordinate models: explicitly select a zero-based --model-index or split into files.')
    index = 0 if model_index is None else model_index
    if index < 0 or index >= len(models):
        raise ValueError(f'Model index {index} out of range (0..{len(models)-1})')
    raw = MMCIF2Dict.MMCIF2Dict(str(path)) if cif else {}
    return models[index], raw, index

def _col(raw, name):
    v = raw.get(name, [])
    return v if isinstance(v,list) else [v]

def _number(v):
    try:
        n = float(v)
        return n if math.isfinite(n) and 0 <= n <= 100 else None
    except (ValueError, TypeError):
        return None

def modelcif_plddt(raw, model):
    """Map explicitly named pLDDT local metrics via label->author atom-site identifiers.

    Unrecognized, conflicting, or incomplete data remain missing; no scaling guessed.
    """
    ids = _col(raw,'_ma_qa_metric.id')
    names = _col(raw,'_ma_qa_metric.name')
    types = _col(raw,'_ma_qa_metric.type')
    modes = _col(raw,'_ma_qa_metric.mode')
    def norm(x): return str(x).lower().replace(' ','').replace('-','').replace('_','')
    local_ids = set()
    for i, mid in enumerate(ids):
        name = norm(names[i]) if i < len(names) else ''
        typ = norm(types[i]) if i < len(types) else ''
        mode = modes[i].lower() if i < len(modes) else ''
        if mode == 'local' and (name == 'plddt' or typ == 'plddt' or typ == 'predictedlddt'):
            local_ids.add(mid)
    if not local_ids: return {}
    if len(local_ids) != 1: raise ValueError('Multiple local pLDDT metrics; select explicit B-factor or geometry mode instead.')
    # Model serial from mmCIF, not Biopython zero-based index.
    serial = str(model.serial_num)
    qa_keys = ['model_id','label_asym_id','label_seq_id','metric_id','metric_value']
    qa = {}
    for m, ch, seq, metric, value in zip(*[_col(raw,'_ma_qa_metric_local.'+k) for k in qa_keys]):
        if m != serial or metric not in local_ids: continue
        val = _number(value); key=(ch,seq)
        if key in qa and qa[key] != val: raise ValueError('Conflicting ModelCIF pLDDT values.')
        qa[key]=val
    keys = ['pdbx_PDB_model_num','label_asym_id','label_seq_id','auth_asym_id','auth_seq_id','pdbx_PDB_ins_code']
    out={}
    for m,lch,ls,ach,aseq,ins in zip(*[_col(raw,'_atom_site.'+k) for k in keys]):
        if m != serial or (lch,ls) not in qa: continue
        try: key=(ach,int(aseq), ' ' if ins in ('.','?','') else ins)
        except ValueError: continue
        val=qa[(lch,ls)]
        if key in out and out[key] != val: raise ValueError('Conflicting label-to-author confidence mapping.')
        out[key]=val
    return out

def confidence_values(raw, model, mode):
    experimental = bool(raw.get('_exptl.method'))
    if mode == 'bfactor-plddt':
        if experimental: raise ValueError('Experimental mmCIF metadata detected; refusing to treat B-factors as pLDDT.')
        return {(c.id,r.id[1],r.id[2]):_number(r['CA'].bfactor) for c in model for r in core.aa_residues(c) if 'CA' in r}, 'user-declared C-alpha B-factor pLDDT'
    if mode == 'none': return {}, 'not used (geometry mode)'
    if experimental:
        if mode == 'modelcif': raise ValueError('Experimental mmCIF metadata detected.')
        return {}, 'experimental metadata; B-factors not interpreted as pLDDT'
    values=modelcif_plddt(raw, model)
    if mode == 'modelcif' and not values: raise ValueError('No supported residue-level ModelCIF pLDDT found.')
    return values, 'ModelCIF explicitly named local pLDDT' if values else 'unavailable or unverified; B-factors not used'

def check_chain(chain):
    """Do not silently collapse insertion codes or nonstandard residue IDs."""
    residues=core.aa_residues(chain)
    seen=set()
    for r in residues:
        if r.id[0] != ' ' or r.id[2] != ' ' or r.id[1] in seen:
            raise ValueError(f'Chain {chain.id}: insertion code, modified amino acid, or duplicate residue number at {r.id}; polymer-position normalization is not implemented yet.')
        if 'CA' not in r or r.is_disordered()==2 or any(not all(math.isfinite(float(x)) for x in a.coord) for a in r):
            raise ValueError(f'Chain {chain.id}: invalid/missing CA or disordered residue identity at {r.id}')
        seen.add(r.id[1])
    return residues

_SIDE = {'L':{'CB','CG','CD1','CD2'},'I':{'CB','CG1','CG2','CD1'},'V':{'CB','CG1','CG2'},'F':{'CB','CG','CD1','CD2','CE1','CE2','CZ'},'M':{'CB','CG','SD','CE'}}
def incomplete_anchor_residues(residues):
    return [f'{core.three_to_one_safe(r.resname)}{r.id[1]}' for r in residues if (req:=_SIDE.get(core.three_to_one_safe(r.resname))) and not req.issubset({a.name for a in r.get_atoms()})]
