"""Input adapters, not scientific algorithms. Preserve author IDs and coordinates."""
from pathlib import Path
import math
from Bio.PDB import MMCIFParser, PDBParser, MMCIFIO
from Bio.PDB.Polypeptide import is_aa
from . import NES_CRM1_AIO_v3_0_RC1_4_Manuscript as e

def parse(path):
    path=Path(path)
    parser = PDBParser(QUIET=True, PERMISSIVE=False) if path.suffix.lower()=='.pdb' else MMCIFParser(QUIET=True)
    s=parser.get_structure('input',str(path))
    if len(list(s.get_models()))!=1: raise ValueError(f'{path}: exactly one structural model per file required')
    return s

def validate(s, receptor, cargo):
    model=next(s.get_models())
    for chain in (receptor,*cargo):
        if chain not in model or not e.aa_residues(model[chain]): raise ValueError(f'Missing protein chain {chain!r}; available: {list(model.child_dict)}')
        for residue in model[chain]:
            if not is_aa(residue,standard=False): continue
            # The frozen engine keys by integer author residue numbers.
            if residue.id[0]!=' ' or residue.id[2]!=' ' or residue.is_disordered(): raise ValueError(f'Unsupported modified/inserted/disordered protein residue {chain}:{residue.id}')
            if 'CA' not in residue: raise ValueError(f'Missing C-alpha: {chain}:{residue.id}')
            for atom in residue:
                if atom.is_disordered() or not all(math.isfinite(float(x)) for x in atom.coord): raise ValueError(f'Disordered or invalid atom {chain}:{residue.id}')
            if chain in cargo:
                value=float(residue['CA'].get_bfactor())
                if not math.isfinite(value) or not 0<=value<=100: raise ValueError(f'Invalid declared pLDDT: {chain}:{residue.id}')

def signature(s, chains):
    m=next(s.get_models())
    return [(cid,r.id,r.resname,a.id,a.element,tuple(float(x) for x in a.coord),float(a.bfactor),a.occupancy) for cid in chains for r in m[cid] for a in r]

def normalize(path, s, dest, receptor, cargo):
    """mmCIF passes through; PDB -> mmCIF only if parsed selected chains match exactly."""
    if Path(path).suffix.lower()!='.pdb': return Path(path)
    if any(not c.strip() for c in (receptor,*cargo)): raise ValueError('Blank PDB chain IDs unsupported; assign named chains first')
    io=MMCIFIO();io.set_structure(s);io.save(str(dest))
    converted=parse(dest);validate(converted,receptor,cargo)
    if signature(s,(receptor,*cargo))!=signature(converted,(receptor,*cargo)):
        raise ValueError('PDB to mmCIF conversion changed selected-chain atom data; refusing analysis')
    return dest
