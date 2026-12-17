"""General-mode orchestration for the frozen RC1.4 engine."""
import argparse,csv,hashlib,json,platform,sys,tempfile
from collections import defaultdict
from pathlib import Path
from importlib.metadata import version
import pandas as pd
from . import NES_CRM1_AIO_v3_0_RC1_4_Manuscript as e
from .structures import parse,validate,normalize

FIELDS=('group_id','structure','scaffold','crm1_chain','cargo_chains','model_index','confidence_source')
ENGINE_SHA='feace5baef99df4fb50f021bbc9e2f172eea7028ee150d2e4b396d7a8e78f83a'
def digest(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def load_manifest(path):
    path=Path(path).resolve();groups=defaultdict(list);seen=set()
    with path.open(encoding='utf-8-sig',newline='') as f:
        reader=csv.DictReader(f)
        if not set(FIELDS)<=set(reader.fieldnames or []): raise ValueError('Missing manifest columns: '+', '.join(FIELDS))
        for row in reader:
            row={k:(row[k] or '').strip() for k in FIELDS}
            if not all(row.values()): raise ValueError('Empty required manifest value')
            row['structure']=(path.parent/row['structure']).resolve()
            if row['structure'].suffix.lower() not in ('.cif','.mmcif','.pdb') or not row['structure'].is_file(): raise ValueError('Existing CIF/mmCIF/PDB required: '+str(row['structure']))
            row['scaffold']={'auto':'auto','6cit':'6CIT','hcrm1':'hCRM1','3gjx':'hCRM1'}.get(row['scaffold'].lower())
            if row['scaffold'] is None: raise ValueError('Reference choice must be auto, 6CIT or 3GJX/hCRM1')
            if row['confidence_source']!='plddt_bfactor': raise ValueError('Verified pLDDT B-factor declaration required; other confidence inputs are not implemented')
            row['model_index']=int(row['model_index'])
            if row['model_index'] not in range(5): raise ValueError('Model index must be 0–4')
            row['cargo_chains']=tuple(x.strip() for x in row['cargo_chains'].split(';'))
            if '' in row['cargo_chains'] or len(set(row['cargo_chains']))!=len(row['cargo_chains']) or row['crm1_chain'] in row['cargo_chains']: raise ValueError('Invalid chain assignments')
            key=(row['group_id'],row['model_index'])
            if key in seen: raise ValueError('Duplicate group/model index: '+str(key))
            seen.add(key);groups[row['group_id']].append(row)
    if not groups: raise ValueError('Empty manifest')
    for group,rows in groups.items():
        if not 1 <= len(rows) <= 5: raise ValueError(f'{group}: use one to five models from the same prediction group')
        if len({(x['scaffold'],x['crm1_chain'],x['cargo_chains']) for x in rows})!=1: raise ValueError(f'{group}: inconsistent reference or chain IDs; consistent IDs required within a consensus group')
        if len({digest(x['structure']) for x in rows})!=len(rows): raise ValueError(f'{group}: byte-identical duplicate structures')
    return groups

def preflight(row):
    s=parse(row['structure']);
    if row['structure'].suffix.lower() in ('.cif','.mmcif') and e.MMCIF2Dict.MMCIF2Dict(str(row['structure'])).get('_exptl.method'):
        raise ValueError('Experimental mmCIF metadata detected; use geometry mode, not pLDDT scoring')
    validate(s,row['crm1_chain'],row['cargo_chains']);return s

def select_reference(row,s,refs):
    chain=next(s.get_models())[row['crm1_chain']];seq,_=e.sequence_and_residues(chain)
    identities={k:e._sequence_identity(v.crm1_sequence,seq) for k,v in refs.items()}
    choice=row['scaffold']
    if choice=='auto':
        if set(refs)!={'6CIT','hCRM1'}: raise ValueError('Automatic reference selection requires both 6CIT and 3GJX')
        ranked=sorted(identities,key=identities.get,reverse=True)
        # Existing RC1.4 sequence-identity fallback thresholds; no chain-count heuristic.
        if identities[ranked[0]]<0.70 or identities[ranked[0]]-identities[ranked[1]]<0.10:
            raise ValueError(f'Ambiguous reference for supplied CRM1 chain: {identities}. Choose 6CIT or 3GJX explicitly.')
        choice=ranked[0]
    if choice not in refs: raise ValueError(f'Missing required reference {choice}')
    if identities[choice]<0.70: raise ValueError(f'CRM1 sequence identity below existing RC1.4 70% verification threshold: {identities}')
    geometry=e.target_geometry(refs[choice],chain)
    if not geometry['groove_residues'] or any(not geometry['lining_residues'][p] for p in e.ALL_POCKETS): raise ValueError('Incomplete groove/pocket mapping; review supplied CRM1 chain')
    return choice,{'reference':choice,'identities':identities,'groove_rmsd_A':geometry['fit_rmsd_A'],'fit_residues':geometry['matched_fit_residues'],'mapped_support_sites':len(geometry['support_sites'])}

def chain_register(s,row):
    m=next(s.get_models());return tuple((c,tuple((r.id,r.resname) for r in e.aa_residues(m[c]))) for c in (row['crm1_chain'],*row['cargo_chains']))

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--manifest',required=True);p.add_argument('--reference-6cit');p.add_argument('--reference-3gjx');p.add_argument('--out',required=True);p.add_argument('--validate-only',action='store_true');p.add_argument('--no-plots',action='store_true');a=p.parse_args(argv)
    if digest(e.__file__)!=ENGINE_SHA: raise RuntimeError('Frozen engine checksum mismatch')
    e.validate_release_configuration();groups=load_manifest(a.manifest)
    for f in (a.reference_6cit,a.reference_3gjx):
        if f and not Path(f).is_file(): raise ValueError(f'Reference not found: {f}')
    refdir=Path(e.__file__).parent/'references'
    a.reference_6cit=a.reference_6cit or str(refdir/'6CIT.cif')
    a.reference_3gjx=a.reference_3gjx or str(refdir/'3GJX.cif')
    refs=e._derive_available_references(a.reference_6cit,a.reference_3gjx)
    if not refs: raise ValueError('Supply at least one reference CIF; auto needs both')
    out=Path(a.out).resolve();
    if out.exists(): raise ValueError(f'Output already exists: {out}')
    with tempfile.TemporaryDirectory(prefix='crm1_nes_') as tmp:
        prepared=[]
        for n,(group,rows) in enumerate(groups.items(),1):
            entries=[];register=None;chosen=None
            for row in sorted(rows,key=lambda x:x['model_index']):
                s=preflight(row);reg=chain_register(s,row)
                if register is not None and reg!=register: raise ValueError(f'{group}: inconsistent selected-chain residue identities/numbering')
                register=reg;choice,report=select_reference(row,s,refs)
                if chosen is not None and chosen!=choice: raise ValueError(f'{group}: reference changes within consensus group')
                chosen=choice
                normalized=normalize(row['structure'],s,Path(tmp)/f'{n}_{row["model_index"]}.cif',row['crm1_chain'],row['cargo_chains'])
                item={**row,'structure':str(row['structure']),'sha256':digest(row['structure']),'normalized_sha256':digest(normalized),**report}
                print(json.dumps(item),flush=True);entries.append((row,normalized,item))
            prepared.append((n,group,chosen,entries))
        if a.validate_only: print('Preflight passed. Confirm reference choice and mapping metrics; pLDDT semantics remain user-declared.');return
        out.mkdir(parents=True,exist_ok=False)
        provenance={'status':'incomplete','engine_sha256':digest(e.__file__),'scoring':e.SCORING_SCHEMA_VERSION,'classification':e.CLASSIFICATION_SCHEMA_VERSION,'python':sys.version,'platform':platform.platform(),'dependencies':{k:version(k) for k in ['numpy','pandas','matplotlib','biopython','openpyxl']},'manifest_sha256':digest(a.manifest),'references':{k:{'path':str(Path(v).resolve()),'sha256':digest(v)} for k,v in [('6CIT',a.reference_6cit),('hCRM1',a.reference_3gjx)] if v},'groups':[]}
        def record(): (out/'provenance.json').write_text(json.dumps(provenance,indent=2),encoding='utf-8')
        record();summary=[]
        for n,group,chosen,entries in prepared:
            folder=out/f'group_{n:04d}';folder.mkdir();ref=refs[chosen];wide={'File':group};flat=[];candidates=[]
            for row,path,item in entries:
                i=row['model_index'];result=e.analyze_model(str(path),ref,crm1_chain_id=row['crm1_chain'],exclude_chains=(row['crm1_chain'],),scan_chains=row['cargo_chains']);fields=e._selected_to_model_fields(result,ref)
                wide.update({f'Model_{i}_{k}':v for k,v in fields.items()});flat.append({'Group':group,'Model':i,'Reference':chosen,'Candidate_Count':len(result['candidates']),**fields})
                for c in result['candidates']:
                    candidates.append({'Group':group,'Model':i,**{k:v for k,v in e._candidate_to_flat(c).items() if isinstance(v,(str,int,float,bool,type(None)))}})
                if result['selected'] and not a.no_plots:
                    e.save_groove_map_png(str(folder/f'model_{i}_groove.png'),result['selected'],result['groove_by_number'],result['support_sites'],f'{group} | model {i}')
                    e.save_pocket_schematic_png(str(folder/f'model_{i}_pockets.png'),result['selected'],f'{group} | model {i}')
                provenance['groups'].append(item)
            frames={'Model_Results':pd.DataFrame(flat),'Candidates':pd.DataFrame(candidates),'PerModel':pd.DataFrame([wide])}
            if len(entries)>1:
                labels=list(ref.support_sites.values());cons_full=e.build_consensus_df(pd.DataFrame([wide]),labels);cons,pmap=e.split_consensus_outputs(cons_full,labels);frames.update(Consensus=cons,PocketMap=pmap)
                summary.extend(cons.assign(Group=group,Reference=chosen).to_dict('records'))
            else:
                labels=list(ref.support_sites.values());cons_full=e.build_consensus_df(pd.DataFrame([wide]),labels);cons,pmap=e.split_consensus_outputs(cons_full,labels)
                frames.update(Consensus=cons,PocketMap=pmap)
                summary.extend(flat)
            e.safe_to_excel_multi(frames,str(folder/'results.xlsx'))
            from .reporting import format_report
            format_report(folder/'results.xlsx',sources=[(row['model_index'],row['structure']) for row,_,_ in entries]);record()
        pd.DataFrame(summary).to_csv(out/'summary.csv',index=False)
        provenance['status']='complete';record();print(f'Completed: {out}')
if __name__=='__main__': main()
