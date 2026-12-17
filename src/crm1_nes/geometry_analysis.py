"""Universal orchestration around the unmodified manuscript scientific core."""
from pathlib import Path
from functools import lru_cache
from . import NES_CRM1_AIO_v3_0_RC1_4_Manuscript as core
from .geometry_structures import load_structure, confidence_values, check_chain, incomplete_anchor_residues

REF_DIR=Path(__file__).parent/'references'
@lru_cache(maxsize=1)
def references():
    core.validate_release_configuration()
    return {'6CIT':core.derive_6cit_reference(str(REF_DIR/'6CIT.cif')), 'hCRM1':core.derive_3gjx_reference(str(REF_DIR/'3GJX.cif'))}

def alignment_stats(ref, seq):
    if not seq: return 0.,0.,0.
    al=core._ALIGNER.align(ref.crm1_sequence,seq)[0]
    pairs=[(i,j) for (a,b),(c,d) in zip(*al.aligned) for i,j in zip(range(a,b),range(c,d))]
    n=len(pairs)
    return (sum(ref.crm1_sequence[i]==seq[j] for i,j in pairs)/n if n else 0., n/len(ref.crm1_sequence), n/len(seq))

def recognize(model, refs, receptor=None, reference='auto'):
    matches=[]
    for chain in model:
        if receptor is not None and chain.id != receptor: continue
        seq,_=core.sequence_and_residues(chain)
        if len(seq)<200: continue
        for name,ref in refs.items():
            if reference!='auto' and name!=reference: continue
            ident,cov,tcov=alignment_stats(ref,seq)
            if ident>=.70 and cov>=.65:
                matches.append(dict(chain=chain.id, reference=name, identity=ident, coverage=cov,target_coverage=tcov, similarity=ident*cov))
    if not matches: raise ValueError('No compatible CRM1 chain (development gate: identity >=70%, reference coverage >=65%).')
    chains={x['chain'] for x in matches}
    if len(chains)!=1: raise ValueError(f'Multiple CRM1-like chains {sorted(chains)}; specify --crm1-chain and cargo chains if needed.')
    check_chain(model[next(iter(chains))])
    for hit in matches:
        geom=core.target_geometry(refs[hit['reference']],model[hit['chain']]); hit['geometry']=geom
        hit['fit_rmsd']=geom['fit_rmsd_A']
    matches.sort(key=lambda x:(-x['similarity'],x['fit_rmsd'],x['reference']))
    top=matches[0]
    # A near tie is not a scaffold identification. Explicit override required.
    if len(matches)>1 and abs(top['similarity']-matches[1]['similarity'])<.005:
        if abs(top['fit_rmsd']-matches[1]['fit_rmsd'])<.25:
            raise ValueError('Reference assignment ambiguous; specify --reference 6CIT or hCRM1.')
        top=min(matches,key=lambda x:x['fit_rmsd'])
    return top

def analyze(path, *, confidence='auto', receptor=None, reference='auto', cargo=None, model_index=None):
    model,raw,index=load_structure(path,model_index)
    refs=references(); hit=recognize(model,refs,receptor,reference); ref=refs[hit['reference']]
    crm=model[hit['chain']]; geom=hit['geometry']
    # Scan all remaining protein chains by default. Explicitly selecting cargo is recommended for complex assemblies.
    chains=core._choose_scan_chains(model,crm.id,(),cargo)
    if not chains: raise ValueError('No cargo chains to scan.')
    vals, provenance=confidence_values(raw,model,confidence)
    candidates=[]; hydrophobes=[]; warnings=[]
    # Bio.PDB selects the highest-occupancy atom conformer (first on ties).
    # Expose that choice and mark affected geometry provisional.
    altloc_chains=[cid for cid in (crm.id,*chains) if any(a.is_disordered() for r in core.aa_residues(model[cid]) for a in r)]
    if altloc_chains: warnings.append('Alternate atom locations in '+','.join(altloc_chains)+'; Bio.PDB highest-occupancy atom conformers used (first on ties). Inspect alternate conformations.')
    if len(chains)>1 and not cargo: warnings.append('All non-receptor protein chains scanned, including possible accessory proteins; review chain assignments.')
    if len(geom['support_sites'])!=len(ref.support_sites): warnings.append('Incomplete mapped polar-contact sites; geometry scores provisional.')
    expected=sum(core.CRM1_ALIGNMENT_RANGE[0]<=n<=core.CRM1_ALIGNMENT_RANGE[1] for n in ref.crm1_residue_numbers if n is not None)
    fit_cov=geom['matched_fit_residues']/expected
    if fit_cov<.85: warnings.append('Incomplete local groove alignment; geometry scores provisional.')
    if geom['fit_rmsd_A']>3: warnings.append('Groove RMSD >3 A; reference geometry compatibility unvalidated.')
    for pocket in core.ALL_POCKETS:
        if len(geom['lining_residues'][pocket]) < len(ref.pocket_lining_residues[pocket]): warnings.append(f'{pocket}: incomplete pocket-lining residue mapping.')
    for chain_id in chains:
        residues=check_chain(model[chain_id]); missing=incomplete_anchor_residues(residues)
        if missing: warnings.append(f'{chain_id}: incomplete hydrophobic side chains ({len(missing)}); candidates provisional.')
        # The frozen scorer reads CA B-factor. Supply only verified confidence, in memory.
        for r in residues:
            v=vals.get((chain_id,r.id[1],r.id[2])); r['CA'].set_bfactor(v if v is not None else 0.)
        cs,hs,_=core._analyze_one_contributing_chain(model[chain_id],chain_id,geom['centers'],geom['groove_residues'],crm,geom['support_sites'],core.POCKET_CUTOFF,core.GROOVE_CUTOFF)
        hydrophobes.extend(hs)
        for c in cs:
            group=c['group']; observed=sum(vals.get((chain_id,r.id[1],r.id[2])) is not None for r in group)
            c['Confidence_Source']=provenance; c['Confidence_Coverage']=observed/len(group)
            c['NES_Geometry_Score_15']=c['Base_Score']-c['pLDDT_Score']-c['Exposure_Score']
            c['Geometry_Score_Max']=15
            c['Geometry_Quality']='provisional' if warnings or len(group)!=c['Length'] else 'mapped'
            c['Residue_Coverage']=len(group)/c['Length']
            if observed!=len(group):
                for k in ['Avg_pLDDT','pLDDT_Score','Exposure_Score','Base_Score']: c[k]=None
            c['Base_Score_Max']=18 if c['Base_Score'] is not None else None
        candidates.extend(cs)
    # Mixed-confidence candidates ranked on common geometry, not missing confidence as zero.
    use_base=all(c['Base_Score'] is not None for c in candidates)
    candidates.sort(key=lambda c:(c['Geometry_Score'],c['Pocket_Count'],c['Base_Score'] if use_base else c['NES_Geometry_Score_15'],c['Length']),reverse=True)
    for i,c in enumerate(candidates,1):
        c['Candidate_ID']=i; c['Scanned_Chains']=','.join(chains)
        if warnings: c['Geometry_Quality']='provisional'
    return {'candidates':candidates,'selected':candidates[0] if candidates else None,'hydrophobe_distances':hydrophobes,'reference':hit['reference'],'crm1_chain':crm.id,'scanned_chains':chains,'fit_rmsd_A':geom['fit_rmsd_A'],'fit_coverage':fit_cov,'fit_residue_count':geom['matched_fit_residues'],'identity':hit['identity'],'reference_coverage':hit['coverage'],'confidence_source':provenance,'model_index':index,'warnings':warnings,'rank_basis':'legacy base' if use_base else 'geometry-only tie break','support_sites':geom['support_sites'],'groove_by_number':{core.residue_id_int(r):r for r in geom['groove_residues']}}
