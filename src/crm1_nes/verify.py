"""Verify the approved standalone payload and active runtime wiring, without changing science."""
import argparse
import hashlib
import json
import multiprocessing as mp
from pathlib import Path

EXPECTED_MODULES = {'NES_CRM1_AIO_v3_0_RC1_4_Manuscript.py': 'feace5baef99df4fb50f021bbc9e2f172eea7028ee150d2e4b396d7a8e78f83a', '__init__.py': '9763431f6f749190d2a928dca3a1b451c0f8bf4ddd6583b3c3088242b34b08ec', '__main__.py': '772087eebf3a3bd370e75e84dfc1a6d20423712603779edd84b19104fa028bbb', 'cli.py': '1262ae19aa5cc6dba9ba2b6b47a29bd30bf6d73a18fb64936e9d544f45f94056', 'desktop.py': '201c7c732daa8e757a94b2dc2a95ba85624fa71ace62a6d73f6552a9aac058d4', 'geometry_analysis.py': '73e288db5681fefbcb0c5c839d9201e47010c56e100d837d7853fec1f0c8945d', 'geometry_cli.py': '91f7a2ea5e82640c52ba0ca606c5a6a16085a3e0630666af0b3b38a1919e4bd2', 'geometry_structures.py': 'fea0952262a3e710cb57a4ad772c3add47d3762965c0e3d89f92ccb5c8c9dd1a', 'groove.py': '40092034dada1eb3a7234a45e701070a888fd2b26eeec024f97e29383bbf3a64', 'manifest.py': '78dbc662f04641f0bc4a1f61a5f768fa831c82b9cec3598821ee175db98cb00d', 'p0_policy.py': 'b01f701df9ecd24b66d1f287cbb853585a9da41077eaddd64359604f0b47700f', 'plot_paths.py': '467444736566c5e346905000ec5a443cd25be3f9d1ddbbb78984b6706e7236f8', 'reporting.py': '5a92d844ed9b5e7f42d908dfc541f5dd891d221a02f56e605d32486e2f79f348', 'schematic.py': '1dfe43bd8d2bb652706c62c29c4a95484faa624aa1f96fad5e24006b978d5e69', 'structures.py': 'f45fbe29a64a2b14910ca86e6d137d41900ec695f045f5bda2fa0ac229df6b39'}
EXPECTED_REFERENCES = {'3GJX.cif': 'fb8a68617f65571fa756150d0d25c8fa28fb11e44fb597065922b56160cf9a8e', '6CIT.cif': '14a358909ec919c3a2b50e26f3b716c91e8e55639691bd9a4b838ed13bc37648'}
EXPECTED_CLASS_COLUMNS = ['Consensus_Pocket_Engagement', 'Consensus_Classification_Pocket_Engagement', 'Consensus_Pockets_Unoccupied', 'Consensus_Classification_Spacing_Physical', 'Consensus_Classification_Spacing_Oriented', 'Consensus_Classification_Orientation', 'Consensus_NES_Class', 'Consensus_Extended_Reason']

def verify_runtime(expected_path=None):
    from . import NES_CRM1_AIO_v3_0_RC1_4_Manuscript as e, p0_policy, schematic, groove, plot_paths, reporting
    package = Path(__file__).resolve().parent
    if expected_path is not None and package != Path(expected_path).resolve():
        raise RuntimeError(f'Unexpected package location: {package}')
    hashes = {}
    for relative, expected in {**EXPECTED_MODULES, **{'references/'+k:v for k,v in EXPECTED_REFERENCES.items()}}.items():
        actual = hashlib.sha256((package/relative).read_bytes()).hexdigest()
        if actual != expected:
            raise RuntimeError(f'Release checksum mismatch: {relative}')
        hashes[relative] = actual
    if not (e.__version__ == '3.0.0-rc1.4-manuscript-p0.1' and e.SCORING_SCHEMA_VERSION == '2.6' and e.CLASSIFICATION_SCHEMA_VERSION == '2.7.6-rc1.4-p0.1' and e.classify_candidate_from_scoring is p0_policy.classify_candidate_from_scoring and e.save_pocket_schematic_png is schematic.save_pocket_schematic_png and e.save_groove_map_png is groove.save_groove_map_png and e._process_cif_task is plot_paths.process_cif_task and reporting.CLASS == EXPECTED_CLASS_COLUMNS):
        raise RuntimeError('Approved P0 correction, renderers, naming or reporting layout is not active.')
    # Behavioral controls: synthetic register checks, not coordinate validation.
    for reverse in (False, True):
        nums = [322,316,312,309,307] if reverse else [1,7,11,14,16]
        cls = '1a-R' if reverse else '1a'
        for distance in (1.499999,1.5):
            occ = {f'P{i}': {'aa':'L','residue_number':n,'distance_A':distance if i==0 else .7} for i,n in enumerate(nums)}
            candidate = {'NES_Class':cls, 'Extended_Reason':'', 'Classification_Orientation':'reverse' if reverse else 'forward', 'classification_occupancy':occ}
            expected = ('undefined-R' if reverse else 'undefined') if distance < 1.5 else cls
            if p0_policy.apply_p0_policy(candidate)['NES_Class'] != expected:
                raise RuntimeError('P0 boundary behavioral check failed.')
    ext = {'physical_occupancy':{'P4':{'aa':'T','residue_number':651,'classification_eligible':False}},'classification_occupancy':{'P4':{'aa':'T','residue_number':651,'distance_A':.57}}}
    item = schematic.display_pocket_item(ext,'P4')
    if not item.get('classification_eligible') or schematic.pocket_box_style(item,'P4',False)[0].lower() != '#f59e0b':
        raise RuntimeError('Extended A/T anchor behavioral check failed.')
    return {'package':str(package),'engine':e.__version__,'scoring':e.SCORING_SCHEMA_VERSION,'classification':e.CLASSIFICATION_SCHEMA_VERSION,'hashes':hashes,'active_functions':{'classifier':e.classify_candidate_from_scoring.__module__,'schematic':e.save_pocket_schematic_png.__module__,'groove':e.save_groove_map_png.__module__,'worker':e._process_cif_task.__module__},'checks':'passed'}

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--expected-path');ap.add_argument('--spawn',action='store_true');ap.add_argument('--json',action='store_true')
    args=ap.parse_args()
    result=verify_runtime(args.expected_path)
    if args.spawn:
        from crm1_nes.verify import verify_runtime as probe
        with mp.get_context('spawn').Pool(1) as pool:
            worker=pool.apply(probe,(result['package'],))
        if worker!=result: raise RuntimeError('Spawned worker runtime differs from parent.')
        result['spawned_worker']='passed'
    print(json.dumps(result,indent=2) if args.json else f"Verified {result['engine']} | {result['package']} | active P0, renderers, naming, reporting" + (' | spawned worker verified' if args.spawn else ''))

if __name__=='__main__':
    mp.freeze_support();main()
