"""Single CLI for the desktop, GitHub and notebook distributions."""
import argparse, hashlib, json, sys, multiprocessing, os, math
from pathlib import Path
from importlib import import_module

PACKAGE=Path(__file__).resolve().parent
REFS=PACKAGE/'references'
ENGINES={'rc14':'NES_CRM1_AIO_v3_0_RC1_4_Manuscript'}
def get_engine(mode):
    return import_module('.'+ENGINES[mode],__package__)
def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def native(mode, args):
    e=get_engine(mode)
    if '--version' in args or '-h' in args or '--help' in args:
        e.main(args);return
    if '--confirm-plddt' not in args:
        raise SystemExit('Standard scoring requires verified 0–100 C-alpha pLDDT. Add --confirm-plddt, or use geometry mode.')
    args=list(args);args.remove('--confirm-plddt')
    for flag,name in [('--reference-6cit','6CIT.cif'),('--reference-3gjx','3GJX.cif')]:
        if not any(x==flag or x.startswith(flag+'=') for x in args): args.extend([flag,str(REFS/name)])
    parsed=e.parse_args(args)
    if not parsed.root_folder and not parsed.input_cif:
        chosen=e._interactive_root()
        if not chosen: raise SystemExit('No input folder selected')
        args += ['--root-folder',chosen]
        parsed=e.parse_args(args)
    if not parsed.output:
        directory=Path(parsed.root_folder) if parsed.root_folder else Path(parsed.input_cif).parent
        output_name=e.DEFAULT_UNIFIED_WORKBOOK if parsed.root_folder else 'NES_CRM1_single_model.xlsx'
        args += ['--output',str(directory/output_name)]
        parsed=e.parse_args(args)
    if parsed.output:
        output=Path(parsed.output).resolve();output.parent.mkdir(parents=True,exist_ok=True)
    else:
        output=None
    # Preflight explicit files: reject experimental structures and non-finite pLDDT.
    # The original AF3 input and seed-discovery rules remain unchanged.
    files=[parsed.input_cif] if parsed.input_cif else e.discover_model_cifs(parsed.root_folder) if parsed.root_folder else []
    if (parsed.input_cif or parsed.root_folder) and not files:
        raise SystemExit('No canonical AF3 model files found. Use manifest for arbitrary file names.')
    for f in files:
        raw=e.MMCIF2Dict.MMCIF2Dict(str(f))
        if raw.get('_exptl.method'): raise SystemExit(f'Experimental metadata: {f}; use geometry mode.')
        names=raw.get('_atom_site.label_atom_id',[]); values=raw.get('_atom_site.B_iso_or_equiv',[])
        if isinstance(names,str): names=[names]
        if isinstance(values,str): values=[values]
        try:
            ca=[float(v) for n,v in zip(names,values) if n=='CA']
            if len(names)!=len(values) or not ca or any(not math.isfinite(v) or not 0<=v<=100 for v in ca): raise ValueError('missing or out-of-range values')
        except (ValueError,TypeError): raise SystemExit(f'Invalid C-alpha B-factor pLDDT in {f}; use geometry mode or verify your inputs.')
    e.main(args)
    if output and output.exists():
        from .reporting import format_report
        sources=None
        if parsed.input_cif:
            index=e.model_index_from_filename(Path(parsed.input_cif).name)
            sources=[(index if index is not None else 0, parsed.input_cif)]
        format_report(output,sources=sources)
        metadata={'engine':e.__version__,'scoring':e.SCORING_SCHEMA_VERSION,'classification':e.CLASSIFICATION_SCHEMA_VERSION,'engine_sha256':digest(e.__file__),'active_module_sha256':{n:digest(PACKAGE/n) for n in ('__init__.py','p0_policy.py','schematic.py','groove.py','reporting.py','plot_paths.py')},'references':{name:digest(path) for name,path in [('6CIT',parsed.reference_6cit),('3GJX',parsed.reference_3gjx)] if path and Path(path).is_file()},'confidence':'user-confirmed C-alpha B-factor pLDDT','arguments':args}
        output.with_suffix('.provenance.json').write_text(json.dumps(metadata,indent=2),encoding='utf-8')

def main(argv=None):
    multiprocessing.freeze_support()
    args=list(sys.argv[1:] if argv is None else argv)
    if not args or args[0] in ('-h','--help'):
        print('CRM1-NES Finder & Scorer RC1.4\n  crm1-nes analyze --root-folder PATH --confirm-plddt [options]\n  crm1-nes manuscript --root-folder PATH --confirm-plddt [options]\n  crm1-nes manifest --help\n  crm1-nes geometry --help\n  crm1-nes desktop\n  crm1-nes --version');return
    command=args.pop(0)
    if command=='--version': print(get_engine('rc14').__version__);return
    if command in ('analyze','manuscript'): native('rc14',args)
    elif command=='manifest':
        from .manifest import main as run
        run(args)
    elif command=='geometry':
        from .geometry_cli import main as run
        run(args)
    elif command=='desktop':
        from .desktop import main as run
        run()
    else: raise SystemExit('Unknown command: '+command+' (use --help)')
if __name__=='__main__':main()
