"""Output-only v27.3 plot naming adapter for the frozen RC1.4 worker."""
import os
import re
from pathlib import Path
from tempfile import TemporaryDirectory
from . import NES_CRM1_AIO_v3_0_RC1_4_Manuscript as engine

_original_worker = engine._process_cif_task

def historical_stem(cif_path, root_folder):
    """Compact protein label + terminal AF3 model number (v27.3 convention)."""
    cif = Path(cif_path)
    match = engine._MODEL_FILE_RE.search(cif.name)
    if match is None:
        raise ValueError(f'Not a canonical AF3 model: {cif.name}')
    prefix = cif.name[:match.start()]
    parent = Path(os.path.relpath(cif.parent, root_folder))
    # Use the AF3 job prefix when available. For generic model_0.cif files,
    # use the project folder, not a nested seed/replicate folder name.
    source = prefix or next((part for part in reversed(parent.parts)
                            if not re.fullmatch(r'(?:seed|replicate|sample|run)[_-]?\d+', part, re.I)),
                           Path(root_folder).name)
    # Do not append hashes to long visible labels.
    protein = engine.compact_protein_label(source, max_length=10000)
    return protein, f'{protein}_model_{int(match.group(1))}', prefix, parent

def plot_destination(cif_path, root_folder, scaffold, output_root):
    protein, stem, prefix, parent = historical_stem(cif_path, root_folder)
    cif = Path(cif_path)
    # Preserve separate physical input folders. Multiple AF3 jobs in the same
    # input directory get separate, original job-prefix subfolders. Duplicate
    # diffusion indices get their own original-file subfolders, not hashes.
    matches = [(f, engine._MODEL_FILE_RE.search(f.name)) for f in cif.parent.iterdir() if f.is_file()]
    matches = [(f, m) for f, m in matches if m is not None]
    prefixes = {f.name[:m.start()] for f, m in matches}
    directory = Path(output_root) / scaffold / (parent if parent.parts else Path(protein))
    if len(prefixes) > 1:
        directory /= prefix or 'unprefixed_models'
    index = engine.model_index_from_filename(cif.name)
    if sum(f.name[:m.start()] == prefix and int(m.group(1)) == index for f, m in matches) > 1:
        directory /= cif.stem
    return directory, stem

def process_cif_task(task):
    cif_path, root_folder, references, scaffold_override, plots_dir = task
    if not plots_dir:
        return _original_worker(task)
    output_root = Path(plots_dir)
    with TemporaryDirectory(prefix='.plot_work_', dir=output_root) as temp:
        result = _original_worker((cif_path, root_folder, references, scaffold_override, temp))
        if not (result.get('plot_file') or result.get('schematic_file')):
            return result
        directory, stem = plot_destination(cif_path, root_folder, result['scaffold'], output_root)
        for key, suffix in (('plot_file', '_selected.png'), ('schematic_file', '_selected_schematic.png')):
            if not result.get(key):
                continue
            target = directory / (stem + suffix)
            try:
                target.parent.mkdir(parents=True, exist_ok=True)
                os.replace(Path(temp) / result[key], target)
                result[key] = str(target.relative_to(output_root))
            except OSError as exc:
                result[key] = None
                result['plot_error'] = f'{type(exc).__name__}: {exc}'
        return result
