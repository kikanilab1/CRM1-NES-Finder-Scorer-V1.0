__version__ = "3.0.0rc14.post1"

# Original manuscript source retained for historical reproduction. Packaged
# workflows apply the separately versioned P0 correction before consensus.
from . import NES_CRM1_AIO_v3_0_RC1_4_Manuscript as _engine
from . import p0_policy as _p0
from .schematic import save_pocket_schematic_png as _render_schematic
from .groove import save_groove_map_png as _render_groove

_engine.classify_candidate_from_scoring = _p0.classify_candidate_from_scoring
_engine.CLASSIFICATION_SCHEMA_VERSION = _p0.SCHEMA
_engine.__version__ = _p0.VERSION
_engine.save_pocket_schematic_png = _render_schematic

_engine.save_groove_map_png = _render_groove

# Output-only naming adapter; scientific analysis remains in the frozen engine.
from .plot_paths import process_cif_task as _named_worker
_engine._process_cif_task = _named_worker
