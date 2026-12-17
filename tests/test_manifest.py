import tempfile, unittest
from pathlib import Path
from crm1_nes.manifest import load_manifest

class ManifestTests(unittest.TestCase):
    def test_group_validation(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);(p/'a.cif').write_text('example');m=p/'manifest.csv'
            header='group_id,structure,scaffold,crm1_chain,cargo_chains,model_index,confidence_source\n'
            row='X,a.cif,hCRM1,A,B,0,plddt_bfactor\n'
            m.write_text(header+row);self.assertEqual(len(load_manifest(m)['X']),1)
            m.write_text(header+row+row)
            with self.assertRaises(ValueError):load_manifest(m)
            m.write_text(header+row.replace('plddt_bfactor','unknown'))
            with self.assertRaises(ValueError):load_manifest(m)
