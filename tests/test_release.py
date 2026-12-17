"""Checks for the frozen manuscript distribution and its public notebook."""
import hashlib,json,unittest
from pathlib import Path
from crm1_nes import cli
from crm1_nes import NES_CRM1_AIO_v3_0_RC1_4_Manuscript as engine
ROOT=Path(__file__).resolve().parents[1]
class ReleaseTests(unittest.TestCase):
    def test_frozen_engine_and_references(self):
        self.assertEqual(engine.__version__,'3.0.0-rc1.4-manuscript-p0.1')
        self.assertEqual(engine.SCORING_SCHEMA_VERSION,'2.6')
        self.assertEqual(engine.CLASSIFICATION_SCHEMA_VERSION,'2.7.6-rc1.4-p0.1')
        self.assertIs(cli.get_engine('rc14'),engine)
        self.assertEqual(set(cli.ENGINES),{'rc14'})
        for line in (ROOT/'SHA256SUMS.txt').read_text().splitlines():
            digest,name=line.split(maxsplit=1)
            self.assertEqual(hashlib.sha256((ROOT/name).read_bytes()).hexdigest(),digest)
            installed=Path(engine.__file__).parent/Path(name).relative_to('src/crm1_nes')
            self.assertEqual(hashlib.sha256(installed.read_bytes()).hexdigest(),digest)
        engine.validate_release_configuration()
    def test_public_notebook(self):
        nb=json.loads((ROOT/'notebooks/CRM1_NES_Finder_Scorer.ipynb').read_text(encoding='utf-8'))
        sources=[''.join(c['source']) for c in nb['cells']]
        for i,c in enumerate(nb['cells']):
            if c['cell_type']=='code':compile(sources[i],f'cell{i}','exec')
        self.assertIn('CRM1-NES-Finder-Scorer-V1.0',sources[2])
        self.assertIn('private_repository = False',sources[2])
        self.assertIn("userdata.get('GITHUB_TOKEN')",sources[2])
        self.assertIn('feace5baef99df4fb50f021bbc9e2f172eea7028ee150d2e4b396d7a8e78f83a',sources[2])
        self.assertIn("('NES class','Consensus_NES_Class')",sources[6])
        self.assertNotIn('Consensus_P0_P4_Classification',sources[6])
    def test_manuscript_register(self):
        # Original RC1.4 treats an off-register P0 as supplemental, not a veto.
        physical=[(0,1,'L'),(1,5,'M'),(2,9,'I'),(3,12,'L'),(4,14,'F')]
        seq=['G']*14
        for _,r,aa in physical:seq[r-1]=aa
        indices=[r-1 for _,r,_ in physical]
        self.assertEqual(engine._classify_from_register(''.join(seq),physical,[3,3,2,1],indices,'forward')[0],'1a')
if __name__=='__main__':unittest.main()
