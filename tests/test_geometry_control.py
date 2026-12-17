import unittest
from crm1_nes.geometry_analysis import analyze, REF_DIR
class GeometryControl(unittest.TestCase):
    def test_6cit_reference(self):
        r=analyze(REF_DIR/'6CIT.cif',confidence='none',receptor='C',cargo=['D'],reference='6CIT')
        c=r['selected'];self.assertIsNotNone(c);self.assertEqual(c['NES_Class'],'1a');self.assertEqual(c['NES_Geometry_Score_15'],12);self.assertIsNone(c['Base_Score']);self.assertIsNone(c['Avg_pLDDT']);self.assertTrue(any('Alternate atom locations' in w for w in r['warnings']))
        for p in ('P0','P1','P2','P3','P4'):self.assertTrue(c[f'{p}_Classification_Eligible'])
if __name__=='__main__':unittest.main()
