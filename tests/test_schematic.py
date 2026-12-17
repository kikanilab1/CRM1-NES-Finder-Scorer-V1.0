"""Test display only, including the native multiprocessing spawn path."""
import copy
import multiprocessing as mp
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
from matplotlib.colors import to_rgba
from crm1_nes import NES_CRM1_AIO_v3_0_RC1_4_Manuscript as engine
from crm1_nes import schematic


def metap2_example():
    # Reconstructed from the displayed MetAP2 model, not a coordinate rerun.
    residues = [('V',64,.57,True),('V',67,1.20,True),('L',71,.55,True),('S',74,2.75,False),('L',76,1.38,True)]
    return dict(physical_occupancy={f'P{i}':dict(aa=a,residue_number=r,distance_A=d,classification_eligible=eligible,occupancy_type='Strict hydrophobic Phi' if eligible else 'Non-hydrophobic physical occupant') for i,(a,r,d,eligible) in enumerate(residues)}, Structural_Orientation='forward',Physical_Pocket_Occupancy='P0:V64 | P1:V67 | P2:L71 | P3:S74 | P4:L76',Classification_Pocket_Engagement='P0:V64 | P1:V67 | P2:L71 | P4:L76')


def worker_render(path):
    from crm1_nes import NES_CRM1_AIO_v3_0_RC1_4_Manuscript as e
    e.save_pocket_schematic_png(path,metap2_example(),'MetAP2 | hCRM1 | model 0')
    return e.save_pocket_schematic_png.__module__


class SchematicTests(unittest.TestCase):
    def test_presentation_preserves_candidate_and_labels(self):
        c=metap2_example(); original=copy.deepcopy(c)
        fig,ax=engine.plt.subplots()
        with tempfile.TemporaryDirectory() as d:
            target=Path(d)/'schematic.png'
            with patch.object(schematic.plt,'subplots',return_value=(fig,ax)):
                engine.save_pocket_schematic_png(str(target),c,'MetAP2 control')
            self.assertTrue(target.is_file())
        self.assertEqual(c,original)
        self.assertIs(engine.save_pocket_schematic_png,schematic.save_pocket_schematic_png)
        self.assertEqual(len(ax.patches),5)
        for i,p in enumerate(ax.patches):
            if i==3:
                self.assertEqual(p.get_facecolor()[-1],0)
                self.assertEqual(p.get_edgecolor(),to_rgba('#94A3B8'))
                self.assertEqual(p.get_linestyle(),'--')
            else:
                self.assertEqual(p.get_facecolor(),to_rgba(engine._occupancy_color(c['physical_occupancy'][f'P{i}'])[0]))
                self.assertEqual(p.get_linestyle(),'-')
        texts=[t.get_text() for t in ax.texts]
        self.assertIn('S74',texts);self.assertIn('2.75 Å',texts);self.assertIn('non-anchor',texts)
        self.assertIn('Distances (Å): residue side-chain centroid to pocket centroid (Cα if no side-chain atoms).',texts)
        self.assertFalse(any('Red occupants' in t for t in texts))

    def test_spawn_worker_uses_renderer(self):
        with tempfile.TemporaryDirectory() as d:
            target=Path(d)/'spawn.png'
            with mp.get_context('spawn').Pool(1) as pool:
                self.assertEqual(pool.apply(worker_render,(str(target),)),'crm1_nes.schematic')
            self.assertTrue(target.is_file())

if __name__=='__main__':unittest.main()
