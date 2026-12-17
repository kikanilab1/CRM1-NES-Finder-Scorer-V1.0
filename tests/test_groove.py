"""Regression checks for display-only groove renderer."""
import copy
import multiprocessing as mp
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import numpy as np
from Bio.PDB.Atom import Atom
from Bio.PDB.Residue import Residue
from matplotlib.colors import to_rgba
from crm1_nes import groove, schematic, p0_policy
from crm1_nes import NES_CRM1_AIO_v3_0_RC1_4_Manuscript as e
from test_p0_policy import case
from test_schematic import metap2_example

AA3 = dict(L='LEU', I='ILE', F='PHE', V='VAL', M='MET', S='SER', A='ALA', T='THR', G='GLY')

def residue(n, aa, xyz):
    r = Residue((' ', n, ' '), AA3[aa], ' ')
    r.add(Atom('CA', np.array(xyz, dtype=float), 80., 1., ' ', ' CA ', n, element='C'))
    return r


def candidate_group(c):
    occ = {p['residue_number']:p['aa'] for p in c['physical_occupancy'].values()}
    c['group'] = [residue(n, occ.get(n,'G'), (n-min(occ),0,0)) for n in range(min(occ),max(occ)+1)]
    return c


def render_worker(path):
    from crm1_nes import NES_CRM1_AIO_v3_0_RC1_4_Manuscript as engine
    c = candidate_group(case(reverse=True,d=2.2))
    engine.save_groove_map_png(path,c,{}, {},'Worker display control')
    return engine.save_groove_map_png.__module__


class GrooveTests(unittest.TestCase):
    def render(self, c, fn, target, contacts=None, sites=None):
        fig, ax = e.plt.subplots()
        with patch.object(e.plt,'subplots',return_value=(fig,ax)):
            fn(str(target), c, contacts or {}, sites or {}, 'Groove control')
        self.assertTrue(target.is_file())
        return ax

    def test_same_style_as_schematic(self):
        with tempfile.TemporaryDirectory() as d:
            for reverse in (False,True):
                for gap, dist in ((2,.7),(2,2.2),(5,.7),(5,1.49999),(5,1.5),(5,2.2)):
                    c = candidate_group(p0_policy.apply_p0_policy(case(reverse,gap,dist)))
                    before = copy.deepcopy({k:v for k,v in c.items() if k!='group'})
                    original_group = list(c['group'])
                    ax = self.render(c, e.save_groove_map_png, Path(d)/'groove.png')
                    weak = gap!=2 and dist>=1.5
                    self.assertEqual(ax.patches[0].get_facecolor()[:3],to_rgba('#BBDCF4' if weak else '#2563EB')[:3])
                    for i in range(1,5): self.assertEqual(ax.patches[i].get_facecolor()[:3],to_rgba('#2563EB')[:3])
                    self.assertEqual({k:v for k,v in c.items() if k!='group'},before)
                    self.assertEqual(c['group'],original_group)
                    fig,sax=e.plt.subplots()
                    with patch.object(e.plt,'subplots',return_value=(fig,sax)):
                        schematic.save_pocket_schematic_png(str(Path(d)/'schematic.png'),c,'Groove control')
                    for p,q in zip(ax.patches,sax.patches):
                        self.assertEqual(p.get_facecolor()[:3],q.get_facecolor()[:3]);self.assertEqual(p.get_linestyle(),q.get_linestyle())
                    self.assertTrue(any('supplemental P0' in t.get_text() for t in ax.texts))
                    self.assertFalse(any('red box' in t.get_text() for t in ax.texts))

    def test_non_anchor_and_contact_artists(self):
        c = candidate_group(metap2_example())
        # Explicit A/T anchor control; the rest is the MetAP2 reconstructed register.
        c['physical_occupancy']['P1'].update(aa='T',occupancy_type='Relaxed A/T')
        c=candidate_group(c)
        # Reconstruct historical renderer from the byte-preserved engine source.
        source=Path(e.__file__).read_text(encoding='utf-8')
        old=source[source.index('def save_groove_map_png('):source.index('\ndef save_pocket_schematic_png(')]
        env=dict(vars(e));exec(old,env)
        contacts={101:residue(101,'L',(0,0,1)),102:residue(102,'L',(4,0,1))};sites={101:'support'}
        with tempfile.TemporaryDirectory() as d:
            before=self.render(c,env['save_groove_map_png'],Path(d)/'old.png',contacts,sites)
            after=self.render(c,e.save_groove_map_png,Path(d)/'new.png',contacts,sites)
        self.assertEqual(after.patches[3].get_facecolor()[-1],0.)
        self.assertEqual(after.patches[3].get_edgecolor()[:3],to_rgba('#94A3B8')[:3])
        self.assertEqual(after.patches[3].get_linestyle(),'--')
        self.assertEqual(after.patches[1].get_facecolor()[:3],to_rgba('#F59E0B')[:3])
        self.assertEqual([p.get_xy() for p in before.patches],[p.get_xy() for p in after.patches])
        self.assertEqual([t.get_text() for t in before.get_xticklabels()],[t.get_text() for t in after.get_xticklabels()])
        self.assertEqual(before.get_ylim(),after.get_ylim());self.assertEqual(before.get_xlim(),after.get_xlim())
        for a,b in zip(before.lines,after.lines,strict=True):
            np.testing.assert_array_equal(a.get_xydata(),b.get_xydata());self.assertEqual(a.get_marker(),b.get_marker());self.assertEqual(a.get_color(),b.get_color())
        for a,b in zip(before.collections,after.collections,strict=True):
            for p,q in zip(a.get_paths(),b.get_paths(),strict=True):np.testing.assert_array_equal(p.vertices,q.vertices)

    def test_spawn_worker(self):
        self.assertIs(e.save_groove_map_png,groove.save_groove_map_png)
        with tempfile.TemporaryDirectory() as d, mp.get_context('spawn').Pool(1) as pool:
            path=Path(d)/'worker.png'
            self.assertEqual(pool.apply(render_worker,(str(path),)), 'crm1_nes.groove')
            self.assertTrue(path.is_file())
