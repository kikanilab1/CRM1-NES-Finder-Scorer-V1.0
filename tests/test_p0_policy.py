import copy, math, tempfile, unittest
from unittest.mock import patch
from pathlib import Path
from matplotlib.colors import to_rgba
from crm1_nes import p0_policy as p
from crm1_nes import NES_CRM1_AIO_v3_0_RC1_4_Manuscript as e
from crm1_nes import schematic


def case(reverse=False, gap=5, d=.7, aa='L', cls=None):
    # Reconstructed five-anchor register. Reverse uses SPA2L anchor numbers.
    rnums=[322,316,312,309,307] if reverse else [1,7,11,14,16]
    rnums[0]=rnums[1]+(gap+1 if reverse else -(gap+1))
    letters=[aa,'L','L','F','F']
    occ={f'P{i}':dict(aa=a,residue_number=r,distance_A=d if i==0 else .7,classification_eligible=True,occupancy_type='Strict hydrophobic Phi') for i,(a,r) in enumerate(zip(letters,rnums))}
    reg=' | '.join(f'{k}:{x["aa"]}{x["residue_number"]}' for k,x in occ.items())
    orientation='reverse' if reverse else 'forward'
    return dict(NES_Class=cls or ('1a-R' if reverse else '1a'),Extended_Reason='',Classification_Orientation=orientation,Structural_Orientation=orientation,classification_occupancy=occ,physical_occupancy=copy.deepcopy(occ),Classification_Pocket_Engagement=reg,Physical_Pocket_Occupancy=reg,Base_Score=15)


class P0Tests(unittest.TestCase):
    def test_canonical_both_directions_boundary(self):
        for reverse in (False,True):
            for aa in 'ILVFM':
                for gap in (0,1,2,3,5):
                    for d in (0,.7,1.499999,1.5,1.500001,3.5):
                        x=case(reverse,gap,d,aa); before=copy.deepcopy(x)
                        y=p.apply_p0_policy(x)
                        expected=('undefined-R' if reverse else 'undefined') if gap!=2 and d<1.5 else x['NES_Class']
                        self.assertEqual(y['NES_Class'],expected);self.assertEqual(x,before)
                        self.assertEqual({k:v for k,v in y.items() if k not in ('NES_Class','Extended_Reason')},{k:v for k,v in x.items() if k not in ('NES_Class','Extended_Reason')})
    def test_unchanged_exceptions(self):
        for cls in ('3','3-R','5a','5a-R_Ex','undefined','undefined-R'):
            x=case(cls=cls); self.assertIs(p.apply_p0_policy(x),x)
        for aa in ('A','T','W','S'):
            x=case(aa=aa);self.assertIs(p.apply_p0_policy(x),x)
        for d in (None,float('nan'),float('inf'),-1):
            x=case(d=d);self.assertIs(p.apply_p0_policy(x),x)
        for pocket in ('P0','P1','P2','P3','P4'):
            x=case();x['classification_occupancy'].pop(pocket);self.assertIs(p.apply_p0_policy(x),x)
    def test_core_classes_and_wrapper(self):
        for cls in ('1a','1b','1c','1d','2','4','1a_Ex','2-R','4-R_Ex'):
            x=case(reverse='-R' in cls,cls=cls); self.assertTrue(p.apply_p0_policy(x)['NES_Class'].startswith('undefined'))
        self.assertIs(e.classify_candidate_from_scoring,p.classify_candidate_from_scoring)
        with patch.object(p,'_original',return_value=case(reverse=True)):
            self.assertEqual(e.classify_candidate_from_scoring([],{}, {},'reverse','')['NES_Class'],'undefined-R')
    def test_spa2l_original_classifier_then_correction(self):
        sequence='EPSAFSFLSLRRELSRPGDLATP'
        group=list(range(303,326))
        for d, expected in ((.70,'undefined-R'),(1.4999,'undefined-R'),(1.5,'1a-R'),(2.2,'1a-R')):
            x=case(reverse=True,d=d); occ=x['classification_occupancy']
            with patch.object(e,'_classification_occupancy_from_scoring',return_value=occ),patch.object(e,'residue_id_int',side_effect=lambda r:r):
                original=p._original(group,{}, {},'reverse',sequence)
                updated=e.classify_candidate_from_scoring(group,{}, {},'reverse',sequence)
            self.assertEqual(original['NES_Class'],'1a-R')
            self.assertEqual(updated['NES_Class'],expected)
            self.assertEqual(updated['Classification_Pocket_Engagement'],original['Classification_Pocket_Engagement'])
            self.assertEqual(updated['Classification_Spacing_Oriented'],original['Classification_Spacing_Oriented'])
            self.assertEqual(updated['classification_occupancy'],occ)

    def test_light_blue_only_for_supplemental_p0(self):
        for reverse in (False,True):
            for gap,d in ((2,.7),(2,1.8),(5,.7),(5,1.5),(5,2.2)):
                x=p.apply_p0_policy(case(reverse,gap,d)); fig,ax=e.plt.subplots()
                with tempfile.TemporaryDirectory() as t,patch.object(schematic.plt,'subplots',return_value=(fig,ax)):
                    schematic.save_pocket_schematic_png(str(Path(t)/'x.png'),x,'P0 control')
                weak=gap!=2 and d>=1.5
                self.assertEqual(ax.patches[0].get_facecolor()==to_rgba('#BBDCF4'),weak)
                self.assertEqual('supplemental P0' in [a.get_text() for a in ax.texts],weak)
                for i in range(1,5):self.assertEqual(ax.patches[i].get_facecolor(),to_rgba(e._occupancy_color(x['physical_occupancy'][f'P{i}'])[0]))
        x=case(d=2);x['physical_occupancy']['P0']['residue_number']+=1;self.assertFalse(p.is_supplemental_display_p0(x))
