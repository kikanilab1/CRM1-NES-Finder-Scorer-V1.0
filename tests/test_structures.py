import csv, tempfile, unittest
from pathlib import Path
from unittest.mock import patch
import numpy as np
import pandas as pd
from crm1_nes import manifest as m
from crm1_nes import structures as s
from crm1_nes import NES_CRM1_AIO_v3_0_RC1_4_Manuscript as e

def fixture(path, receptor='X',cargo='Z',shift=0):
    # Artificial geometry for software testing, not a biological model.
    lines=[];serial=0; coords=[]
    for n in range(500,525):
        coords.append([float(n-500),float((n%3)*2),float(n%5)])
    for chain,numbers,points in [(receptor,range(500,525),coords),(cargo,range(1,13),[[float(n*2),2.,3.+shift] for n in range(12)])]:
        for n,(x,y,z) in zip(numbers,points):
            for name,dx,dy,dz,element in [('N',-.6,0.,0.,'N'),('CA',0.,0.,0.,'C'),('C',.6,0.,0.,'C'),('O',.8,.6,0.,'O'),('CB',0.,1.,0.,'C')]:
                serial+=1;lines.append(f'ATOM  {serial:5d} {name:>4s} ALA {chain}{n:4d}    {x+dx:8.3f}{y+dy:8.3f}{z+dz:8.3f}{1.:6.2f}{90.:6.2f}          {element:>2s}')
    # Replace cargo residues with strict hydrophobic L to exercise scoring.
    lines=[line.replace('ALA','LEU') if line[21]==cargo else line for line in lines]
    path.write_text('\n'.join(lines)+'\nEND\n');return coords

def reference(coords):
    return e.ReferenceGeometry(scaffold='hCRM1',source='synthetic',crm1_reference_chain='A',peptide_reference_chain='B',crm1_sequence='A'*25,crm1_residue_numbers=list(range(500,525)),crm1_ca_coordinates=coords,pocket_centers={p:[float(i*4),3.,3.] for i,p in enumerate(e.ALL_POCKETS)},pocket_lining_residues={p:[500+i*4] for i,p in enumerate(e.ALL_POCKETS)},pocket_lining_labels={p:['A'+str(500+i*4)] for i,p in enumerate(e.ALL_POCKETS)},support_sites={},support_contact_details=[],anchor_labels={p:'L'+str(i+1) for i,p in enumerate(e.ALL_POCKETS)},reference_nes_range=(1,12))

class AdapterTests(unittest.TestCase):
    def test_conversion_and_chain_ids(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);raw=p/'arbitrary.pdb';coords=fixture(raw);st=s.parse(raw);s.validate(st,'X',('Z',))
            dest=s.normalize(raw,st,p/'model.cif','X',('Z',));self.assertEqual(s.signature(st,('X','Z')),s.signature(s.parse(dest),('X','Z')))
            with self.assertRaises(ValueError):s.validate(st,'B',('Z',))
            ref=reference(coords);row={'crm1_chain':'X','scaffold':'auto'}
            with self.assertRaisesRegex(ValueError,'Ambiguous'):m.select_reference(row,st,{'6CIT':ref,'hCRM1':ref})
            row['scaffold']='hCRM1';self.assertEqual(m.select_reference(row,st,{'hCRM1':ref})[0],'hCRM1')
            result=e.analyze_model(str(dest),ref,crm1_chain_id='X',scan_chains=('Z',));self.assertIsNotNone(result['selected']);self.assertEqual(result['selected']['Contributor_Chain'],'Z')
    def test_five_model_orchestration(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);manifest=p/'input.csv';refpath=p/'ref.cif';refpath.write_text('mock reference')
            with manifest.open('w',newline='') as f:
                w=csv.DictWriter(f,fieldnames=m.FIELDS);w.writeheader()
                for i in range(5):
                    raw=p/f'odd_name_{i}.pdb';coords=fixture(raw,shift=i*.05)
                    w.writerow(dict(group_id='synthetic',structure=raw.name,scaffold='hCRM1',crm1_chain='X',cargo_chains='Z',model_index=i,confidence_source='plddt_bfactor'))
            ref=reference(coords)
            with patch.object(e,'_derive_available_references',return_value={'hCRM1':ref}):
                m.main(['--manifest',str(manifest),'--reference-3gjx',str(refpath),'--out',str(p/'out')])
            import json
            prov=json.loads((p/'out/provenance.json').read_text());self.assertEqual(prov['status'],'complete');self.assertEqual(len(prov['groups']),5)
            book=p/'out/group_0001/results.xlsx';df=pd.read_excel(book,sheet_name='Consensus');self.assertEqual(df.iloc[0]['Reproducibility_Count'],5);self.assertEqual(len(list((p/'out').rglob('*_pockets.png'))),5);self.assertEqual(len(list((p/'out').rglob('*_groove.png'))),5)
