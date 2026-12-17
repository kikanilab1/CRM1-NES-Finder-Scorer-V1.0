"""Presentation regression checks; original science is never recomputed."""
import json,tempfile,unittest
from pathlib import Path
from openpyxl import Workbook,load_workbook
from crm1_nes.reporting import format_report,read_af3_json_metadata

class ReportingTests(unittest.TestCase):
    def test_reorder_preserves_original_cells_and_metadata_provenance(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d); book=Workbook();s=book.active;s.title='6CIT_Consensus'
            headers=['File','Consensus_Sequence','Consensus_Residue_Range','Consensus_NES_Class','Consensus_Total_Score','Consensus_Base_Score','Consensus_Model_Indices','Consensus_Classification_Orientation','Prediction_Group_ID','Consensus_Cluster_pLDDT_Mean','Consensus_Pocket_Engagement']
            s.append(headers);s.append(['job','LQAL','1-4','1a-R',20,15,'0, 1','reverse','id',77.5,'P1:L4']);s.append(['none',None,None,None,0,None,None,None,'id2',None,None]);original=list(s.values)
            m=book.create_sheet('6CIT_PocketMap');m.append(['File','Prediction_Group_ID','Pocket_Map_Model_Index']);m.append(['job','id',1]);m.append(['job','id',1]);m.append(['none','id2',None])
            log=book.create_sheet('Run_Log');log.append(['Group_File_Label','Prediction_Group_ID','Model_Index','Used_In_PerModel','File'])
            for i in (0,1):
                path=p/f'fold_job_model_{i}.cif';path.touch();(p/f'fold_job_summary_confidences_{i}.json').write_text(json.dumps({'iptm':.5+i*.2,'ptm':.8+i*.1}));log.append(['job','id',i,True,str(path)])
            (p/'fold_job_job_request.json').write_text(json.dumps({'modelSeeds':[123,456]}))
            path=p/'results.xlsx';book.save(path);book.close();format_report(path)
            b=load_workbook(path);self.assertEqual(b.sheetnames[0],'README');self.assertEqual(b.active.title,'README');s=b['6CIT_Consensus'];rows=list(s.values);h=rows[0]
            kept=[c for c in headers if c != 'Prediction_Group_ID'];self.assertNotIn('Prediction_Group_ID',h);self.assertEqual([tuple(row[h.index(c)] for c in kept) for row in rows[1:]],[tuple(row[headers.index(c)] for c in kept) for row in original[1:]]);self.assertEqual(rows[1][h.index('Representative_Model_Index')],1);self.assertAlmostEqual(rows[1][h.index('Representative_iPTM')],.7);self.assertAlmostEqual(rows[1][h.index('Representative_pTM')],.9);self.assertEqual(rows[1][h.index('AF3_Model_Seeds')],'123, 456');self.assertIsNone(rows[2][h.index('Representative_Model_Index')]);self.assertEqual(s.freeze_panes,'D2');self.assertEqual(s.column_dimensions[s.cell(1,h.index('AF3_Model_Seeds')+1).column_letter].outlineLevel,1);self.assertEqual(s['A1'].fill.fgColor.rgb[-6:],'F5E5B7');self.assertEqual(s.cell(1,h.index('Consensus_NES_Class')+1).fill.fgColor.rgb[-6:],'B7D4F0');self.assertNotIn('Consensus_P0_P4_Classification',h);b.close()
    def test_exact_metadata_missing_and_invalid(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);path=p/'fold_job_model_1.cif';path.touch();(p/'fold_job_summary_confidences_0.json').write_text('{"iptm":0.8,"ptm":0.9}');(p/'fold_job_job_request.json').write_text('[{"modelSeeds":[1]},{"modelSeeds":[2]}]');r=read_af3_json_metadata(str(path));self.assertIsNone(r['iPTM']);self.assertIsNone(r['AF3_Model_Seeds']);self.assertIn('missing',r['Metadata_Note']);(p/'fold_job_summary_confidences_1.json').write_text('{"iptm":3,"ptm":0.9}');r=read_af3_json_metadata(str(path));self.assertIsNone(r['iPTM']);self.assertEqual(r['pTM'],.9)
    def test_empty_consensus_and_geometry_workbook(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'empty.xlsx';b=Workbook();s=b.active;s.title='Consensus';s.append(['File','Consensus_Sequence','Consensus_Residue_Range','Consensus_NES_Class']);b.create_sheet('PocketMap').append(['File','Pocket_Map_Model_Index']);b.save(p);b.close();format_report(p);b=load_workbook(p);self.assertEqual(b['Consensus'].max_row,1);self.assertEqual(b.sheetnames[0],'README');b.close()
            p=Path(d)/'geom.xlsx';b=Workbook();s=b.active;s.title='Selected';s.append(['NES_Geometry_Score_15','Base_Score']);s.append([12,None]);b.save(p);b.close();format_report(p);b=load_workbook(p);self.assertEqual(list(b['Selected'].values),[('NES_Geometry_Score_15','Base_Score'),(12,None)]);self.assertIn('Geometry-only',b['README']['A5'].value);b.close()
