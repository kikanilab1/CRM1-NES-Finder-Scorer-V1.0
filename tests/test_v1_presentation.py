import tempfile,unittest
from pathlib import Path
from openpyxl import Workbook,load_workbook
from crm1_nes import reporting
from crm1_nes.verify import verify_runtime,EXPECTED_CLASS_COLUMNS

class V1PresentationTests(unittest.TestCase):
    def test_runtime(self):
        self.assertEqual(verify_runtime()['checks'],'passed')
    def test_exact_order_and_folder_names(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/'results.xlsx';b=Workbook();b.remove(b.active)
            cols=['File','Consensus_Sequence','Consensus_Residue_Range','Prediction_Group_ID']+list(reversed(EXPECTED_CLASS_COLUMNS))
            expected={}
            groups=b.create_sheet('Prediction_Groups');groups.append(['Scaffold','Prediction_Group_ID','File','Prediction_Group_Folder','Prediction_Group_Prefix'])
            log=b.create_sheet('Run_Log');log.append(['Scaffold','Prediction_Group_ID','Group_File_Label','File','Model_Index','Used_In_PerModel'])
            for i,sc in enumerate(('6CIT','hCRM1')):
                s=b.create_sheet(sc+'_Consensus');s.append(cols)
                for j,(name,old) in enumerate((('ATG3_HUMAN_Model1','ATG3__hash1'),('ATG3_Model_2_HUMAN','ATG3__hash2'))):
                    gid=f'{sc}-{j}'; vals={k:f'{k}-{j}' for k in EXPECTED_CLASS_COLUMNS};expected[(sc,name)]=vals
                    s.append([old,'LQAL','1-4',gid]+[vals[k] for k in reversed(EXPECTED_CLASS_COLUMNS)])
                    groups.append([sc,gid,old,name,'fold_'+name]);log.append([sc,gid,old,fr'C:\data\{name}\fold_model_0.cif',0,True])
            b.save(p);b.close();reporting.format_report(p);b=load_workbook(p)
            for sc in ('6CIT','hCRM1'):
                s=b[sc+'_Consensus']; h=[c.value for c in s[1]]
                self.assertEqual([k for k in h if k in EXPECTED_CLASS_COLUMNS],EXPECTED_CLASS_COLUMNS)
                for row in reporting.records(s):
                    self.assertEqual(row['File'],row['Source_Folder']);self.assertEqual({k:row[k] for k in EXPECTED_CLASS_COLUMNS},expected[(sc,row['File'])])
            b.close()
