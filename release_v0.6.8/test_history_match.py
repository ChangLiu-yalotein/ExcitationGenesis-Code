import json, tempfile, unittest, zipfile
from pathlib import Path
from eg_history_match import canon,history_index,match,run

class Test(unittest.TestCase):
    def test_graph(self):
        self.assertEqual(canon('[H]c1ccccc1'),canon('c1ccccc1'))
        self.assertNotEqual(canon('F[C@H](Cl)Br'),canon('F[C@@H](Cl)Br'))
        self.assertEqual(canon('F[C@H](Cl)Br',False),canon('F[C@@H](Cl)Br',False))
        self.assertNotEqual(canon('[13CH4]',False),canon('C',False))
    def test_incomplete_scope(self):
        self.assertEqual(match('CC',{}, {},False)['status'],'NO_MATCH_IN_PARTIAL_INDEX')
        self.assertEqual(match('CC',{}, {},True)['status'],'NO_MATCH_IN_COMPLETE_ID_SCOPE')
    def test_conflict(self):
        e={'D1_A1':[{'stereo':'CC','connectivity':'CC'},{'stereo':'CCC','connectivity':'CCC'}]}
        i,a,b=history_index({'D1_A1'},e)
        self.assertEqual(i['D1_A1']['status'],'CONNECTIVITY_CONFLICT'); self.assertFalse(a);self.assertFalse(b)
    def test_stereo_unresolved(self):
        s=canon('F[C@H](Cl)Br');t=canon('F[C@@H](Cl)Br');c=canon(s,False)
        i,a,b=history_index({'D1_A1'},{'D1_A1':[{'stereo':s,'connectivity':c},{'stereo':t,'connectivity':c}]})
        self.assertEqual(match(s,a,b,True)['status'],'CONNECTIVITY_MATCH_STEREO_UNRESOLVED_OR_DIFFERENT')
    def test_real_archives(self):
        # Optional real-source test when the frozen research input archives are supplied.
        import os
        a=os.environ.get('EG_FROZEN_ZIP');b=os.environ.get('EG_SAMPLE_ZIP')
        if not (a and b):self.skipTest('set EG_FROZEN_ZIP and EG_SAMPLE_ZIP for real-source replay')
        with tempfile.TemporaryDirectory() as d:
            d=Path(d); meta=[];ids=set()
            with zipfile.ZipFile(b) as z:
                for name in z.namelist():
                    if name.startswith('All_Wave/') and name.endswith(('/structure_records.json','/source_pm6.json')):
                        row=json.loads(z.read(name));ids.add(row['molecule_id']);p=d/(row['molecule_id']+'_'+Path(name).name);p.write_text(json.dumps(row));meta.append(str(p))
            (d/'ids').write_text('\n'.join(sorted(ids))+'\nD999999_A999999\n');(d/'paths').write_text('\n'.join(meta)+'\n')
            with zipfile.ZipFile(a) as z:
                n=next(n for n in z.namelist() if n.endswith('/results/candidates.jsonl'));(d/'candidates').write_bytes(z.read(n))
            result=run(d/'ids',d/'paths',d/'candidates',d/'out')
            self.assertEqual(result['valid_candidate_rows'],288);self.assertEqual(result['candidate_rows'],288)
            self.assertFalse(result['complete_connectivity_scope']);self.assertEqual(result['history_status']['MISSING_GRAPH'],1)
            self.assertFalse(result['candidate_failures']);self.assertFalse(result['source_errors'])
            print('REAL DATA REPLAY:',json.dumps({k:result[k] for k in ('history_status','valid_candidate_rows','unique_candidate_products','edit_groups','multi_partner_groups','before_status','after_status')}))
if __name__=='__main__':unittest.main(verbosity=2)
