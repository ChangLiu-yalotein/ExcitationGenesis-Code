import unittest, hashlib
from select_production import select, NO_MATCH

def h(x):return hashlib.sha256(x.encode()).hexdigest()
def fixture():
 s={'complete_connectivity_scope':True,'connectivity_covered_ids':76992,'expected_id_count':76992,'valid_candidate_rows':4,'candidate_rows':4,'source_errors':[],'candidate_failures':[]}
 rs=[];edges=[]
 for i in range(4):
  a={'status':NO_MATCH if i!=2 else 'RECORDED_EXACT_GRAPH_MATCH','graph_sha256':h('a'+str(i))};b={'status':'RECORDED_EXACT_GRAPH_MATCH','graph_sha256':h('b'+str(i))}
  rs.append({'candidate_id':str(i),'edit_group_id':'g','parent':'D:1','fixed':f'A:{i+1}','op':'add','before':b,'after':a});edges.append({'candidate_id':str(i),'fixed_partner':f'A:{i+1}','before_sha256':b['graph_sha256'],'after_sha256':a['graph_sha256']})
 return s,rs,[{'edit_group_id':'g','definition':{'parent':'D:1','op':'add'},'edges':edges}]
class Tests(unittest.TestCase):
 def test_filters(self):
  s,r,g=fixture();x=select(s,r,g,{h('a3')},1000);self.assertEqual([z['candidate_id'] for z in x['records']],['0','1']);self.assertFalse(x['auto_submit'])
 def test_partial(self):
  s,r,g=fixture();s['complete_connectivity_scope']=False
  with self.assertRaises(ValueError):select(s,r,g,set())
 def test_whole_group(self):
  s,r,g=fixture();self.assertEqual(select(s,r,g,set(),2)['count'],0)
 def test_duplicate(self):
  s,r,g=fixture();r[1]['after']=r[0]['after']
  with self.assertRaises(ValueError):select(s,r,g,set())
 def test_corrupt_group(self):
  s,r,g=fixture();g[0]['edges'][0]['after_sha256']=h('wrong')
  with self.assertRaises(ValueError):select(s,r,g,set())
if __name__=='__main__':unittest.main(verbosity=2)
