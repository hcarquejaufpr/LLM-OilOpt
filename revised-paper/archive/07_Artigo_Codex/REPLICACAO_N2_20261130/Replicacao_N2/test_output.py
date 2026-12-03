import json,copy,unittest
from pathlib import Path
from check_output import check,expected
P=Path(__file__).parent
class Test(unittest.TestCase):
 def fixture(self,level='N0'):
  p=json.loads((P/(level+'.json')).read_text());q={w:79.5 for w in p['wells']}; eps=1e7
  o={'requested':q,'epsilon_FWIT':eps,**expected(p,q)}
  if level=='N2':o['regimes']={w:0 for w in p['experimental_extension']['wells']}
  return p,o,eps
 def test_reference(self):
  p,o,e=self.fixture();self.assertEqual(check(p,o,e)['status'],'NO_VIOLATION_AT_REPORTED_POINT')
 def test_fopt(self):
  p,o,e=self.fixture();o['FOPT']+=1;self.assertIn('FOPT mismatch',check(p,o,e)['violations'])
 def test_fwit(self):
  p,o,e=self.fixture();o['FWIT']-=1;self.assertIn('FWIT mismatch',check(p,o,e)['violations'])
 def test_budget(self):
  p,o,e=self.fixture();e=o['FWIT']-1;o['epsilon_FWIT']=e;self.assertIn('FWIT budget',check(p,o,e)['violations'])
 def test_clipping(self):
  p,o,e=self.fixture();o['realized']['INJECT2']-=1;self.assertIn('clipping INJECT2',check(p,o,e)['violations'])
 def test_missing(self):
  p,o,e=self.fixture();del o['FOPT'];self.assertEqual(check(p,o,e)['status'],'INSUFFICIENT')
 def test_n2(self):
  p,o,e=self.fixture('N2');self.assertEqual(check(p,o,e)['status'],'NO_VIOLATION_AT_REPORTED_POINT');o['regimes']['INJECT6']=1;self.assertIn('N2 implication INJECT6',check(p,o,e)['violations'])
if __name__=='__main__':unittest.main()
