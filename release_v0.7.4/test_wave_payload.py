import tempfile,unittest
from pathlib import Path
import numpy as np
from extract_wave_payload import export,printed,fchk,check

def scalar(k,v):return f'{k:43}I   {v}\n'
def array(k,v,typ='R'):
 return f'{k:43}{typ}   N= {len(v)}\n'+'\n'.join(' '.join(str(x) for x in v[i:i+5]) for i in range(0,len(v),5))+'\n'
def fixture():
 s='synthetic fixture\nSP        RHF test basis\n'
 for k,v in [('Number of atoms',2),('Number of basis functions',2),('Number of independent functions',2),('Number of alpha electrons',1),('Number of beta electrons',1),('Number of electrons',2),('Number of contracted shells',2),('Number of primitive shells',2)]:s+=scalar(k,v)
 for k,v,t in [('Atomic numbers',[1,1],'I'),('Current cartesian coordinates',[0,0,0,0,0,1.4],'R'),('Shell types',[0,0],'I'),('Shell to atom map',[1,2],'I'),('Number of primitives per shell',[1,1],'I'),('Primitive exponents',[1.,1.],'R'),('Contraction coefficients',[1.,1.],'R'),('Alpha Orbital Energies',[-.5,.3],'R'),('Alpha MO coefficients',[.7,.7,.7,-.7],'R'),('Total SCF Density',[1.,1.,1.],'R')]:s+=array(k,v,t)
 return s
class T(unittest.TestCase):
 def test_export(self):
  with tempfile.TemporaryDirectory() as t:
   p=Path(t);f=p/'a.fchk';f.write_text(fixture());l=p/'a.log';l.write_text(' Excited State 1: Singlet-A  2.0000 eV 620 nm f=0.1\n 1 -> 2 0.00000\n 1 <- 2 -0.01000\n\n Normal termination of Gaussian\n');r=export(f,p/'out',l,1);a=np.load(p/'out/wave_payload.npz',allow_pickle=False);self.assertEqual(r['printed_response'][0]['counts'],{'X':1,'Y':1});self.assertEqual(a['root1_X_coefficients'][0],0);self.assertEqual(a['root1_Y_coefficients'][0],-.01);self.assertFalse(r['training_eligible']);self.assertEqual(r['full_xy'],'NOT_CERTIFIED');np.testing.assert_equal(a['Derived AO to atom map (1-based)'],[1,2]);self.assertEqual(len(a['Alpha MO coefficients']),4)
 def test_duplicate(self):
  with tempfile.TemporaryDirectory() as t:
   p=Path(t)/'a.log';p.write_text(' Excited State 1: Singlet-A 2.0000 eV\n 1 -> 2 0.1\n 1 -> 2 0.2\n Normal termination of Gaussian\n');self.assertRaises(ValueError,printed,p,1,2,1)
 def test_bad_shape(self):
  with tempfile.TemporaryDirectory() as t:
   p=Path(t)/'a.fchk';p.write_text(fixture().replace('0.7 0.7 0.7 -0.7','0.7 0.7 0.7'));self.assertRaises((ValueError,StopIteration),fchk,p)
 def test_missing_y_not_exact(self):
  with tempfile.TemporaryDirectory() as t:
   p=Path(t)/'a.log';p.write_text(' Excited State 1: Singlet-A 2.0000 eV\n 1 -> 2 0.1\n Normal termination of Gaussian\n');a,r=printed(p,1,2,1);self.assertEqual(r[0]['counts']['Y'],0);self.assertFalse(r[0]['exact_xy'])
 def test_bad_orbital_index(self):
  with tempfile.TemporaryDirectory() as t:
   p=Path(t)/'a.log';p.write_text(' Excited State 1: Singlet-A 2.0000 eV\n 2 -> 1 0.1\n Normal termination of Gaussian\n');self.assertRaises(ValueError,printed,p,1,2,1)
if __name__=='__main__':unittest.main(verbosity=2)
