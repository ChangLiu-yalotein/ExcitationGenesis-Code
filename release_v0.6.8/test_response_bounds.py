import unittest
import numpy as np
from response_bounds import analyze
class Test(unittest.TestCase):
    def test_bounds(self):
        rng=np.random.default_rng(531);tau=1e-4;eps=5e-6
        for _ in range(100):
            x=rng.normal(0,0.00015,(11,19));y=rng.normal(0,0.00015,(11,19));mx=np.abs(x)>=tau;my=np.abs(y)>=tau
            px=np.where(mx,np.round(x,5),0);py=np.where(my,np.round(y,5),0);r=analyze(px,py,mx,my,tau,eps)
            true=x+y;error=np.linalg.norm(true-px-py);self.assertLessEqual(error,r['X_plus_Y_frobenius_error_upper']+1e-15)
            s=np.linalg.svd(true,compute_uv=False);interval=np.array(r['conditional_singular_value_intervals']);self.assertTrue(np.all(s>=interval[:,0]-1e-15));self.assertTrue(np.all(s<=interval[:,1]+1e-15))
            if r['conditional_normalized_weight_intervals'] is not None:
                w=s*s/np.sum(s*s);iv=np.array(r['conditional_normalized_weight_intervals']);self.assertTrue(np.all(w>=iv[:,0]-1e-15));self.assertTrue(np.all(w<=iv[:,1]+1e-15))
    def test_no_information(self):
        x=np.zeros((2,3));m=np.zeros((2,3),bool);r=analyze(x,x,m,m,1e-4,5e-6);self.assertIsNone(r['relative_error_upper_vs_true_norm']);self.assertFalse(r['full_xy_certified'])
    def test_invalid_mask(self):
        x=np.ones((2,3));m=np.zeros((2,3),bool)
        with self.assertRaises(ValueError):analyze(x,x,m,m,1e-4,5e-6)
if __name__=='__main__':unittest.main(verbosity=2)
