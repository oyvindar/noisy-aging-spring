"""Regression and numerical consistency tests for the proposed crossover."""
from math import exp, log, sqrt
import unittest

import numpy as np
from PIL import Image
from scipy.integrate import quad

from animate import cdfs, frames
from checks import comparison, critical_mode, rate
from median import YM, crossings, integral, bounds
from response import HERE, HURST, embedding, simulate


class FractionalCrossoverTests(unittest.TestCase):
    def test_covariance_and_embedding(self):
        # Check against the covariance of B itself, not the FFT formula.
        n, h = 61, .012
        t = h*np.arange(n+1)
        for H in HURST:
            cov = (t[:,None]**(2*H)+t[None,:]**(2*H)
                   - np.abs(t[:,None]-t[None,:])**(2*H))/2
            target = np.diff(np.diff(cov,axis=0),axis=1)
            _, spectrum = embedding(H,n,h)
            row = np.fft.irfft(spectrum)
            gram = row[np.subtract.outer(np.arange(n),np.arange(n))]
            np.testing.assert_allclose(gram, target, atol=1.e-14,rtol=1.e-10)
            self.assertTrue(np.all(spectrum > 0.))

    def test_local_gaussian_field(self):
        # Distinct endpoint movements, normalized at s=0 and s'=h.
        for H in HURST:
            errs = []
            for h in (.01,.001,.0001):
                a,b = h,1.
                c,d = 1.5*h*exp(h),exp(h)
                cov = ((d-a)**(2*H)+(b-c)**(2*H)-abs(b-d)**(2*H)-abs(a-c)**(2*H))/2
                corr = cov/((b-a)*(d-c))**H
                approx = (h**(2*H)+(.5*h)**(2*H))/2
                errs.append(abs((1-corr)/approx-1))
            self.assertLess(errs[-1],errs[0])
            self.assertLess(errs[-1],.01)

    def test_response(self):
        a = np.loadtxt(HERE/'response.csv',delimiter=',',skiprows=1)
        self.assertEqual(a.shape,(9,14))
        for H in HURST:
            group = a[a[:,0]==H]
            np.testing.assert_allclose(group[:-1,11]/group[1:,11],4.,atol=.03)
            self.assertTrue(np.all(group[:,12]<group[:,11]))
            self.assertLess(abs(group[-1,10]/group[-1,8]-1.),.04)
            # Small independent run exercises propagation and coupling.
            sample = simulate(H,paths=64,n=4096,seed=401)
            self.assertGreater(sample[-1,13],.995)
            self.assertLess(abs(group[0,8]/sample[0,8]-1.),.002)

    def test_brownian_constants(self):
        a = critical_mode(1600.)
        np.testing.assert_allclose(a,[21.26766365,36.52160081],atol=1e-7,rtol=0.)
        b = np.loadtxt(HERE/'response.csv',delimiter=',',skiprows=1)
        self.assertAlmostEqual(b[b[:,0]==.5][0,8],a[1],places=5)

    def test_brownian_weights(self):
        a,b = comparison(8.),comparison(48.)
        np.testing.assert_allclose(a,[.311745834,.470860133],atol=1e-8)
        np.testing.assert_allclose(b,[.362674851,.363958912],atol=1e-8)
        self.assertLess(b[1]-b[0],a[1]-a[0])

    def test_two_quadratures(self):
        # Direct z variable for the integral in (9), away from extreme L.
        for u in (4.,5.,6.):
            for j in (1,2):
                direct = quad(lambda z: exp(10.)*rate(z,j)/z,u,14.,epsabs=1e-13)[0]
                self.assertAlmostEqual(integral(u,10.,j),direct,places=10)

    def test_median(self):
        self.assertAlmostEqual(exp(-exp(-YM)),.5,places=14)
        rows = np.loadtxt(HERE/'median.csv',delimiter=',',skiprows=1)
        self.assertTrue(np.all(rows[:,2]<rows[:,3]))
        for L,S,lo,hi in rows:
            self.assertLess(bounds(lo-.01,L)[1],.5)
            self.assertGreater(bounds(hi+.01,L)[0],.5)
        self.assertLess(max(abs(lo-S),abs(hi-S))/S,.01)
        np.testing.assert_allclose(crossings(64.),rows[1,1:],atol=1.e-7)

    def test_animation_and_mass(self):
        for y,delay in frames():
            p,a,b = cdfs(y,np.linspace(-10,10,101),np.linspace(0,10,101))
            self.assertAlmostEqual(p,a[-1],places=12)
            self.assertAlmostEqual(p,b[0],places=12)
            self.assertTrue(np.all(np.diff(a)>=0) and np.all(np.diff(b)>=0))
            self.assertGreater(delay,0)
        with Image.open(HERE/'crossover.gif') as im:
            self.assertEqual(im.size,(1000,500))
            self.assertEqual(im.info['loop'],0)
            self.assertGreater(im.n_frames,90)
            im.seek(im.n_frames-1)
            im.load()


if __name__ == '__main__':
    unittest.main()
