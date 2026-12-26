"""Quick deterministic, probabilistic and numerical checks for the draft."""
import contextlib
from io import StringIO
import math
import unittest

import numpy as np
from scipy.integrate import quad
from scipy.special import j0, gamma, gammainccinv
from kick import ROOT, J, S0, D, C, VAR, simulate
from deterministic import early, layer, last_zero

from PIL import Image
import amplitude
from animate import sample
from finite import paired
import strong


def table(name):
    return np.loadtxt(ROOT/(name+'.csv'), delimiter=',', skiprows=1)


def physical_cutoff():
    p = .51
    Z = 2**(1/p)*gamma(1+1/p)
    L = 2*gammainccinv(1/p, 1/Z)
    base = L**(1/p)
    return base+np.exp(L/2)*np.array([S0, S0+(1-1/p)*D/L, last_zero(p,L,300.)])


class Study(unittest.TestCase):
    def test_exact_deterministic_exponential(self):
        self.assertLess(early(1.,8.)[-1], 1e-9)
        self.assertLess(layer(1.,10.)[1], 1e-10)
        self.assertAlmostEqual(last_zero(1.,10.), S0, places=10)

    def test_first_correction(self):
        d = quad(lambda z: (-4*math.log(z)-2*math.log(z)**2)*z*j0(z)**2, 0., J,
                 epsabs=1e-12,epsrel=1e-12)[0]/C**2
        self.assertAlmostEqual(d, D, places=11)
        self.assertAlmostEqual(VAR, .06047288008, places=10)
        np.testing.assert_allclose(physical_cutoff(), [16.439703,17.011044,17.796021], atol=1e-6)

    def test_corrected_motion(self):
        b = table('layer')
        for p in (.51, .75, 2.):
            a = b[b[:,0]==p]
            self.assertTrue(np.all(a[:,3]<a[:,2]))
            self.assertTrue(np.all(a[:,7]<a[:,6]))
            self.assertTrue(3.4<a[-2,7]/a[-1,7]<4.3)
        self.assertAlmostEqual(early(2.,12.)[-1], .002304916, places=7)
        self.assertAlmostEqual(layer(2.,80.)[1], .002027927, places=7)

    def test_brownian_shift(self):
        b = table('brownian')[:4]
        np.testing.assert_allclose(b[:-1,6]/b[1:,6],4,atol=.03)
        self.assertLess(abs(b[-1,5]-math.sqrt(VAR)), .005)
        with contextlib.redirect_stdout(StringIO()):
            a = np.array(simulate(n=64,steps=128))
        self.assertTrue(np.all(a[:4,8]>.97))

    def test_common_data_and_animation(self):
        s,x,rg,wkb = sample()
        np.testing.assert_allclose([rg[0], wkb[0]],x[0],atol=1.e-10)
        self.assertAlmostEqual(x[np.searchsorted(s,0.)],1.,places=9)
        np.testing.assert_allclose([x[-1],rg[-1],wkb[-1]],
                                   [-1.08553654,-1.09369032,5.32398187],atol=1e-7)
        self.assertLess(max(abs(x-rg)),.0082)
        with Image.open(ROOT/'drift.gif') as im:
            self.assertGreater(im.n_frames, 100)
            im.seek(im.n_frames-1)
            self.assertEqual(im.size,(1040,520))
            self.assertGreater(im.info['duration'],2000)

    def test_amplitude_flow(self):
        steps,N = amplitude.clock(16)
        self.assertAlmostEqual(steps.sum(),1.)
        np.testing.assert_allclose(N@N,N,atol=1e-12)
        np.testing.assert_allclose(amplitude.mean(16,0.,1),[1.,0.])
        np.testing.assert_allclose(amplitude.mean(16,1.,2),table('amplitude')[0,3:5])
        r=table('running')
        np.testing.assert_allclose(r[:,4],1+r[:,1]/4)
        np.testing.assert_allclose(r[:,5],np.exp(r[:,1]/4))
        self.assertLess(max(r[:,6]),.0001)
        self.assertLess(abs(r[-1,2]-r[-1,5]),abs(r[-1,2]-r[-1,4]))
        row=table('amplitude')[-1]
        self.assertLess(abs(row[7]-.125),.015)
        self.assertLess(abs(row[8]-.375),.04)
        self.assertLess(row[-1],.03)

    def test_random_response_at_zero_noise(self):
        a,b = paired(.5,0.,1,512,(48.,))
        np.testing.assert_allclose(a[0],[S0,last_zero(2.,48.),D],atol=1.1e-6)
        self.assertLess(abs(a[0,-1]-D),abs(b[0,-1]-D))

    def test_finite_noise_and_gumbel(self):
        a = table('finite')
        self.assertEqual(a.shape,(9,10))
        self.assertTrue(np.all(a[:,7]<a[:,6]))
        self.assertTrue(np.all(a[:,8]<a[:,7]))
        for H in (.4,.5,.7):
            b=a[a[:,0]==H]
            self.assertTrue(np.all(np.diff(b[:,7])<0))
            self.assertLess(b[-1,7],.0003)
        c = table('gumbel')
        self.assertLess(c[2],.03)
        self.assertAlmostEqual(c[4],math.exp(-1))
        self.assertLess(abs(c[3]-c[4]),c[2])

    def test_strong_clock_and_bridge(self):
        for d,alpha,x,lo,median,hi in table('strong'):
            self.assertAlmostEqual(strong.clock(1.,.5,18.,alpha)[0]/d,1.)
            self.assertLess(lo,.5)
            self.assertGreater(hi,.5)
            self.assertAlmostEqual(median,.5)
            np.testing.assert_allclose(strong.bracket(d,x),[lo,hi])
            direct=1+2*sum((-1)**k*math.exp(-2*k*k*x) for k in range(1,15))
            self.assertAlmostEqual(strong.limit(x),direct,places=13)
        for p,H in ((.75,.4),(2.,.7)):
            d,rho = strong.clock(p,H,48.,20.)
            self.assertAlmostEqual(48.*((1+rho)**p-1)/(20*d**H),1.)
        with self.assertRaises(ValueError):
            strong.clock(.5,.5,8.,2.)


if __name__ == '__main__':
    unittest.main(verbosity=2)
