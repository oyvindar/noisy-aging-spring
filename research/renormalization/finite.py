"""Test the random first curvature correction on a common two-sided grid.

The endpoint value of the fractional Brownian motion is set to zero. This
adds a pathwise constant and cancels in all spring quantities and ratios.
"""
import csv
import numpy as np
from numba import njit
from scipy.fft import rfft, irfft
from scipy.stats import kstest
from kick import ROOT, profile

SEED = 261226
LEVELS = (12., 24., 48.)


def paths(H, n, steps, count, seed):
    """Circulant embedding for n fractional Gaussian increments."""
    k = np.arange(n+2, dtype=float)
    cov = np.r_[1., .5*np.diff(k**(2*H), n=2)]/steps**(2*H)
    embed = np.r_[cov, cov[-2:0:-1]]
    eig = rfft(embed).real
    if np.min(eig)<0.:
        raise ArithmeticError('negative embedding eigenvalue')
    rng = np.random.default_rng(seed)
    for start in range(0, count, 32):
        shape = (min(32, count-start), 2*n)
        data = rng.standard_normal(shape)
        yield irfft(rfft(data,axis=1)*np.sqrt(eig),axis=1)[:,:n].copy()


@njit(cache=True)
def solve(inc, alpha, s, h, cosines, propagators, K, end):
    """Backwards from w=1, flux=0, return last zero and its curvature term."""
    m, n = inc.shape
    modes = K.shape[0]
    ans = np.full((m,modes+1), np.nan)
    for row in range(m):
        for mode in range(modes):
            flux, w, b, integral = 0., 1., 0., 0.
            for i in range(n-1,-1,-1):
                db = inc[row,i]
                M = np.exp(alpha*(b-.5*db))
                co, sn = cosines[mode,i], propagators[mode,i]
                wn = co*w-sn*flux/M
                fn = co*flux+sn*K[mode,i]*M*w
                if wn<=0.:
                    tau = w/(w-wn)
                    ans[row,mode] = end-h*(n-1-i+tau)
                    if mode==0:
                        M0 = np.exp(alpha*(b-tau*db))
                        f0 = flux+tau*(fn-flux)
                        # Integrate the final fraction using linear w there.
                        integral += tau*h*M*K[0,i]*(4*s[i]-2*s[i]**2)*w*w/3
                        ans[row,-1] = integral*M0/(f0*f0)
                    break
                if mode==0:
                    integral += h*M*K[0,i]*(4*s[i]-2*s[i]**2)*(.5*(w+wn))**2
                w,flux,b = wn,fn,b-db
    if not np.isfinite(ans).all():
        raise ArithmeticError('extend the simulated range')
    return ans


def grid(p, levels, steps, start, end):
    h = 1./steps
    s = start + (np.arange(int((end-start)*steps))+.5)*h
    K = np.array([np.exp(-2*s)]+[profile(p,L,s) for L in levels])
    freq = np.sqrt(K)
    assert h*freq.max()<1.
    return s,h,np.cos(freq*h),np.sin(freq*h)/freq,K,end


def paired(H, alpha, count, steps, levels, start=-3, end=20, p=2.):
    a = grid(p,levels,steps,start,end)
    b = grid(p,levels,steps//2,start,end)
    values = []
    for inc in paths(H,len(a[0]),steps,count,SEED+round(100*H)):
        fine = solve(inc,alpha,*a)
        coarse = solve(inc[:,::2]+inc[:,1::2],alpha,*b)
        values.append((fine,coarse))
    return [np.vstack(t) for t in zip(*values)]


def finite_rows(H, alpha=.65, count=2048, steps=512, p=2.):
    fine,coarse = paired(H,alpha,count,steps,LEVELS,p=p)
    def rms(v):
        return np.mean(v*v)**.5
    for i,L in enumerate(LEVELS):
        scale = (1-1/p)/L
        error = lambda a: a[:,1+i]-a[:,0]-scale*a[:,-1]
        yield [H,p,alpha,L,count,steps,rms(fine[:,i+1]-fine[:,0]),rms(error(fine)),
               rms(error(fine)-error(coarse)),rms(fine[:,i+1]-coarse[:,i+1])]


def brownian_law(count=4096,steps=256):
    # For alpha=2 the infinite exponential profile gives 2 S + log(4) ~ Gumbel.
    a,b = paired(.5,2.,count,steps,(),start=-3,end=24)
    z = 2*a[:,0]+np.log(4)
    return [count,steps,kstest(z,'gumbel_r').statistic,
            np.mean(z<=0.),np.exp(-1.),np.sqrt(np.mean((a[:,0]-b[:,0])**2))]


if __name__=='__main__':
    with (ROOT/'finite.csv').open('w',newline='') as f:
        writer = csv.writer(f,lineterminator='\n')
        writer.writerow(['H','p','alpha','L','paths','steps_per_unit','leading_rms',
                         'corrected_rms','paired_residual_change','paired_zero_change'])
        for H in (.4,.5,.7):
            for row in finite_rows(H):
                writer.writerow(row)
                print(*row,flush=True)
    with (ROOT/'gumbel.csv').open('w',newline='') as f:
        writer = csv.writer(f,lineterminator='\n')
        writer.writerow(['paths','steps_per_unit','KS','empirical_at_zero',
                         'exact_at_zero','paired_zero_change'])
        row = brownian_law()
        writer.writerow(row)
        print(*row)
