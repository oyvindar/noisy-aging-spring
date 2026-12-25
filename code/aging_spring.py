"""Simulations of the aging spring with random friction,

    x'' + sigma*xi(t)*x' + exp(-eps*t**p)*x = 0,

where xi is white noise with mean zero. With M = exp(sigma*B) the equation is
(M x')' + M exp(-eps*t**p) x = 0. One time step rotates (x, x') exactly with
the stiffness frozen, and then multiplies x' by exp(-sigma*dB).
"""
import numpy as np
from numba import njit, prange


@njit(nogil=True, cache=True)
def swing(p, eps, sigma, times, dt=0.02, seed=0, room=2000):
    """Follow one spring from x = 1, x' = 0 until times[-1].

    x and x' come to differ by factors like 10**400, so the state is log|x|,
    d = log|x'/x| and the signs of x and x*x'.

    Returns sign(x) and log|x| at `times`, the times of the zero crossings,
    and the times of the turning points with log|x| there.
    """
    np.random.seed(seed)
    sign, logx = np.empty(len(times)), np.empty(len(times))
    zeros, turns, peaks = np.empty(room), np.empty(room), np.empty(room)
    n_zeros = n_turns = n_out = 0
    sx, sxv, lx, d = 1.0, -1.0, 0.0, -50.0  # x' = 0 up to rounding
    kick = sigma * np.sqrt(dt)
    step = 0
    while n_out < len(times):
        logk = -eps * ((step + 0.5) * dt) ** p
        if d > -32 or logk - d > -32:  # otherwise x and M x' stay constant
            theta = np.exp(0.5 * logk) * dt
            c, s = np.cos(theta), dt * np.sinc(theta / np.pi)
            grow_x = c + sxv * np.exp(d) * s
            grow_v = c - sxv * np.exp(logk - d) * s
            lx += np.log(abs(grow_x))
            d += np.log(abs(grow_v)) - np.log(abs(grow_x))
            if max(n_zeros, n_turns) == room:
                raise ValueError("too many zeros, increase room")
            if grow_x < 0:
                zeros[n_zeros] = (step + 1) * dt
                n_zeros, sx, sxv = n_zeros + 1, -sx, -sxv
            if grow_v < 0:
                turns[n_turns], peaks[n_turns] = (step + 1) * dt, lx
                n_turns, sxv = n_turns + 1, -sxv
        if sigma > 0:
            d -= kick * np.random.standard_normal()
        step += 1
        while n_out < len(times) and step * dt >= times[n_out] - 1e-9:
            sign[n_out], logx[n_out] = sx, lx
            n_out += 1
    return sign, logx, zeros[:n_zeros], turns[:n_turns], peaks[:n_turns]


@njit(parallel=True, cache=True)
def share_never_turning(u, g=0.5, n=20000, dt=1e-3, seed=0):
    """Kick n springs with p = 1 from x = 0 at scaled time u = eps*(t - t_star).

    Returns the share whose velocity never vanishes. The noise strength is
    g = sigma**2/(4*eps); g = 1/2 is the case sigma**2 = 2*eps. The springs are
    followed for 16 time units after max(u, 0). For g <= 1/2 the share is then
    right to about 0.001.
    """
    steps = int((16 - min(u, 0.0)) / dt)
    kick = 2 * np.sqrt(g * dt)
    omega = np.exp(-0.5 * (u + (np.arange(steps) + 0.5) * dt))
    c, s = np.cos(omega * dt), np.sin(omega * dt)
    never = np.zeros(n)
    for i in prange(n):
        np.random.seed(seed * 1000003 + i)
        w = 0.0  # x/x', infinite at a turning point
        for j in range(steps):
            grow_v = c[j] - w * omega[j] * s[j]
            if grow_v <= 0:
                break
            w = (w * c[j] + s[j] / omega[j]) / grow_v
            w *= np.exp(kick * np.random.standard_normal())
        else:
            never[i] = 1
    return never.mean()


@njit(parallel=True, cache=True)
def fair_game(n, s_max, steps_out, dt=1e-3, seed=0):
    """Chance of never turning back, given the past, for n springs kicked at
    t_star (p = 1, sigma**2 = 2*eps). Row i holds spring i at `steps_out + 1`
    equally spaced scaled times from 0 to s_max; 0 means it has turned back.
    """
    every = int(round(s_max / steps_out / dt))
    kick = np.sqrt(2 * dt)
    chance = np.zeros((n, steps_out + 1))
    chance[:, 0] = np.exp(-1.0)
    for i in prange(n):
        np.random.seed(seed * 1000003 + i)
        w = 0.0
        for j in range(every * steps_out):
            omega = np.exp(-0.5 * (j + 0.5) * dt)
            c, s = np.cos(omega * dt), np.sin(omega * dt)
            grow_v = c - w * omega * s
            if grow_v <= 0:
                break
            w = (w * c + s / omega) / grow_v
            w *= np.exp(kick * np.random.standard_normal())
            if (j + 1) % every == 0:
                chance[i, (j + 1) // every] = np.exp(-np.exp(-(j + 1) * dt) * (1 + w))
    return chance


@njit(parallel=True, cache=True)
def point_of_no_return(n, p, L, g, s_max, dt=2e-3, seed=0):
    """Last time from which a kicked spring still turns back, for general p.

    Time is scaled by the ageing rate at the moment t0 where that rate equals
    the frequency: s = p*eps*t0**(p-1)*(t - t0), and L = eps*t0**p. This point
    is the last zero of the bounded solution, found by stepping backwards from
    s_max with r = x'/x.
    """
    s_min = max(-14.0, -0.98 * p * L)
    steps = int((s_max - s_min) / dt)
    s_mid = s_max - (np.arange(steps) + 0.5) * dt
    omega = np.exp(-0.5 * L * ((1 + s_mid / (p * L)) ** p - 1))
    c, s = np.cos(omega * dt), np.sin(omega * dt)
    kick = 2 * np.sqrt(g * dt)
    out = np.full(n, s_min)
    for i in prange(n):
        np.random.seed(seed * 1000003 + i)
        r = 0.0
        for j in range(steps):
            r *= np.exp(kick * np.random.standard_normal())
            shrink_x = c[j] - r / omega[j] * s[j]
            if shrink_x <= 0:
                out[i] = s_max - j * dt - np.arctan(omega[j] / r) / omega[j]
                break
            r = (r * c[j] + omega[j] * s[j]) / shrink_x
    return out
