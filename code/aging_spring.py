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

    Samples sign(x) and log|x| on the first grid point at or after each
    requested time. Zero and turning times refer to the numerical trajectory
    and are recorded at the right endpoint of the step that detects them.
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


def _step_count(duration, dt):
    if not (dt > 0 and duration > 0):
        raise ValueError("duration and dt must be positive")
    steps = round(duration / dt)
    if steps < 1 or not np.isclose(steps * dt, duration, rtol=1e-12, atol=1e-14):
        raise ValueError("duration must be an integer multiple of dt")
    return steps


@njit(parallel=True, cache=True)
def _kicks(u, g, n, dt, seed, output_steps, probabilities):
    """Track W = x/x' up to the first turn. Store that event separately
    from N so numerical underflow of a tiny probability cannot count as a turn.
    Times use s = eps*(t - t_star). A turn step of steps+1 means censored.
    """
    steps = output_steps[-1]
    kick = 2 * np.sqrt(g * dt)
    omega = np.exp(-0.5 * (u + (np.arange(steps) + 0.5) * dt))
    c, s = np.cos(omega * dt), np.sin(omega * dt)
    turn_step = np.full(n, steps + 1, dtype=np.int64)
    for i in prange(n):
        np.random.seed(seed * 1000003 + i)
        w = 0.0
        col = 1
        for j in range(steps):
            grow_v = c[j] - w * omega[j] * s[j]
            if grow_v <= 0:
                turn_step[i] = j + 1
                break
            w = (w * c[j] + s[j] / omega[j]) / grow_v
            w *= np.exp(kick * np.random.standard_normal())
            if probabilities.shape[1] and j + 1 == output_steps[col]:
                probabilities[i, col] = np.exp(-np.exp(-(u + (j + 1) * dt)) * (1 + w))
                col += 1
    return turn_step


def share_still_going(u, g=0.5, n=20000, dt=1e-3, seed=0, horizon=32.0):
    """Fraction without a turn by scaled time max(u, 0) + horizon, for p=1."""
    steps = _step_count(horizon - min(u, 0.0), dt)
    turn = _kicks(u, g, n, dt, seed, np.array([0, steps]), np.empty((n, 0)))
    return np.mean(turn > steps)


def share_never_turning(u, g=0.5, n=20000, dt=1e-3, seed=0):
    """Compatibility wrapper for the original finite horizon of 16."""
    return share_still_going(u, g, n, dt, seed, horizon=16.0)


def fair_game_paths(n, s_max, steps_out, dt=1e-3, seed=0, *, return_turn_indices=False):
    """At p=1 and g=1/2 kick at t_star. Return actual grid times, conditional
    probabilities, and the fraction with positive velocity up to each time.
    The last observation is at s_max even if the output strides differ.
    With return_turn_indices=True also give the first output index at or
    after each turn (the number of observations if no turn was seen).
    """
    steps = _step_count(s_max, dt)
    if not 1 <= steps_out <= steps:
        raise ValueError("use between 1 and the number of integration steps")
    grid = np.rint(np.linspace(0, steps, steps_out + 1)).astype(np.int64)
    chance = np.zeros((n, grid.size))
    chance[:, 0] = np.exp(-1.0)
    turn = _kicks(0.0, 0.5, n, dt, seed, grid, chance)
    turned = np.searchsorted(np.sort(turn), grid, side="right")
    result = grid * dt, chance, (n - turned) / n
    if return_turn_indices:
        return (*result, np.searchsorted(grid, turn))
    return result


def fair_game(n, s_max, steps_out, dt=1e-3, seed=0):
    """Return the martingale samples. Use fair_game_paths for the time grid."""
    return fair_game_paths(n, s_max, steps_out, dt, seed)[1]


def late_kick(a=20.0, duration=1000.0, p=0.75, eps=1.0, sigma=1.0, dt=0.01, seed=3):
    """Trace a unit kick until the first turn or the requested horizon.

    The integrating factor is relative to the kick, so M(a)=1. Track the
    logarithms of velocity and weighted velocity to see both on the same plot.
    """
    steps = _step_count(duration, dt)
    t = a + np.arange(steps + 1) * dt
    inc = sigma * np.sqrt(dt) * np.random.default_rng(seed).standard_normal(steps)
    omega = np.exp(-0.5 * eps * (t[:-1] + 0.5 * dt)**p)
    c = np.cos(omega * dt)
    s = dt * np.sinc(omega * dt / np.pi)
    log_y = np.zeros(steps + 1)
    w = 0.0
    for j in range(steps):
        factor = c[j] - w * omega[j]**2 * s[j]
        if factor <= 0:
            return t[:j+1], log_y[:j+1] - np.r_[0., inc[:j].cumsum()], log_y[:j+1]
        w = (w * c[j] + s[j]) * np.exp(inc[j]) / factor
        log_y[j+1] = log_y[j] + np.log(factor)
    return t, log_y - np.r_[0., inc.cumsum()], log_y


@njit(parallel=True, cache=True)
def point_of_no_return(n, p, L, g, s_max, dt=2e-3, seed=0):
    """Approximate the threshold between turning and nonturning kicks for p>1/2.

    Time is scaled by the ageing rate at the moment t0 where that rate equals
    the frequency: s = p*eps*t0**(p-1)*(t - t0), and L = eps*t0**p. We use the last zero of a solution
    with x'(s_max)=0, integrating backwards with r = x'/x.
    If no zero occurs in the simulated window, return its lower endpoint.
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
