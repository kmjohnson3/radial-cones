# -*- coding: utf-8 -*-
"""Utilities for optimizing existing gradient waveforms, such as M. Lustig's min-time-gradient designer
"""

import math

import numba as nb
import numpy as np
from scipy import integrate, interpolate
from scipy.integrate import solve_ivp

__all__ = [
    "min_time_gradient",
]


@nb.jit(nopython=True, cache=True)  # pragma: no cover
def runge_kutta(ds: float, st: float, kvals: np.ndarray, smax: np.ndarray, gamma: float):
    r"""Runge-Kutta 4 for curve constrained

    Args:
        ds (float): spacing in arc length space
        st (float): previous value of speed
        kvals (array): 3 points of curve.
        smax (float): maximum slew
        gamma (float): gyromagnetic ratio

    Returns:
        float or None: step size dsdt or None
    """
      
    temp = gamma**2 * smax[0]**2 - abs(kvals[0]) ** 2 * st**4
    if temp < 0.0:
        return None
    k1 = ds / st * math.sqrt(temp)

    temp = gamma**2 * smax[1]**2 - abs(kvals[1]) ** 2 * (st + ds * k1 / 2) ** 4
    if temp < 0.0:
        return None
    k2 = ds / (st + ds * k1 / 2) * math.sqrt(temp)

    temp = gamma**2 * smax[1]**2 - abs(kvals[1]) ** 2 * (st + ds * k2 / 2) ** 4
    if temp < 0.0:
        return None
    k3 = ds / (st + ds * k2 / 2) * math.sqrt(temp)

    temp = gamma**2 * smax[2]**2 - abs(kvals[2]) ** 2 * (st + ds * k3) ** 4
    if temp < 0.0:
        return None
    k4 = ds / (st + ds * k3) * math.sqrt(temp)

    return k1 / 6 + k2 / 3 + k3 / 3 + k4 / 6


#  Arc length code translated from matlab
#    (c) Michael Lustig 2005
#    modified 2006 and 2007
#    Rewritten in Python in 2020 by Kevin Johnson

def min_time_gradient(
    c: np.ndarray, gmax: float, smax: float, dt: float, gamma: float, g0: float | None = 0, gfin: float | None = None, debug_plots: bool=False, fast_mode: bool=False
):
    r"""
    Given a k-space trajectory c(n), gradient and slew constraints. This
    function will return a new parametrization that will meet these
    constraint while getting from one point to the other in minimum time.

    Args:
        c (array): Curve in k-space given in any parametrization [1/cm]
                        Nx3 real array
        g0 (float): Initial gradient amplitude (leave empty for g0 = 0)
        gfin (float): Gradient value at the end of the trajectory. If not
                        possible, the result would be the largest possible
                        ampltude. (Leave empty if you don't care to get
                        maximum gradient.)
        gmax (float): Maximum gradient [G/cm] (3.9 default)
        smax (float): Maximum slew [G/Cm/ms]  (14.5 default)
        dt (float): Sampling time interval [ms] (4e-3 default)
        gamma (float): Gyromagnetic ratio

    Returns:
        tuple: (g, k, s, t) tuple containing

        - **g** - (array): gradient waveform [G/cm]
        - **k** - (array): exact k-space corresponding to gradient g.
        - **s** - (array): slew rate [G/cm/ms]
        - **time** - (array):  sampled time

    References:
        Lustig M, Kim SJ, Pauly JM. A fast method for designing time-optimal
        gradient waveforms for arbitrary k-space trajectories. IEEE Trans Med
        Imaging. 2008;27(6):866-873. doi:10.1109/TMI.2008.922699
    """

    
    def sdotmax(cs: interpolate.CubicSpline, s: np.ndarray, gmax: float, smax: float, gamma: float):
        # [sdot, k, ] = sdotMax(PP, p_of_s, s, gmax, smax)
        #
        # Given a k-space curve C (in [1/m] units), maximum gradient amplitude
        # (in T/m) and maximum slew-rate (in T/m/s).
        # This function calculates the upper bound for the time parametrization
        # sdot (which is a non scaled max gradient constaint) as a function
        # of s.
        #
        #   cs      --  spline polynomial   
        #   p_of_s  --  parametrization vs arclength
        #   s       --  arclength parametrization (0->1)
        #   gmax    --  maximum gradient (G/cm)
        #   smax    --  maximum slew rate (G/ cm*ms)
        #
        #   returns the maximum sdot (1st derivative of s) as a function of
        #   arclength s
        #   Also, returns curvature as a function of s and length of curve (L)
        #
        #  (c) Michael Lustig 2005
        #  last modified 2006

        # Absolute value of 2nd derivative in curve space using cubic splines
        cs2 = cs.derivative(2)  # spline derivative
        cs2_highres = cs2(s)  # evaluated along arc length
        k = np.linalg.norm(cs2_highres, axis=1)  # magnitude of 2nd derivative

        # calc I constraint curve (maximum gradient)
        sdot1 = gamma * gmax * np.ones_like(s)

        # calc II constraint curve (curve curvature dependent)
        sdot2 = np.sqrt(gamma * smax / (k + np.finfo(np.float64).eps))  # avoid division by zero

        # calc total constraint
        sdot = np.minimum(sdot1, sdot2)

        return sdot, k

    def variable_slew( s: np.ndarray, smax: float, factor: float = 0.5):
        """Variable slew rate function

        Args:
            s (array): Arc length vector
            smax (float): Maximum slew rate

        Returns:
            array: Slew rate as a function of arc length
        """

        smin = min(100, smax*factor)
        sdiff = smax - smin

        # Variable slew rate function
        abs_s = np.abs(s)
        width = 0.05 * np.max(s)
        s = np.minimum( smax, smin + sdiff * np.power( (abs_s / width), 0.5))

        return s


    # Check input
    if debug_plots:
        print("min_time_gradient: Converting k-space trajectory to minimum time gradient waveform")
        print('Input k-space trajectory shape:', c.shape, 'min:', c.min(), 'max:', c.max())
        print('g0:', g0, 'gfin:', gfin, 'gmax:', gmax, 'smax:', smax, 'dt:', dt, 'gamma:', gamma)

    # Create cubic spline representation of the input curve
    p = np.linspace(0, 1, c.shape[0], endpoint=True)
    cp = interpolate.CubicSpline(p, c, axis=0)  
    
    # Calculate the first derivative spline and convert to vector to allow norm
    cp1_spline = cp.derivative()  # first derivative spline
    p_highres = np.linspace(0, 1, c.shape[0], endpoint=True)  # high resolution p
    cp1_highres = cp1_spline(p_highres)

    # Calculate ds as a function of p 
    ds_p = np.linalg.norm(cp1_highres, axis=1)

    # s (arc length) vs p (input dimensions) to enable conversion
    s_of_p = integrate.cumulative_trapezoid(ds_p, p_highres, initial=0)
    curve_length = s_of_p[-1]

    # decide ds and compute st for the first point
    stt0 = gamma * smax  # always assumes first point is max slew
    st0 = stt0 * dt / 3  # start at 1/3 the gradient for accuracy close to g=0
    s0 = st0 * dt

    if fast_mode:
        ds = s0 / 1.5
    else:
        ds = s0 / 50

    # Calculate the number of points in arc length space
    ns = int(curve_length / ds)
    
    # Arc length vector
    s = np.linspace(0, curve_length, ns, endpoint=True)  # arc length vector
    s_half = np.linspace(0, curve_length, ns * 2 - 1, endpoint=True) # Double resolution arc length vector 
      
    # The full speed vestor starting from 0
    t_of_s_from0 = np.sqrt(2.* s / (gamma * smax))  # time from 0 to s in ms

    # Step size in arc length
    ds = s[1] - s[0]  # step size in arc length
    ds_half = s_half[1] - s_half[0]  # step size in arc length for half resolution

    # Now put curve in arc length coordinates
    cp_highres = cp(p_highres)  # Interpolate c at high resolution
    cs = interpolate.CubicSpline(s_of_p, cp_highres, axis=0)  
    cs_highres = cs(s)  # Interpolate c at high resolution

    cs1_spline = cs.derivative(1)  # first derivative spline
    cs1_highres = cs1_spline(s)  # first derivative at high resolution

    cs2_spline = cs.derivative(2)  # second derivative spline
    cs2_highres = cs2_spline(s)  # second derivative at high resolution

    if debug_plots:
        import matplotlib.pyplot as plt
        plt.figure()
        plt.plot(s, cs_highres[:, 0], label='cs_x')
        plt.plot(s, cs_highres[:, 1], label='cs_y')
        plt.plot(s, cs_highres[:, 2], label='cs_z')
        plt.xlabel('Curve vs Arc Length (s)')

        plt.figure()
        plt.plot(s, cs1_highres[:, 0], label='cs_x')
        plt.plot(s, cs1_highres[:, 1], label='cs_y')
        plt.plot(s, cs1_highres[:, 2], label='cs_z')
        plt.xlabel('Curve 1st derivative vs Arc Length (s)')

        plt.figure()
        plt.plot(s, cs2_highres[:, 0], label='cs_x')
        plt.plot(s, cs2_highres[:, 1], label='cs_y')
        plt.plot(s, cs2_highres[:, 2], label='cs_z')
        plt.xlabel('Curve 2nd derivative vs Arc Length (s)')

    if g0 is not None:
        variable_slew_rate = variable_slew(s_half, smax)  # Variable slew rate function
    else:
        variable_slew_rate = smax * np.ones_like(s_half)  # No variable slew rate if g0 is not given

    if gfin is not None:
        variable_slew_rate_reversed = variable_slew(s_half[::-1], smax)  # Variable slew rate function reversed
        variable_slew_rate = np.minimum(variable_slew_rate, variable_slew_rate_reversed)  
        
    # compute constraints (forbidden line curve)
    sdot, k = sdotmax(cs,  # Cubic spline of s_of_p
                     s_half,     # Linear arc length
                     gmax,  # maximum gradient
                     variable_slew_rate,  # maximum slew
                     gamma)  # gyromagnetic ratio
    
    # # if debug_plots:
    # import matplotlib.pyplot as plt
    # plt.figure()
    # #plt.plot(s_half, variable_slew_rate, label='Variable Slew Rate')
    # plt.plot(variable_slew_rate, label='Variable Slew Rate')
    # plt.xlabel('Arc Length (s)')
    # plt.ylabel('Slew Rate (G/cm/ms)')
    # plt.legend()
    # plt.show()

    if g0 is None:
        # Set g0 to zero and run two iterations 
        g0 = 0
        num_iter = 2        
    else:
        # set to desired gradient
        num_iter = 1
     
    # extend for the Runge-Kutte method
    k = np.pad(k, (2, 2), "constant", constant_values=(k[0],k[-1]))
    variable_slew_rate = np.pad(variable_slew_rate, (2, 2), "constant", constant_values=(variable_slew_rate[0], variable_slew_rate[-1]))
    koffset = 2

    if debug_plots:
        import matplotlib.pyplot as plt
        plt.figure()
        plt.plot(sdot, label='sdot')
        plt.legend()

        plt.figure()
        plt.plot(k, label='k')
        plt.legend()
        plt.show()

    # Initial forward integration
    for iteration in range(num_iter):
        
        # Get the start point of the curve assuming g0 is given 
        sta = np.zeros_like(s)
        if iteration > 0:
            # On secon pass use the backward pass from the first pass
            sta[0] = stb[0] 
        else:
            # On first pass use the initial gradient
            sta[0] = min(g0 * gamma + st0, gamma * gmax)  # start at g0 or maximum slew rate
                
        # solve ODE forward
        for n in range(1, s.shape[0]):
            kpos = 2*n  + koffset # k is calculated at double resolution

            # Runge-Kutta 4th order method to solve the ODE 
            dstds = runge_kutta(ds,                 # step size in arc length
                                sta[n - 1],         # previous value of speed
                                k[kpos : kpos + 4], # 4 points of curvative for RK4
                                variable_slew_rate[kpos : kpos + 4], # maximum slew rate  
                                gamma)              # gyromagnetic ratio
           

            if dstds is None:
                sta[n] = sdot[2*n]
            else:
                tmpst = sta[n - 1] + dstds
                sta[n] = min(tmpst, sdot[2*n])  # limit to maximum speed and full speed vector
        
        # Solve backwards
        stb = np.zeros_like(s)
        if gfin is None:
            stb[-1] = sta[-1]
        else:
            stb[-1] = min(max(gfin * gamma, st0), gamma * gmax)
        
        # solve ODE backwards
        for n in range(s.shape[0] - 2, -1, -1):
            kpos = 2 * n + koffset

            dstds = runge_kutta(ds,                         # step size in arc length
                                stb[n + 1],                 # previous value of speed
                                k[kpos - 2 : kpos + 1][::-1],  # 3 points of curvature for RK4, reversed (a negative-step slice is empty at n=0)
                                variable_slew_rate[kpos : kpos + 4], # maximum slew rate  
                                gamma)                      # gyromagnetic ratio

            if dstds is None:
                stb[n] = sdot[2*n]
            else:
                tmpst = stb[n + 1] + dstds
                stb[n] = min(tmpst, sdot[2*n])

        st_of_s = np.minimum(sta, stb)
    
    if debug_plots:
        plt.figure()
        plt.plot(sta, label='sta')
        plt.plot(stb, label='stb')
        plt.plot(st_of_s, label='st_of_s')
        #plt.plot(st_full, label='st_full')
        plt.legend()


    # compute time
    t_of_s = integrate.cumulative_trapezoid(1.0 / st_of_s, initial=0) * ds
    #t_of_s = np.hstack((0, t_of_s))
    #t = np.arange(t_of_s[0], t_of_s[-1] + 1e-10, dt)
    #t = np.linspace(t_of_s[0], t_of_s[-1], int(np.ceil((t_of_s[-1] - t_of_s[0]) / dt)) + 1  , endpoint=True)  # time vector
    #t_of_s = ds * np.cumsum( 1 / st_of_s)  # cumulative trapezoid is not working as expected    
    #t_of_s -= t_of_s[0]  # start at zero

    # if debug_plots:
    #     plt.figure()
    #     plt.plot(t_of_s, label='t_of_s')
    #     plt.plot(t_of_s_from0, label='t_of_s_from0')
    #     plt.title('t_of_s')
    #     plt.xlabel('Time (t)')
    #     plt.ylabel('Speed (st)')
    #     plt.legend()
    #     plt.show()


    # Compute number of points in time vector
    npts = int(np.ceil(t_of_s[-1] / dt) + 1)  # +1 to include the last point
    t = np.arange(npts) * dt
    t_of_s *= (1e-9+ np.max(t)) / np.max(t_of_s)  # rescale to match t
    # print('Max t_of_s:', np.max(t_of_s), 'Max t:', np.max(t))

    # if debug_plots:
    #     plt.figure()
    #     plt.plot(t_of_s, s)
    #     plt.title('t_of_s vs s')
    #     plt.show()
        

    # S as a function of t 
    #t_of_s = interpolate.interp1d(t_of_s, s)
    #interpolate.CubicSpline(t_of_s, s)
    #print('t_of_s shape:', t_of_s.shape, 's shape:', s.shape)
    s_of_t = np.clip(interpolate.interp1d(t_of_s, s, kind='linear')(t), 0, s[-1])
    #print('s_of_t shape:', s_of_t.shape)
    #print(f' s_of_t {s_of_t[:4]}')
    #s_of_t = t_of_s(t)

    # if debug_plots:
    #     plt.figure()
    #     plt.plot(s_of_t, t)
    #     plt.title('s_of_t vs t')
    #     plt.xlabel('Arc length (s)')
    #     plt.ylabel('Time (t)')
    #     plt.show()


    # Recalc the curve
    c_out = np.squeeze(cs(s_of_t))
    
    # Get the gradient waveform
    g = np.diff(c_out, axis=0) / gamma / dt
    t = t[:-1]  # remove last point to match g shape

    k = integrate.cumulative_trapezoid(g, t, initial=0, axis=0) * gamma
    k = np.cumsum( g, axis=0) * gamma * dt  # cumulative trapezoid is not working as expected

    if debug_plots:
        print(f'Range out = {k[0,0] - k[-1,0]} vs {c[0,0] - c[-1,0]}')
        print(f'Range out = {k[0,1] - k[-1,1]} vs {c[0,1] - c[-1,1]}')
        print(f'Range out = {k[0,2] - k[-1,2]} vs {c[0,2] - c[-1,2]}')

        print(f'Center out = {k[k.shape[0] // 2,0] + c[0,0]} vs {c[c.shape[0] // 2,0]}')
        print(f'Center out = {k[k.shape[0] // 2,1] + c[0,1]} vs {c[c.shape[0] // 2,1]}')
        print(f'Center out = {k[k.shape[0] // 2,2] + c[0,2]} vs {c[c.shape[0] // 2,2]}')
            
    # Calculate slew rate
    s = np.diff(g, axis=0) / dt

    if debug_plots:
        plt.figure()
        plt.plot(t, g[:, 0], label='g_x')
        plt.plot(t, g[:, 1], label='g_y')
        plt.plot(t, g[:, 2], label='g_z')
        plt.plot(t, np.sqrt(np.sum(g**2, axis=1)), label='g_total')
        plt.legend()
        plt.xlabel('Time (s)')

        plt.figure()
        plt.plot(t[:-1], s[:, 0], label='s_x')
        plt.plot(t[:-1], s[:, 1], label='s_y')
        plt.plot(t[:-1], s[:, 2], label='s_z')
        plt.plot(t[:-1], np.sqrt(np.sum(s**2, axis=1)), label='s_total')
        plt.legend()
        plt.xlabel('Time (s)')

        plt.show()


    return g, k, s, t

