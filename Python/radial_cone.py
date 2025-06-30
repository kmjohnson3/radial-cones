# %%
import numpy as np
from scipy.interpolate import interp1d
from min_time_gradient import *    
import matplotlib.pyplot as plt
import torch
import math
import numpy as np
from scipy.linalg import expm

# Custom NUFFT ops
from nufft_ops import NUFFT, NUFFTadjoint
import nufft_extension


class radial_cones_optimizer(torch.nn.Module):
    '''
    Module to optimize rotations matrix for radial cones

    Input:
        kcone: (N,3)array of k-space points of cone
        R: (N,3,3) array of rotation matrices to initialize the transform

    Output:
        K: full
 
    '''

    def __init__(self, kcone, ileaves, device=None):
        super(radial_cones_optimizer, self).__init__()
        
        # fixed cone
        self.kcone = torch.nn.Parameter(
            torch.tensor(kcone, dtype=torch.float32, device=device), 
            requires_grad=False)
        
        # Estimate the gradient
        g = torch.diff(self.kcone, dim=1, append=self.kcone[:,-1].unsqueeze(1))
        gmag = torch.sqrt(torch.sum(g**2, dim=0))

        # Use kr^2 as the weighting
        kr = gmag*torch.sum(self.kcone**2, dim=0)
        print(f'kr shape {kr.shape}')
        kr = torch.tile(kr, (ileaves,1))
        print(f'kr shape {kr.shape}')
        kr = torch.reshape(kr, (1,-1))
        print(f'kr shape {kr.shape}')

        # self.kw = torch.nn.Parameter(
        #     torch.tensor( kr, dtype=torch.float32),
        #     requires_grad=True)

        # self.kw = torch.nn.Parameter(
        #     torch.tensor( torch.ones_like(kr), dtype=torch.float32),
        #     requires_grad=True, device=device)
        
        # quaternions rotation matrices  
        qrot = torch.randn((ileaves,4), dtype=torch.float32, device=device)
        qrot = self.norm_qrot(qrot)

        self.qrot = torch.nn.Parameter(qrot, requires_grad=True) 

        # Calculate kw
        qrot_norm = self.norm_qrot(self.qrot)
        R = self.qrot_to_matrix(qrot_norm)
        k_full = torch.matmul(R, self.kcone)
        k_full = k_full.permute(0,2,1)

        # # Calc Kw
        with torch.no_grad():
            kw = pipe_menon_dcf( k_full, (320,320,320))
        self.kw = torch.nn.Parameter(
            torch.tensor( kw, dtype=torch.float32),
            requires_grad=True)


    def norm_qrot(self,input):
        # Normalize 
        return input/torch.sqrt(torch.sum(input**2,dim=1, keepdim=True))

    def qrot_to_matrix(self,input):
        ''' 
        Convert quaternions to rotation matrix

        Input:
            N: ileaves x 4 rotation in quaternions
        
        Output:
            R: ileaves x 3 x 3 rotation matrix
        '''

        a = input[:, 0]
        b = input[:, 1]
        c = input[:, 2]
        d = input[:, 3]

        R11 = a*a + b*b - c*c - d*d
        R12 = 2*(b*c - a*d)
        R13 = 2*(b*d + a*c)

        R21 = 2*(b*c + a*d)
        R22 = a*a - b*b + c*c - d*d
        R23 = 2*(c*d - a*b)

        R31 = 2*(b*d - a*c)
        R32 = 2*(c*d + a*b)
        R33 = a*a - b*b - c*c + d*d

        row1 = torch.stack((R11, R12, R13), dim=1)
        row2 = torch.stack((R21, R22, R23), dim=1)
        row3 = torch.stack((R31, R32, R33), dim=1)
        R = torch.stack((row1, row2, row3), dim=1)

        return R
    
    def get_rotation_matrix(self):
        qrot_norm = self.norm_qrot(self.qrot)
        R = self.qrot_to_matrix(qrot_norm)
        return R

    def get_kw(self):
        return self.kw

    def forward(self):
        qrot_norm = self.norm_qrot(self.qrot)
        R = self.qrot_to_matrix(qrot_norm)
        k_full = torch.matmul(R, self.kcone)
        k_full = k_full.permute(0,2,1)
        return k_full, self.kw

def build_cone( t, kmax, cone_angle, cone_power, phase_fact, swap_xy=True):
    kmax_rad = kmax * np.cos(np.deg2rad(cone_angle))
    
    # Outward radial
    kCone = np.zeros((len(t), 3))
    kCone[:,2] = t * kmax_rad

    # Cone 
    kTr = (np.abs(t) ** 2) * kmax * np.sin(np.deg2rad(cone_angle))
    phi = (np.abs(t) ** cone_power)
    phi = phase_fact * phi * 2 * np.pi

    if swap_xy:
        kCone[:,0] = np.cos(phi) * kTr * np.sign(t)
        kCone[:,1] = np.sin(phi) * kTr * np.sign(t)
    else:
        kCone[:, 0] = np.cos(phi) * kTr 
        kCone[:, 1] = np.sin(phi) * kTr

    return kCone


def compute_cone_rephaser( kOut, kIn, echo_frac):

    # Need to design prewinder match the k-space trajectory to ideal
    if echo_frac > 0:
        
        # shift assuming input k start
        kOut_Aprox = kOut + kIn[0,:]

        # Interpolate array 
        tt = np.arange(kOut_Aprox[:,0].size)
        f_interpX = interp1d(tt, kOut_Aprox[:, 0], kind='linear', fill_value="extrapolate")
        f_interpY = interp1d(tt, kOut_Aprox[:, 1], kind='linear', fill_value="extrapolate")
        f_interpZ = interp1d(tt, kOut_Aprox[:, 2], kind='linear', fill_value="extrapolate")

        # Interpolate and find the min
        ttt = np.linspace(tt[0], tt[-1],10000)
        kx = f_interpX(ttt)
        ky = f_interpY(ttt)
        kz = f_interpZ(ttt)
        kr = kx**2 + ky**2 + kz**2
        min_index = np.argmin(kr)

        k_offset = [kIn[0,0] - kx[min_index], 
                    kIn[0,1] - ky[min_index], 
                    kIn[0,2] - kz[min_index]]
        
    else:
        k_offset = [0.0, 0.0, 0.0]

    return np.array(k_offset)


def arc_and_cost( kA ,kmax):

    # Calculate the 
    grad = np.diff(kA, axis=0, prepend=0)
    arc_length = np.sqrt(np.sum(grad**2, axis=1))
    total_length = np.sum(arc_length) / kmax
    
    # Kspace radius
    idx_positive = np.argmax(kA[:,2] > 0 )
    kA = kA[idx_positive:,:]
    k_r = np.sqrt(np.sum(kA ** 2, axis=1))
    
    # K-Space radius
    rr = np.linspace(np.min(k_r), np.max(k_r), 1000)

    kx_1 = np.interp(rr, k_r, kA[:, 0])
    ky_1 = np.interp(rr, k_r, kA[:, 1])
    kz_1 = np.interp(rr, k_r, kA[:, 2])

    arc_length_vs_radius = np.sqrt(np.diff(kx_1)**2 + np.diff(ky_1)**2 + np.diff(kz_1)**2)
        
    # Idealized will increase with radius squared
    rr_sq = rr[:-1] ** 2
    scale = np.sum(rr_sq * arc_length_vs_radius) / np.sum(rr_sq ** 2)

    cost = np.sum((rr_sq*scale - arc_length_vs_radius)**2)

    return total_length, cost



def make_base_cone_flex(opxres,fov,maxbw,gmax,smax,readout_time,cone_angle,T,frac, ileaves=5000):
    '''
    Code to make a cone for Radial Cones Trajectory

    Inputs:
        opxres = resolution in pixels
        fov    = field of view in m
        maxbw  = max readout bandwidth (+/-) Hz
        gmax   = max gradient in T/m
        smax   = max slew T/m/s
        readout_time = time for readout in s
        cone_angle = angle at edge of k-space in degrees
        T = update time in s

    Outputs:
        k = 3d k space trajectory
        time = time points in s
        g = required gradients

    '''

    res_m = fov / opxres  # m
    kmax = 1. / ( 2* res_m)
    #conversion = fov / res / kmax / 2
    gamma = 42.58e6         # Hz/T
    bwmax = 2*maxbw         # Bandwidth in Hz
    gmax_bw = bwmax / ( gamma * fov)
    
    print('Cone Design Inputs:')
    print('  Resolution =', res_m, ' [m]')
    print('  Xres =', opxres)
    print('  Fov  =', fov)
    print('  Maxbw =', maxbw)
    print('  Smax =', smax)
    print('  Readout Time =', readout_time, ' [s]')
    print('  Cone Angle =', cone_angle, ' [degrees]')
    print('  Kmax =', kmax, ' [m^-1] ')
    print('  Gmax =', gmax, ' [T/m]')
    print('  Gmax_bw =', gmax_bw, ' [T/m]')
    print('  Ileaves=', ileaves)

    # Calculate nyquist radius
    if frac > 0.5:
        nyquist_radius = np.sqrt( ileaves / (np.pi/2))
    else:
        # This will be in pixels
        nyquist_radius = np.sqrt( ileaves / (np.pi/4))
    nyquist_radius /= opxres
    print('Nyquist Radius =', nyquist_radius)

    
    # 
    # p is the power that contols coverage on the cone 
    #  
    p = np.arange(0.1, 5.001, 0.1)
    

    # t is a dimensionless time vector
    # t: 1000 points from (1-2*frac) to 1
    t = np.linspace(1 - 2 * frac, 1, 2000)

    cost = np.zeros(len(p))
    for p_idx in range(len(p)):
        
        fact = 0.0
        
        # Refine with sequential step sizes
        for step in [5, 1.0, 0.5, 0.1, 0.05, 0.01, 0.005]:
            rtime = 0

            # Loop until the readout duration is met.
            while rtime < readout_time:
                
                fact += step

                kIn = build_cone(t, kmax, cone_angle, p[p_idx], fact)

                if frac > 0.5:
                    # Gradients start on
                    (gg, kk, ss, tt) = min_time_gradient(kIn, g0=None, gfin=None, gmax=gmax_bw, smax=smax, dt=16e-6, gamma=gamma, fast_mode=True)
                else:
                    # Gradients start at zero
                    (gg, kk, ss, tt) = min_time_gradient(kIn, g0=0.0, gfin=None, gmax=gmax_bw, smax=smax, dt=16e-6, gamma=gamma, fast_mode=True)

                rtime = np.max(tt)
                # print(f'Readout time = {rtime} ms, target = {readout_time} ms, fact = {fact}')

            fact -= step

        # Calculates the starting point of the cone
        k_offset = compute_cone_rephaser( kk, kIn, frac)
        kA = kk + k_offset

        # print(f'Start = {kA[0,:]}')
        # print(f'Stop = {kA[-1:]}')

        # print(f'Start = {k[0,:]}')
        # print(f'Stop = {k[-1:]}')

        # import matplotlib.pyplot as plt
        # plt.figure()
        # plt.plot(kA[:,0])
        # plt.plot(kA[:,1])
        # plt.plot(kA[:,2])
        # plt.plot(kk[:,0])
        # plt.plot(kk[:,1])
        # plt.plot(kk[:,2])

        # plt.figure()
        # plt.plot(k[:,0])
        # plt.plot(k[:,1])
        # plt.plot(k[:,2])
        # plt.show()

    
        # plt.figure()
        # plt.title('KR')
        # plt.plot(rr, kR[:,0])
        # plt.plot(rr, kR[:,1])
        # plt.plot(rr, kR[:,2])
        # plt.show()

        # plt.figure()
        # plt.title('Error')
        # plt.plot(f_fit)
        # plt.plot(arc_length)
        # plt.show()

        arc_length, current_cost = arc_and_cost( kA, kmax)

        cost[p_idx] = current_cost
        print(f'E = {p[p_idx]:.2f} Length Factor = {arc_length:.3f} Error = {cost[p_idx]:.7f}')

        if p_idx > 1 and (cost[p_idx] > cost[p_idx - 1]):
            break


    # Select the ideal exponent from the cost vector.
    idx = np.argmin(cost[:p_idx])
    p_ideal = p[idx]
    # Optionally, refine p_ideal by quadratic fitting.

    p_in = np.array([p[idx-1], p[idx], p[idx+1]])  
    cost_in = np.array([cost[idx-1], cost[idx], cost[idx+1]])

    p_fit = np.polyfit(p_in, cost_in, 2)
    print("Quadratic Fit Coefficients:", p_fit)
    print("p_in =", p_in)
    print("cost_in =", cost_in)
    p_ideal = -p_fit[1] / (2 * p_fit[0])

    print("Ideal Exponent =", p_ideal)

    # ------------ Recalculate with ideal exponent ------------
    fact = 0.0
    for step in [1, 0.5, 0.1, 0.05, 0.01, 0.005]:
        rtime = 0
        while rtime < readout_time:

            fact += step
            kIn = build_cone(t, kmax, cone_angle, p_ideal, fact)

            #initSolution(kIn/100, g0=None, gfin=None, gmax=gmax_bw/10*1000, smax=15, dt=4e-3, ds=None, rv=False)
            # (g, k, s, t) = optim.min_time_gradient(kIn/100, 0.0, 0.0, gmax=gmax_bw/10*1000, smax=15, dt=4e-3, gamma=4.257)
            # plt.figure()
            # plt.plot(g)
            # plt.figure()
            # plt.plot(s)
            # plt.show()


            if frac > 0.5:
                # Gradients start on
                (gg, kk, ss, tt) = min_time_gradient(kIn, g0=None, gfin=None, gmax=gmax_bw, smax=smax, dt=T, gamma=gamma)
            else:
                # Gradients start at zero
                (gg, kk, ss, tt) = min_time_gradient(kIn, g0=0.0, gfin=None, gmax=gmax_bw, smax=smax, dt=T, gamma=gamma)

            rtime = np.max(tt)
            print(f'Fact = {fact} readout time = {rtime} fact {fact}')
        fact -= step

    # Calculates the starting point of the cone
    k_offset = compute_cone_rephaser( kk, kIn, frac)
    kA = kk + k_offset
    gA = gg

    # import matplotlib.pyplot as plt
    # plt.figure()
    # # plt.plot(kk[:,0] + ktotal[0], label='kx')
    # # plt.plot(kk[:,1] + ktotal[1], label='ky')
    # # plt.plot(kk[:,2] + ktotal[2], label='kz')
    # plt.plot(kA[:,0], label='kx')
    # plt.plot(kA[:,1], label='ky')
    # plt.plot(kA[:,2], label='kz')
    # plt.title('Offset pulse in design')
    # plt.legend()
    # plt.show()

    # Prephaser area
    ktotal = k_offset

    # Calculate 
    arc_length, cost_ideal = arc_and_cost( kA, kmax)
    print("Ideal recalculation: Length Factor =", arc_length, "Error =", cost_ideal)

    # --- Determine the pre_area based on the fraction ---
    if frac == 0.5:
        pre_area = np.array([0, 0, 0])
    else:
        pre_area = -ktotal / (gamma)
    print(f'Prephasing area = {pre_area}')

    # Calculate the max slew rate for all 3 axes
    smax3 = smax / np.sqrt(3)
    gmax3 = gmax / np.sqrt(3)

    g_pre = []
    g_read = []
    g_post = [] 

    # Ramp each gradient to zero
    for i in range(3):

        # Get the gradient
        gread = gA[:, i]

        # Readout time
        g_read.append(gread)
        
        # Calculate the time to ramp down to 0 (G/cm) / (G/cm/s)
        time_ramp_down = abs(gread[-1]) / smax3
        time_ramp_up = abs(gread[0]) / smax3

        # Append a ramp up and ramp down to 0
        gramp_up = np.linspace(0, gread[0], 1 + int(np.ceil(time_ramp_up / T)))
        gramp_down = np.linspace(gread[-1], 0, 1 + int(np.ceil(time_ramp_down / T)))
        
        # # Crop padded 1st/last point
        # gramp_up = gramp_up[:-1]
        # gramp_down = gramp_down[1:]

        # Calculate the area of the ramp up/down
        area_ramp_up = np.sum(gramp_up)*T
        area_ramp_down = np.sum(gramp_down)*T
  
        # Add prephaser
        area_prephase = -pre_area[i] - area_ramp_up

        if np.sign(area_prephase) == np.sign(area_ramp_up):
            
            print('Combining prephaser with ramp up')
            
            # In this case, we can combine the prephaser with the ramp up
            g_prephase, res_ga, res_g = make_trapezoid(gmax3, smax3, area_prephase, T)

            zero_to_grad = gramp_up.size   # Points to zero from start. /
            top_to_grad = res_ga + res_g   # Points to last point of    --\ 

            # The trapezoid gradient is short and we add
            #         ________
            #        /
            #       /  
            #       _
            #      / \
            # Offset is res_ga
            #
            # The trapezoid is longer
            #
            #         ________
            #        /
            #       /  
            #       _
            #        \
            #         \
            offset_trapezoid = max(zero_to_grad, top_to_grad) + res_ga
            full_res = offset_trapezoid
            print(f'{full_res} based on {zero_to_grad=} {top_to_grad=} {res_ga=} {res_g=}')

            # Add the two gradients
            g_combined = np.zeros(full_res)
            if (-offset_trapezoid+g_prephase.size) == 0:
                g_combined[-offset_trapezoid:] = g_prephase
            else:
                g_combined[-offset_trapezoid:(-offset_trapezoid+g_prephase.size)] = g_prephase
            
            g_combined[-gramp_up.shape[0]:] += gramp_up
            
            g_pre.append(g_combined)
        else:
            print('Prephaser is not compatible with ramp up, using seperate trapezoid')
            
            # Calculate the prephaser and append it
            g_prephase, res_ga, res_g =  make_trapezoid(gmax3, smax3, area_prephase, T)
            
            g_pre.append( np.concatenate( (g_prephase, gramp_up)))

        print(f'Target prephase area = {pre_area[i]}')
        print(f'Actual area {np.sum(g_pre[-1])*T}')

        # Calculate the rephaser
        area_rephase = -np.sum(np.concatenate((g_pre[-1],gread,gramp_down)))*T

        if np.sign(area_rephase) == np.sign(area_ramp_down):
            
            # Calculate rephaser
            g_rephase, res_ga, res_g = make_trapezoid(gmax3, smax3, area_rephase, T)

            zero_to_grad = gramp_down.size      # Points to zero from start. \
            top_to_grad = res_ga + res_g        # Points to last point of    --\ 

            offset_trapezoid = max(zero_to_grad, top_to_grad) + res_ga
            full_res = offset_trapezoid

            g_combined = np.zeros( full_res) 
            g_combined[-g_rephase.size:] = g_rephase
            g_combined[0:gramp_down.shape[0]] += gramp_down
            g_post.append(g_combined)
        else:
            g_rephase, res_ga, res_g = make_trapezoid(gmax3, smax3, area_rephase, T)
            g_post.append( np.concatenate( (gramp_down, g_rephase)))
    

    max_length_pre = 0
    for arr in g_pre:
        if len(arr) > max_length_pre:
            max_length_pre = len(arr)

    max_length_post = 0
    for arr in g_post:
        if len(arr) > max_length_post:
            max_length_post = len(arr)
  

    g_rephased = []
    

    # Build the cone
    for gpre, gread, gpost in zip(g_pre, g_read, g_post):

        # Pad the prephasing gradient        
        gpre_padded = np.zeros(max_length_pre)
        gpre_padded[-len(gpre):] = gpre

        # Pad the rephasing gradient
        gpost_padded = np.zeros(max_length_post)
        gpost_padded[:len(gpost)] = gpost

        # Pad the readout gradient
        gtotal = np.concatenate((gpre_padded, gread, gpost_padded))

        g_rephased.append(gtotal)

    # import matplotlib.pyplot as plt
    # plt.figure()

    # t1 = np.arange(g_rephased[0].size)*T
    # #plt.plot(t1,integrate.cumulative_trapezoid(g_rephased[0], np.arange(g_rephased[0].size)*T,  initial=0, axis=0) * gamma)
    # #plt.plot(t1,integrate.cumulative_trapezoid(g_rephased[1], np.arange(g_rephased[0].size)*T,  initial=0, axis=0) * gamma)
    # #plt.plot(t1,integrate.cumulative_trapezoid(g_rephased[2], np.arange(g_rephased[0].size)*T,  initial=0, axis=0) * gamma)
    
    # plt.plot(t1, np.cumsum(g_rephased[0]) * gamma * T, label='Total Gradient')
    # plt.plot(t1, np.cumsum(g_rephased[1]) * gamma * T, label='Total Gradient')
    # plt.plot(t1, np.cumsum(g_rephased[2]) * gamma * T, label='Total Gradient')


    # t2 = np.arange(kk[:,0].size)*T + max_length_pre*T
    # plt.plot(t2,kk[:,0] + ktotal[0], label='kx')
    # plt.plot(t2,kk[:,1] + ktotal[1], label='ky')
    # plt.plot(t2,kk[:,2] + ktotal[2], label='kz')

    # t3 = np.arange(kA[:,0].size)*T + max_length_pre*T
    # plt.plot(t2,kA[:,0] , label='kx')
    # plt.plot(t2,kA[:,1] , label='ky')
    # plt.plot(t2,kA[:,2] , label='kz')

    # plt.show()

    return g_read, g_rephased, max_length_pre, max_length_post

        
def make_trapezoid( gmax, smax, target_area, T, verbose=False):
    '''
    Function to make a trapezoid gradient

    Inputs:
        gmax = max gradient amplitude [T/m]
        smax = max slew rate        [T/m/s]
        kmax = max k-space amplitude    [m^-1]
        target_area = target area   [T/m*s]
        T = update time [s]

    Outputs:
        g = required gradients
    '''

    if verbose:
        print('Trapezoid Inputs:')
        print('  Gmax =', gmax)
        print('  Smax =', smax)
        print('  Target Area =', target_area)  
        print('  T =', T)

    if target_area == 0:
        print('  Target area is zero, returning zero gradient')
        return np.zeros((1,))

    # Calculate the area for a ramp to max gradient
    area_ramp = 0.5 * ( gmax / smax ) * ( gmax )
    if verbose:
        print('  Area Ramp =', area_ramp)

    if abs(target_area) < (2 * area_ramp):
        
        if verbose:
            print('  Target area is less than area ramp, using triangle pulse')
        
        # This will be a triangle pulse
        pw_g = T 
        pw_ga = np.sqrt(abs(target_area) / smax)

        res_g = 1
        res_ga = int(np.ceil(pw_ga / T))

        pw_g = res_g * T
        pw_ga = res_ga * T

        a_g = target_area / ( pw_g + pw_ga)
    else:
        
        if verbose:
            print('  Target area is greater than area ramp, using trapezoid pulse')
        
        # Top of trapezoid
        flat_area = abs(target_area) - 2.0 * area_ramp
        if verbose:
            print('  Flat Area =', flat_area)
        pw_g = flat_area / gmax
        res_g = int(np.ceil(pw_g / T))
        if verbose:
            print('  Resolution G =', res_g)
        pw_g = res_g * T


        # Ramp up
        pw_ga = gmax / smax
        res_ga = int(np.ceil(pw_ga / T))
        pw_ga = res_ga * T

        a_g = gmax

    g = a_g * np.concatenate((np.linspace(0, 1, res_ga),np.ones((res_g)), np.linspace(1, 0, res_ga)))
    g_scale = target_area / np.trapz(g, dx=T)
    g *= g_scale

    if verbose:
        print('  G_scale =', g_scale)
        print('  Pulse Width =', pw_g)
        print('  Pw_ga =', pw_ga)
        print('  Gmax =', np.max(np.abs(g)))
        print('  Area =', np.trapz(g, dx=T))


    return g, res_ga, res_g


def calc_kspace(g, T, fov, gamma=42.58e6):
    k = []
    tt = []
    for d in range(len(g)):

        #k.append(integrate.cumulative_trapezoid(g[d], T*np.arange(g[d].size), initial=0, axis=0) * gamma * fov)
        k.append(np.cumsum(g[d] * T) * gamma * fov)

        #k.append(fov* gamma * np.cumsum(g[d] * T))
        tt.append(np.arange(0, len(g[d])) * T)  

    return k

def plot_gradients( g, T, fov, gamma=42.58e6):

    k = []
    tt = []
    s = []
    for d in range(len(g)):
        #k.append(integrate.cumulative_trapezoid(g[d], T*np.arange(g[d].size), initial=0, axis=0) * gamma)
        k.append( gamma * np.cumsum(g[d] * T))
        tt.append(np.arange(0, len(g[d])) * T)
        s.append(np.diff(g[d], prepend=0) / T)

    plt.figure()
    for d in range(len(g)):
        plt.plot(tt[d], g[d], label=f'Gradient {d+1}')
    plt.plot(tt[0], np.sqrt(np.sum(np.array(g)**2, axis=0)), label='Total Gradient', color='black', linestyle='--')
    plt.xlabel('Time (s)')
    plt.ylabel('Gradient (T/m)')
    plt.savefig("gradient_vs_time.png")
    plt.close()

    plt.figure()
    for d in range(len(g)):
        plt.plot(tt[d], s[d], label=f'Slew {d+1}')
    plt.plot(tt[0], np.sqrt(np.sum(np.array(s)**2, axis=0)), label='Total Gradient', color='black', linestyle='--')
    plt.xlabel('Time (s)')
    plt.ylabel('Slew (T/m/s)')
    plt.savefig("slew_vs_time.png")
    plt.close()


    plt.figure()
    for d in range(len(k)):
        plt.plot(tt[d], k[d])
        plt.xlabel('Time (s)')
        plt.ylabel('K-Space (m^-1)')
    plt.savefig("kspace_vs_time.png")
    plt.close()

    plt.figure()
    for d in range(len(k)):
        plt.plot(tt[d], fov*k[d])
        plt.xlabel('Time (s)')
        plt.ylabel(f'K-Space ({fov*1e3}mm fov norm)')
    plt.savefig("kspace_fov_vs_time.png")
    plt.close()

def random_rotation_matrix(num_matrices=1):
    """
    Generates an array of random rotation matrices.

    Args:
        num_matrices (int): The number of rotation matrices to generate.

    Returns:
        numpy.ndarray: An array of shape (num_matrices, 3, 3) containing random rotation matrices.
    """

    rotation_matrices = []
    for _ in range(num_matrices):
        # Generate a random skew-symmetric matrix (Lie algebra so(3))
        random_vector = np.random.randn(3)
        skew_symmetric_matrix = np.array([
            [0, -random_vector[2], random_vector[1]],
            [random_vector[2], 0, -random_vector[0]],
            [-random_vector[1], random_vector[0], 0]
        ])

        # Exponentiate the skew-symmetric matrix to get a rotation matrix
        rotation_matrix = expm(skew_symmetric_matrix)
        rotation_matrices.append(rotation_matrix)

    return np.array(rotation_matrices)

def create_random_cone(k, ileaves):

    # Create a set of random matrices
    R = random_rotation_matrix(ileaves)
    
    nk = np.max([len(kk) for kk in k])
    K = np.zeros((1,3,nk))
    K[0,0,:len(k[0])] = k[0]
    K[0,1,:len(k[1])] = k[1]
    K[0,2,:len(k[2])] = k[2]
   
    K_full = np.matmul(R, K)

    return K_full, R, K


def plot_k_cone(k):

    import matplotlib.pyplot as plt
    import numpy as np

    ax = plt.figure().add_subplot(projection='3d')

    for i in range(k.shape[0]):
        ax.plot(k[i,0],k[i,1],k[i,2])
    plt.show()


def pipe_menon_dcf(
    coord,
    img_shape=None,
    max_iter=30,
    n=128,
    beta=8,
    width=4,
):
    r"""Compute Pipe Menon density compensation factor.

    Perform the following iteration:

    .. math::

        w = \frac{w}{|G^H G w|}

    with :math:`G` as the gridding operator.

    Args:
        coord (array): k-space coordinates.
        img_shape (None or list): Image shape.
        max_iter (int): number of iterations.
        n (int): Kaiser-Bessel sampling numbers for gridding operator.
        beta (float): Kaiser-Bessel kernel parameter.
        width (float): Kaiser-Bessel kernel width.


    Returns:
        array: density compensation factor.

    References:
        Pipe, James G., and Padmanabhan Menon.
        Sampling Density Compensation in MRI:
        Rationale and an Iterative Numerical Solution.
        Magnetic Resonance in Medicine 41, no. 1 (1999): 179–86.


    """

    # Initialize to ones
    w = torch.ones(coord.shape[:-1], dtype=torch.complex64, device=coord.device)
    w = torch.reshape(w, (-1,))

    coord = torch.reshape(coord, (-1, coord.shape[-1]))

    oversamp = 1.0
    ndim = coord.shape[-1]
    output = coord.clone()
    for i in range(-ndim, 0):
        scale = math.ceil(oversamp * img_shape[i]) / img_shape[i]
        shift = math.ceil(oversamp * img_shape[i]) // 2
        output[..., i] *= scale
        output[..., i] += shift
    coord = output

    for iter in range(30):
        
        # grid this
        Gw = nufft_extension.ops.nufft_gridding(w, coord, torch.tensor(img_shape), float(width), float(beta))
        GHGw =  nufft_extension.ops.nufft_interpolation(Gw, coord, float(width), float(beta))

        # Update the weight
        #w = (w + torch.finfo(torch.float32).eps) / ( torch.abs(GHGw) + torch.finfo(torch.float32).eps)
        w = w / torch.abs(GHGw)

        resid = torch.abs(GHGw - 1).mean().item()

        print(f'Residual = {resid} Max = {torch.max(w.abs())} Min = {torch.min(w.abs())}')

    w = torch.abs(w)
    w /= torch.min(w)

    return w

def create_phantom( im_shape=(256,256,256)):
        
    image = torch.zeros(im_shape, dtype=torch.complex64, device=device, requires_grad=False)
    [x,y,z] = torch.meshgrid(torch.linspace(-1, 1, im_shape[0]),
                            torch.linspace(-1, 1, im_shape[1]),
                            torch.linspace(-1, 1, im_shape[2]), indexing='ij')
    rad = torch.sqrt(x**2 + y**2 + z**2)

    rbands = 0.05 + 0.9 * ( torch.linspace(1.0, 0.0, 15) ** 0.5 )

    v = 1 
    for r in rbands:
        image[rad < r] = v
        # Set alternating bands
        v = 1 - v

    return image

def get_max_eigen(coords, smaps):
    with torch.no_grad():
        # Update kw using max eig
        x = torch.randn(smaps.shape[1:], dtype=image.dtype, device=device) + \
            1j*torch.randn(smaps.shape[1:], dtype=image.dtype, device=device)

        for iter in range(20):
            kdata = NUFFT.apply(coords, x, smaps)
            kdata *= kw
            y = NUFFTadjoint.apply(coords, kdata, smaps)
        
            max_eig = torch.linalg.norm(y).item()
            x = y / max_eig

            print(f'Iter {iter}, Max eig {max_eig}')
        scale = 1./max_eig

    return scale

def RUP_GRD( T_sample):
    return 4e-6 * round(T_sample/4e-6)

def RUP_RF ( T_sample):
    return 1e-6 * round(T_sample/1e-6)

# %% 
if __name__ == "__main__":
    
    opxres = 256    # 256 pixels
    fov = 256e-3    # 256 mm
    # maxbw = 250e3   # 250 kHz
    # maxbw = 125e3   # 125 kHz
            
    # MAGNUS
    #Derating max gradient to 14.5 G/cm will allow full slew rate
    maxbw = 250e3   # 250 kHz
    gmax = 145e-3   # 145 mT/m (14.5 G/cm)  
    smax = 600      # 600 T/m/s        

    # # PREMIER
    #maxbw = 125e3   # 125 kHz
    #gmax = 40e-3    # 40 mT/m
    #smax = 120      # 120 T/m/s

    readout_time = RUP_GRD(3.0e-3) # match MPRAGE
    cone_angle = 30 # degrees
    T = 4e-6    # 4us
    T_sample = 1.0 / (2.0* maxbw)   
    T_sample = RUP_RF(T_sample)
    frac = 1.0 #0.5
    ileaves = 5000
    max_iter = 20000

    # Create a base cone to be rotate
    g_cone, g_rephased, nstart, nstop = make_base_cone_flex(opxres,fov,maxbw,gmax,smax,readout_time,cone_angle,T,frac)
    plot_gradients(g_rephased, T, fov)

    # Convert to k-space
    k_full = calc_kspace(g_rephased, T, fov)
    k_full = np.array(k_full)

    # Crop
    k_cone = k_full[:,nstart:-nstop]
    print(f'K_cone at {k_cone[:,nstart-1]}')

    # Interpolate k-space to sampling rate
    k_cone_sample = []
    t_grad = T * np.arange(k_cone.shape[1])
    print(f'Scale {k_cone.shape[1]} samples to {k_cone.shape[1]*T/T_sample} samples')
    t_sample = T_sample * np.arange(k_cone.shape[1]*T/T_sample)
    f_interpX = interp1d(t_grad, k_cone[0], kind='linear', fill_value="extrapolate")
    f_interpY = interp1d(t_grad, k_cone[1], kind='linear', fill_value="extrapolate")
    f_interpZ = interp1d(t_grad, k_cone[2], kind='linear', fill_value="extrapolate")
    k_cone_sample.append(f_interpX(t_sample))
    k_cone_sample.append(f_interpY(t_sample))
    k_cone_sample.append(f_interpZ(t_sample))
    
    plt.figure()
    plt.plot(t_sample, k_cone_sample[0], label='kx')
    plt.plot(t_sample, k_cone_sample[1], label='ky')
    plt.plot(t_sample, k_cone_sample[2], label='kz')
    plt.xlabel('Time (s)')
    plt.ylabel('K-Space (m^-1)')
    plt.legend()
    plt.savefig("kspace_cone_sample_vs_time.png")
    plt.close()

    plt.figure()
    plt.plot(k_cone_sample[0], k_cone_sample[1], label='kxy')
    plt.plot(k_cone_sample[0], k_cone_sample[2], label='kxz')
    plt.plot(k_cone_sample[1], k_cone_sample[2], label='kyz')
    plt.xlabel('Kx (m^-1)')
    plt.ylabel('Ky (m^-1)')
    plt.legend()
    plt.savefig("kspace_cone_sample_space.png")
    plt.close()

    device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
    
    # Initialize the optimizer with random rotations
    cone_optimizer = radial_cones_optimizer(k_cone_sample, ileaves, device=device)
    cone_optimizer = cone_optimizer.to(device)

    # Update kw
    k_full, kw = cone_optimizer()
    k_full = torch.reshape(k_full, (-1,3))

    print(f'k_full shape {k_full.shape} grad {k_full.requires_grad} {k_full.device} {k_full.dtype}')
    print(f'kfull_max {torch.max(k_full)} min {torch.min(k_full)}')

    # Create an optimizer
    optimizer = torch.optim.Adam([{"params": cone_optimizer.qrot, "lr": 1e-3},
                                 {"params":  cone_optimizer.kw, "lr": 0.1}],
                                   lr=1e-3) 
    #optimizer = torch.optim.AdamW([cone_optimizer.qrot,], lr=1e-3) 
    #optimizer = torch.optim.AdamW([cone_optimizer.kw,], lr=1e-1) 
    
    # Get a phantom for optimization
    image = create_phantom( im_shape=(256,256,256))


    import matplotlib.pyplot as plt
    plt.figure()
    plt.imshow(image[:,:,128].detach().abs().cpu().numpy(), cmap='gray')
    plt.savefig("gt_image.png")
    plt.close()
    
    nl = 1e-7
    smaps = torch.ones((1,256,256,256), dtype=torch.complex64, device=device, requires_grad=False)

    # Grab k-space and plot
    cone_optimizer.to(device)
    k_full, kw = cone_optimizer()
    k_full = torch.reshape(k_full, (-1,3))

    scale = get_max_eigen(k_full, smaps)

    # Simple NUFFT recon to get an initial image
    k_full, kw = cone_optimizer()
    k_full = torch.reshape(k_full, (-1,3))
    kdata = NUFFT.apply(k_full, image, smaps)
    kdata *= kw*scale
    image_est = NUFFTadjoint.apply(k_full, kdata, smaps)

    fig, ax = plt.subplots(frameon=False)
    ax.axis('off')
    im = torch.cat([torch.abs(image_est[:,:,128]).detach().cpu(), 
                    torch.abs(image_est[:,128]).detach().cpu(), 
                    torch.abs(image_est[128]).detach().cpu()], dim=1)
    ax.imshow(im.numpy(), cmap='gray')
    plt.savefig("image_pre.png", bbox_inches='tight', pad_inches=0)
    plt.close()     

    image = image.to(device)
    losses = []
    for iter in range(max_iter):
        optimizer.zero_grad()

        # Grab k-space and plot
        k_full, kw = cone_optimizer()
        k_full = torch.reshape(k_full, (-1,3))
        
        # Simulate data
        kdata = NUFFT.apply(k_full, image, smaps)
        
        # Add noise
        nl_scaled = nl * torch.max(torch.abs(kdata))
        kdata = kdata + nl_scaled*torch.randn(kdata.shape, dtype=torch.complex64, device=device) + nl_scaled*1j*torch.randn(kdata.shape, dtype=torch.complex64, device=device)
        
        # Scale based on max eigen and DCF
        kdata *= kw*scale

        if iter==0:
            print(f'k_full shape {k_full.shape} grad {k_full.requires_grad} {k_full.device} {k_full.dtype}')
            print(f'kw shape {kw.shape} grad {kw.requires_grad} {kw.device} {kw.dtype}')
            print(f'smaps shape {smaps.shape} grad {smaps.requires_grad} {smaps.device} {smaps.dtype}')

        # Image reconstruction
        image_est = NUFFTadjoint.apply(k_full, kdata, smaps)
        
        # Get L2 scale
        image_scale = torch.sum( image_est * image.conj() ) / torch.sum( image_est * image_est.conj() )
        loss = torch.mean(torch.abs(image - image_scale * image_est)**2)/torch.mean(torch.abs(image)**2)
        
        if iter == 0:
            loss0 = loss.item()

        loss.backward()
        optimizer.step()

        if iter % 100 == 0:
            print(f'Iter {iter}, Loss {loss.item()/loss0}, Abs Loss = {loss.item()}')
        losses.append(loss.item())

    print(f'image shape {image.shape}')
    print(f'image_est shape {image_est.shape}')

    fig, ax = plt.subplots(frameon=False)
    ax.axis('off')
    im = torch.cat([torch.abs(image_est[:,:,128]).detach().cpu(), 
                    torch.abs(image_est[:,128]).detach().cpu(), 
                    torch.abs(image_est[128]).detach().cpu()], dim=1)
    ax.imshow(im.numpy(), cmap='gray')
    plt.savefig("image_post.png", bbox_inches='tight', pad_inches=0)
    plt.close()        

    plt.figure()
    plt.semilogy(losses)
    plt.savefig("loss.png")
    plt.close()

    def to_us(tin):
        '''
        Convert time in seconds to microseconds
        '''
        return round(tin * 1e6)
    
    # 
    #  Export 
    #
    data = {
        'PW': to_us(T*g_rephased[0].size),
        'RES': g_rephased[0].size,
        'NSHOTS': int(ileaves),
        'XRES': int(opxres),
        'FOV': float(fov),
        'SLEW': float(smax),
        'AMPX': float(np.max(np.abs(g_rephased[0]))),
        'AMPY': float(np.max(np.abs(g_rephased[1]))),
        'AMPZ': float(np.max(np.abs(g_rephased[2]))),
        'BW': maxbw,
        'M0_X': 0.0,
        'M0_Y': 0.0,
        'M0_Z': 0.0,
        'M1_X': 0.0,
        'M1_Y': 0.0,
        'M1_Z': 0.0,
        'REWINDX': 0.0,
        'REWINDY': 0.0,
        'REWINDZ': 0.0,
        'ISO_DELAY': 0.0,
        'CONE_ANGLE': cone_angle,
        'READOUT_TIME': to_us(readout_time),
        'T_SAMPLE': to_us(T_sample),
        'T_UPDATE': to_us(T),
        'T_PRE': to_us(nstart * T),
        'T_POST': to_us(nstop * T),
        'ECHO_FRACTION': frac,
        'PULSE_X': g_rephased[0].tolist(),
        'PULSE_Y': g_rephased[1].tolist(),
        'PULSE_Z': g_rephased[2].tolist(),
        'ROTATION': cone_optimizer.get_rotation_matrix().detach().cpu().numpy().tolist(),
    }
    
    import yaml
    with open('radial_cones.yaml', 'w') as file:
        yaml.dump(data, file, default_flow_style=False)

    # Save the full cone
    data['KW'] = cone_optimizer.get_kw().detach().cpu().numpy().tolist()
    with open('radial_cones.full.yaml', 'w') as file:
        yaml.dump(data, file, default_flow_style=False)

    #
    # Fancy 3D plot
    #
    plot_3d = False
    if plot_3d:
        import plotly.graph_objects as go
        from plotly.express.colors import sample_colorscale

        # Create the figure
        fig = go.Figure()

        print(f'{k_full.shape}')
        k_full = k_full.detach().cpu().numpy()
        k_full = np.reshape(k_full, (ileaves, -1, 3))

        num_lines = k_full.shape[0]
        colors = sample_colorscale('viridis', [n / (num_lines - 1) for n in range(num_lines)]) if num_lines >1 else px.colors.sample_colorscale('viridis', [0])

        # Add each line to the plot
        for i in range(k_full.shape[0]):
            fig.add_trace(go.Scatter3d(
                x=k_full[i,:,0],
                y=k_full[i,:,1],
                z=k_full[i,:,2],
                mode='lines',  # Important: Use 'lines' to connect the points
                line=dict(
                    color=colors[i],  # Use the color from the list
                    width=5       # Adjust line width
                )
            ))

        # Customize the plot (optional)
        fig.update_layout(
            template="plotly_white",
            scene=dict(
                xaxis_title="X-axis",
                yaxis_title="Y-axis",
                zaxis_title="Z-axis",
            ),
            showlegend=False,
            margin=dict(l=0, r=0, b=0, t=50)  # Adjust margins
        )

        # Show the plot
        fig.show()
