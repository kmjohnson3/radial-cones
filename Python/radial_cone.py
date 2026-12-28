# %%
import numpy as np
from scipy.interpolate import interp1d
from min_time_gradient import *    
import matplotlib.pyplot as plt
import torch
import math
import os
import numpy as np
from scipy.linalg import expm
import yaml
import time
from scipy.ndimage import gaussian_filter1d
import h5py

# Custom NUFFT ops
import yanufft 

import loss_utils


_AXIS_COLORS = ("#0072B2", "#D55E00", "#009E73")
_AXIS_LABELS = ("X", "Y", "Z")


def _plot_axes(title, xlabel, ylabel):
    fig, ax = plt.subplots(figsize=(8, 4.8), layout="constrained")
    fig.set_facecolor("white")
    ax.set_title(title, loc="left", fontsize=13, fontweight="semibold", pad=12)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color("#AAB4BF")
    ax.spines["bottom"].set_color("#AAB4BF")
    ax.tick_params(colors="#45515F", direction="out")
    ax.set_axisbelow(True)
    ax.grid(True, color="#DCE2E8", linewidth=0.7, alpha=0.8)
    return fig, ax


def _save_figure(fig, filename):
    fig.savefig(filename, dpi=180, facecolor="white")
    plt.close(fig)


def _plot_components(time, components, title, ylabel, filename, magnitude=None):
    fig, ax = _plot_axes(title, "Time (ms)", ylabel)
    for i, component in enumerate(components):
        ax.plot(np.asarray(time[i]) * 1e3, component, color=_AXIS_COLORS[i],
                label=_AXIS_LABELS[i], linewidth=1.5)
    if magnitude is not None:
        ax.plot(np.asarray(time[0]) * 1e3, magnitude, color="#344054",
                label="Magnitude", linewidth=1.5, linestyle="--")
    ax.legend(frameon=False, ncol=4, loc="best")
    _save_figure(fig, filename)


def _plot_image_slices(image, title, filename):
    image = image.detach()
    slices = tuple(image_slice.abs().cpu().numpy() for image_slice in (
        image[:, :, image.shape[2] // 2],
        image[:, image.shape[1] // 2, :],
        image[image.shape[0] // 2, :, :],
    ))
    vmax = max(np.max(image_slice) for image_slice in slices)
    fig, axes = plt.subplots(1, 3, figsize=(10, 3.8), layout="constrained")
    fig.set_facecolor("white")
    fig.suptitle(title, fontsize=14, fontweight="semibold")
    for ax, image_slice, label in zip(axes, slices, ("Axis 2", "Axis 1", "Axis 0")):
        ax.imshow(image_slice, cmap="gray", vmin=0, vmax=vmax)
        ax.set_title(f"{label} midpoint", fontsize=10, color="#45515F")
        ax.set_axis_off()
    _save_figure(fig, filename)


def _plot_cg_loss(ax, cg_curve):
    '''Plot the CG reconstruction loss, given as a list of (iteration, loss)'''
    iterations, values = zip(*cg_curve)
    ax.semilogy(iterations, values, color=_AXIS_COLORS[1], linewidth=1.5, marker="o", markersize=3)


def _plot_loss_curve(loss_curve, title, filename, cg_curve=None):
    panels = 3 if cg_curve else 2
    fig, axes = plt.subplots(1, panels, figsize=(5 * panels, 3.8), layout="constrained")
    axes[0].semilogy(loss_curve, color="#344054", linewidth=1.5)
    axes[0].set_title(title, fontsize=13, fontweight="semibold", pad=12)
    axes[1].semilogy(loss_curve[-100:], color="#344054", linewidth=1.5)
    axes[1].set_title("Last 100 iterations", fontsize=13, fontweight="semibold", pad=12)
    if cg_curve:
        _plot_cg_loss(axes[2], cg_curve)
        axes[2].set_title("CG recon loss (not optimized)", fontsize=13, fontweight="semibold", pad=12)
    _save_figure(fig, filename) 

class _NUFFTAdjoint(yanufft.ops.NUFFTadjoint):
    @staticmethod
    def backward(ctx, *grad_outputs):
        # YANUFFT's adjoint omits the gradient slot for its image-shape argument.
        grad_coord, grad_kdata = yanufft.ops.NUFFTadjoint.backward(ctx, *grad_outputs)
        return grad_coord, grad_kdata, None


def _sense_forward(coord, image, smaps):
    return yanufft.ops.NUFFT.apply(coord, smaps * image)


def _sense_adjoint(coord, kdata, smaps):
    coil_images = _NUFFTAdjoint.apply(coord, kdata, smaps.shape[1:])
    return torch.sum(coil_images * smaps.conj(), dim=0)


def radial_weights(coord):
    '''
    Inverse of the average sampling density at each |k|. This depends only on the cone shape,
    not on the rotations, and is not learned.
    '''
    kr = torch.linalg.vector_norm(coord, dim=-1)
    kmax = kr.max()
    nbins = max(int(kmax), 2)
    edges = torch.linspace(0, 1, nbins + 1, device=coord.device) * kmax
    volume = 4.0 / 3.0 * math.pi * (edges[1:]**3 - edges[:-1]**3)
    density = torch.histc(kr, nbins, 0, kmax.item()).clamp(min=1) / volume

    # Linear interpolation between shell centers
    pos = (kr / kmax * nbins - 0.5).clamp(0, nbins - 1.001)
    i = pos.long()
    return 1.0 / torch.lerp(density[i], density[i + 1], pos - i)


@torch.no_grad()
def cg_recon(coord, image, smaps, nl=0.0, lam=1e-2, num_iter=20):
    '''
    Simulate data from image and reconstruct it with conjugate gradient, solving

        (A^H D A + lam I) x = A^H D y

    D is radial_weights: without it the dense center of k-space makes CG converge very slowly.
    The optimized weights (kw) are not used. For monitoring only, no gradients.
    '''
    coord = coord.detach()
    weights = radial_weights(coord)
    kdata = _sense_forward(coord, image, smaps)
    kdata = kdata + nl * torch.max(torch.abs(kdata)) * torch.randn_like(kdata)

    residual = _sense_adjoint(coord, weights * kdata, smaps)
    x = torch.zeros_like(residual)
    direction = residual.clone()
    rr = torch.sum(residual.abs()**2)
    for _ in range(num_iter):
        Ap = _sense_adjoint(coord, weights * _sense_forward(coord, direction, smaps), smaps)
        Ap += lam * direction
        alpha = rr / torch.sum((direction.conj() * Ap).real)
        x += alpha * direction
        residual -= alpha * Ap
        rr_new = torch.sum(residual.abs()**2)
        direction = residual + (rr_new / rr) * direction
        rr = rr_new
    return x


def _log_cg_image(coord, image, reference, smaps, nl, title, filename, loss_fn=None):
    '''Save a single-coil CG reconstruction, print its error and return its loss'''
    # Keep the random numbers used by the optimization unchanged
    devices = [coord.device] if coord.is_cuda else []
    with torch.random.fork_rng(devices=devices):
        image_cg = cg_recon(coord, image, smaps, nl=nl)
    error = (torch.linalg.vector_norm(image_cg - reference) / torch.linalg.vector_norm(reference)).item()
    with torch.no_grad():
        loss = loss_fn(image_cg, reference).item() if loss_fn is not None else error**2
    print(f'{title}: NRMSE = {error:.4f}, Loss = {loss:.4f}')
    _plot_image_slices(image_cg, f"{title} (NRMSE {error:.3f})", filename)
    return loss


class DensityLoss(torch.nn.Module):
    '''
    Coil-independent sampling loss: how unevenly samples cover each k-space shell.

    With smooth coils each sample also informs its k-space neighborhood, so the expected
    A^H A is diagonal in k-space with values rho(k) = sampling density blurred by a small
    kernel. The loss is

        sum_k 1/(rho(k) + lam) / sum_k 1/(rho_shell(|k|) + lam) - 1

    averaged over kernel widths. It is 0 when every shell is evenly covered. rho_shell is
    the shell average, which rotating the cones cannot change, so the unavoidable overlap
    at the center of k-space is not penalized. It does not use kw, a phantom or coil maps.

    Initialization:
        coord: (N,3) k-space points in FOV units (any rotation of the cones)
        res: image matrix size covering the FOV
        widths: kernel FWHMs in k-space samples (1/FOV)
        lam: regularization relative to the density at the edge of k-space
        oversamp: k-space grid points per sample (more than 1 is needed for narrow kernels)
    '''

    def __init__(self, coord, res, widths=(1.5, 2.5, 4.0), lam=0.1, oversamp=1.5):
        super().__init__()
        self.oversamp = oversamp
        self.shape = (int(res * oversamp),) * 3
        coord = coord.detach()

        x = torch.arange(self.shape[0], device=coord.device, dtype=torch.float32) - self.shape[0] // 2
        r2 = x[:, None, None]**2 + x[None, :, None]**2 + x[None, None, :]**2
        radius = torch.sqrt(r2) / oversamp   # |k| in FOV units
        kmax = torch.linalg.vector_norm(coord, dim=-1).max()
        mask = radius < 0.95 * kmax          # skip the blurred edge of the sphere
        shell = torch.round(radius[mask] * oversamp).long()
        edge = radius[mask] > 0.8 * kmax
        self.register_buffer('mask', mask)

        # Image-domain windows equivalent to blurring k-space with a Gaussian
        self.register_buffer('r2', r2 / self.shape[0]**2)
        self.sigmas = [w * oversamp / math.sqrt(8 * math.log(2)) for w in widths]

        # Reference: average density of each shell (fixed by the cone design)
        self.offsets, self.ideals = [], []
        with torch.no_grad():
            counts = torch.bincount(shell).clamp(min=1)
            for rho in self.density(coord):
                rho_shell = (torch.bincount(shell, weights=rho) / counts)[shell]
                offset = lam * rho_shell[edge].mean()
                self.offsets.append(offset.item())
                self.ideals.append(torch.mean(1.0 / (rho_shell + offset)).item())

    def density(self, coord):
        '''Yield the blurred sampling density inside the k-space sphere for each width'''
        ones = torch.ones((1, coord.shape[0]), dtype=torch.complex64, device=coord.device)
        psf = _NUFFTAdjoint.apply(coord * self.oversamp, ones, self.shape)[0]
        for sigma in self.sigmas:
            window = torch.exp(-2 * math.pi**2 * sigma**2 * self.r2)
            rho = torch.fft.fftshift(torch.fft.fftn(torch.fft.ifftshift(psf * window))).real
            yield rho[self.mask].clamp(min=0)

    def forward(self, coord):
        loss = 0
        for rho, offset, ideal in zip(self.density(coord), self.offsets, self.ideals):
            loss = loss + torch.mean(1.0 / (rho + offset)) / ideal - 1.0
        return loss / len(self.sigmas)


class radial_cones_optimizer(torch.nn.Module):
    '''
    Module to optimize rotations matrix for radial cones

    Initialization:
        kcone: (N,3)array of k-space points of cone
        R: (N,3,3) array of rotation matrices to initialize the transform
        Device: device to run the optimization on (default: None)
        
    Output:
        K: full
 
    '''

    def __init__(self, kcone, gcone, ileaves, device=None, log_dir='logs'):
        super(radial_cones_optimizer, self).__init__()
        
        # fixed cone
        self.kcone = torch.nn.Parameter(
            torch.tensor(kcone, dtype=torch.float32, device=device), 
            requires_grad=False)

        # Compute the magnutude of the gradients
        gmag = np.sqrt(np.sum(gcone**2, axis=0))

        # quaternions rotation matrices  
        qrot = torch.randn((ileaves,4), dtype=torch.float32, device=device)
        qrot = self.norm_qrot(qrot)

        self.qrot = torch.nn.Parameter(qrot, requires_grad=True) 

        # Calculate kw
        qrot_norm = self.norm_qrot(self.qrot)
        R = self.qrot_to_matrix(qrot_norm)
        k_full = torch.matmul(R, self.kcone)
        k_full = k_full.permute(0,2,1)

        # Calc Kw
        with torch.no_grad():
            kw = pipe_menon_dcf( k_full, (512,512,512), log_dir=log_dir)
   
        self.kw_base = torch.nn.Parameter(
            torch.tensor( kw, dtype=torch.float32),
            requires_grad=False)

        self.kw_mod = torch.nn.Parameter(
            torch.ones_like(self.kw_base, dtype=torch.float32),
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
        return torch.abs(self.kw_mod * self.kw_base)

    def forward(self):
        qrot_norm = self.norm_qrot(self.qrot)
        R = self.qrot_to_matrix(qrot_norm)
        k_full = torch.matmul(R, self.kcone)
        k_full = k_full.permute(0,2,1)

        kw = torch.abs(self.get_kw())

        return k_full, kw

def build_cone( t: np.ndarray, kmax: float, cone_angle: float, cone_power: float, phase_fact: float, swap_xy: bool=False):
    '''
    Function to build a cone in k-space

    Inputs:
        t = dimensionless time vector (0 to 1, N points)
        kmax = max k-space radius 
        cone_angle = angle of the cone in degrees
        cone_power = power of the cone
        phase_fact = factor to scale the phase
        swap_xy = if True, swap x and y coordinates around t=0

    Outputs:
        kCone = (N,3) array of k-space points in the cone       
    '''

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





def compute_cone_rephaser( kOut: np.ndarray, kIn: np.ndarray, echo_frac: float):
    '''
    Function to compute the rephaser for a cone trajectory. Corrects for the offet
    in the k-space trajectory due to min time gradient and calculating prephasers.

    Inputs:
        kOut = (N,3) array of output k-space points from min time gradient
        kIn = (N,3) array of input k-space points 
        echo_frac = fraction of k-space to collect (0.5 to 1.0)
    
    Outputs:
        k_offset = (3,) array of k-space offset to match the rephaser
        idx_echo = index of the echo in the input k-space trajectory
    '''

    # Need to design prewinder match the k-space trajectory to ideal
    if echo_frac > 0.5:
        
        # shift assuming input k start
        kOut_Aprox = kOut + kIn[0,:]

        # Interpolate array 
        tt = np.arange(kOut_Aprox[:,0].size)
        # ignore arg-type error for string fill_value
        f_interpX = interp1d(tt, kOut_Aprox[:, 0], kind='linear', fill_value='extrapolate') # type: ignore[arg-type]
        f_interpY = interp1d(tt, kOut_Aprox[:, 1], kind='linear', fill_value='extrapolate') # type: ignore[arg-type]
        f_interpZ = interp1d(tt, kOut_Aprox[:, 2], kind='linear', fill_value='extrapolate') # type: ignore[arg-type]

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
        
        # Calc the time in the input k-space trajectory
        idx_echo = round(min_index * len(tt) / len(ttt))
    else:
        k_offset = [0.0, 0.0, 0.0]
        min_index = 0
        idx_echo = 0

    return np.array(k_offset), idx_echo


def arc_and_cost( kA : np.ndarray, kmax: float):
    '''
    Function to compute the arc length and cost for a k-space trajectory.

    Inputs:
        kA = (N,3) array of k-space points
        kmax = max k-space radius

    Outputs:
        total_length = total arc length of the k-space trajectory
        cost = cost of the k-space trajectory based on arc length vs radius squared
    '''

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



def make_base_cone_flex(opxres,fov,maxbw,gmax,smax,readout_time,cone_angle,T,frac, add_rephasing=False):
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

    # 
    # p is the power that contols coverage on the cone 
    #  
    p = np.arange(0.1, 5.001, 0.1)
    
    # t is a dimensionless time vector
    t = np.linspace(1 - 2 * frac, 1, 5000)

    cost = np.zeros(len(p))
    for p_idx in range(len(p)):
        
        fact = 0.0
        
        # Refine with sequential step sizes
        for step in [5, 1.0, 0.5, 0.1, 0.05, 0.01, 0.005]:
            rtime = 0

            # Loop until the readout duration is met.
            while rtime < readout_time:
                
                fact += step

                if cone_angle == 0:
                    kIn = np.zeros((len(t), 3))
                    kIn[:,2] = t * kmax
                    gmax_iter = gmax_bw * (1 - fact/100)
                else:
                    kIn = build_cone(t, kmax, cone_angle, p[p_idx], fact)
                    gmax_iter = gmax_bw

                if frac > 0.5:
                    # Gradients start on
                    (gg, kk, ss, tt) = min_time_gradient(kIn, g0=None, gfin=None, gmax=gmax_iter, smax=smax, dt=16e-6, gamma=gamma, fast_mode=True)
                else:
                    # Gradients start at zero
                    (gg, kk, ss, tt) = min_time_gradient(kIn, g0=0.0, gfin=None, gmax=gmax_iter, smax=smax, dt=16e-6, gamma=gamma, fast_mode=True)

                rtime = np.max(tt)
                # print(f'Readout time = {rtime} ms, target = {readout_time} ms, fact = {fact}')

            fact -= step

        # Calculates the starting point of the cone
        k_offset, echo_index = compute_cone_rephaser( kk, kIn, frac) 
        kA = kk + k_offset

        # Compute the arc length and cost
        arc_length, current_cost = arc_and_cost( kA, kmax)

        # Update the cost vector
        cost[p_idx] = current_cost
        print(f'E = {p[p_idx]:.2f} Length Factor = {arc_length:.3f} Error = {cost[p_idx]:.7f}')

        # Stop if the cost starts to increase
        if p_idx > 1 and (cost[p_idx] > cost[p_idx - 1]):
            break

    # Select the ideal exponent from the cost vector.
    idx = np.argmin(cost[:p_idx])
    p_ideal = p[idx]

    # Refine p_ideal by quadratic fitting.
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
            if cone_angle == 0:
                kIn = np.zeros((len(t), 3))
                kIn[:,2] = t * kmax
                gmax_iter = gmax_bw * (1 - 10*fact/100)
            else:
                kIn = build_cone(t, kmax, cone_angle, p_ideal, fact)   
                gmax_iter = gmax_bw

            if frac > 0.5:
                # Gradients start on
                (gg, kk, ss, tt) = min_time_gradient(kIn, g0=None, gfin=None, gmax=gmax_iter, smax=smax, dt=T, gamma=gamma)
            else:
                # Gradients start at zero
                (gg, kk, ss, tt) = min_time_gradient(kIn, g0=0.0, gfin=None, gmax=gmax_iter, smax=smax, dt=T, gamma=gamma)

            rtime = np.max(tt)
            print(f'Fact = {fact:<.3f} readout time = {1e3*rtime:<.3f} gmax_iter {gmax_iter:<.3f}')
        fact -= step


    if frac > 0.5:
        # Gradients start on
        (gg, kk, ss, tt) = min_time_gradient(kIn, g0=None, gfin=None, gmax=gmax_iter, smax=smax, dt=T, gamma=gamma)
    else:
        # Gradients start at zero
        (gg, kk, ss, tt) = min_time_gradient(kIn, g0=0.0, gfin=None, gmax=gmax_iter, smax=smax, dt=T, gamma=gamma, debug_plots=False)

    # Calculates the starting point of the cone
    k_offset, echo_index = compute_cone_rephaser( kk, kIn, frac)
    kA = kk + k_offset
    gA = gg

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
    prewind_area = []
    rewind_area = []
    first_moment = []

    # Grab the start and end gradients
    gstart = gA[0,:]
    gend = gA[-1,:]
    
    # Ramp up/down time 
    time_ramp_down3 = RUP_GRD(np.sqrt(np.sum(gend**2)) / smax)
    time_ramp_up3 = RUP_GRD(np.sqrt(np.sum(gstart**2)) / smax)  
    
    print(f'Time to ramp down = {time_ramp_down3} s')
    print(f'Time to ramp up = {time_ramp_up3} s')

    # Ramp each gradient to zero
    for i in range(3):

        # Get the gradient
        gread = gA[:, i]

        # Readout time
        g_read.append(gread)
                
        # Append a ramp up and ramp down to 0
        gramp_up = np.linspace(0, gread[0], 1 + int(np.ceil(time_ramp_up3 / T)))
        gramp_down = np.linspace(gread[-1], 0, 1 + int(np.ceil(time_ramp_down3 / T)))
        
        # Calculate the area of the ramp up/down
        area_ramp_up = np.sum(gramp_up)*T
        area_ramp_down = np.sum(gramp_down)*T
  
        # Add prephaser
        area_prephase = -pre_area[i] - area_ramp_up
               
        if not add_rephasing:
            # Save rewind/prewind area 
            prewind_area.append(area_prephase)
            rewind_area.append(area_prephase + np.sum(np.concatenate((gramp_up, gread, gramp_down))) * T) 

            # Only the ramps to zero 
            g_pre.append(gramp_up)
            g_post.append(gramp_down)

        else:
            # Save rewind/prewind area
            prewind_area.append(0.0)
            rewind_area.append(0.0)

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
   

    # Calculate the max length of the prephasing and rephasing gradients
    max_length_pre = 0
    for arr in g_pre:
        if len(arr) > max_length_pre:
            max_length_pre = len(arr)

    max_length_post = 0
    for arr in g_post:
        if len(arr) > max_length_post:
            max_length_post = len(arr)
  
    # Calculate the number of points to the center
    pts_to_center = echo_index + max_length_pre

    g_rephased = []
    
    # Build the cone
    for gpre, gread, gpost in zip(g_pre, g_read, g_post):

        # Pad the prephasing gradient        
        gpre_padded = np.zeros(max_length_pre)
        gpre_padded[-len(gpre):] = gpre

        # Pad the rephasing gradient
        gpost_padded = np.zeros(max_length_post)
        gpost_padded[:len(gpost)] = gpost

        # Grab a gradient waveform up until the echo
        if frac > 0.5:
            g_echo = np.concatenate((gpre_padded, gread[:echo_index]))
            t1 = np.arange(0, len(g_echo)) * T
            m1_echo = np.sum(g_echo*t1) * T
        else:
            m1_echo = 0.0

        # Pad the readout gradient
        gtotal = np.concatenate((gpre_padded, gread, gpost_padded))

        g_rephased.append(gtotal)
        first_moment.append(m1_echo)

    return g_read, g_rephased, prewind_area, rewind_area, max_length_pre, max_length_post, first_moment, pts_to_center


def make_trapezoid( gmax: float, smax: float, target_area: float, T: float, verbose: bool=False):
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
        res_ga = number of samples in each ramp
        res_g = number of samples in the flat portion
    '''

    if verbose:
        print('Trapezoid Inputs:')
        print('  Gmax =', gmax)
        print('  Smax =', smax)
        print('  Target Area =', target_area)  
        print('  T =', T)

    if target_area == 0:
        print('  Target area is zero, returning zero gradient')
        return np.zeros((1,)), 0, 1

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


def calc_kspace(g: np.ndarray, prewind_area: np.ndarray, T: float, fov: float, gamma: float=42.58e6):
    '''
    Function to calculate k-space from gradients

    Inputs:
        g = gradients (N,3) array
        prewind_area = prewind area (3,) array
        T = update time in seconds
        fov = field of view in meters
        gamma = gyromagnetic ratio in Hz/T (default is 42.58e6 for protons)

    Outputs:
        k = k-space trajectory (N,3) array
    '''

    k = []
    tt = []
    for d in range(len(g)):

        #k.append(integrate.cumulative_trapezoid(g[d], T*np.arange(g[d].size), initial=0, axis=0) * gamma * fov)
        k.append(np.cumsum(g[d] * T) * gamma * fov + prewind_area[d] * gamma * fov)

        #k.append(fov* gamma * np.cumsum(g[d] * T))
        tt.append(np.arange(0, len(g[d])) * T)  

    return k

def plot_gradients( g: np.ndarray, prewind_area: np.ndarray, T: float, fov: float, gamma: float=42.58e6, name = "radial_cones"):
    '''
    Function to plot the gradients, slew rates and k-space trajectory and save to pngs 

    Inputs:
        g = gradients (N,3) array
        prewind_area = prewind area (3,) array
        T = update time in seconds
        fov = field of view in meters
        gamma = gyromagnetic ratio in Hz/T (default is 42.58e6 for protons)

    Outputs:
        None - Saves plots to png files
    '''

    k = []
    tt = []
    s = []
    for d in range(len(g)):
        #k.append(integrate.cumulative_trapezoid(g[d], T*np.arange(g[d].size), initial=0, axis=0) * gamma)
        k.append( gamma * np.cumsum(g[d] * T) + gamma*prewind_area[d])
        tt.append(np.arange(0, len(g[d])) * T)
        s.append(np.diff(g[d], prepend=0) / T)

    _plot_components(tt, g, "Gradient waveform", "Gradient (T/m)",
                     name+"gradient_vs_time.png",
                     magnitude=np.sqrt(np.sum(np.array(g)**2, axis=0)))
    _plot_components(tt, s, "Slew rate", "Slew rate (T/m/s)",
                     name+"slew_vs_time.png",
                     magnitude=np.sqrt(np.sum(np.array(s)**2, axis=0)))
    _plot_components(tt, k, "K-space trajectory", r"K-space (m$^{-1}$)",
                     name+"kspace_vs_time.png")
    _plot_components(tt, [fov * component for component in k],
                     f"FOV-normalized k-space ({fov * 1e3:g} mm FOV)",
                     "K-space (FOV units)", name+"kspace_fov_vs_time.png")


def random_rotation_matrix(num_matrices=1):
    '''
    Generates an array of random rotation matrices.

    Inputs:
        num_matrices (int): The number of rotation matrices to generate.

    Returns:
        numpy.ndarray: An array of shape (num_matrices, 3, 3) containing random rotation matrices.
    '''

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

def fibonacci_sphere(
    n_points: int,
    device: torch.device | str | None = None,
    dtype: torch.dtype = torch.float32,
) -> torch.Tensor:
    """Returns (n_points, 3) deterministically spaced unit vectors on S^2."""
    i = torch.arange(n_points, device=device, dtype=dtype)
    golden_angle = math.pi * (3.0 - math.sqrt(5.0))

    z = 1.0 - (2.0 * i + 1.0) / n_points
    r = torch.sqrt((1.0 - z * z).clamp(min=0.0))
    phi = i * golden_angle

    x = r * torch.cos(phi)
    y = r * torch.sin(phi)
    return torch.stack((x, y, z), dim=-1)


def thomson_sphere(
    n_points: int,
    dim: int = 3,
    steps: int = 500,
    lr: float = 0.05,
    device: torch.device | str | None = None,
    dtype: torch.dtype = torch.float32,
) -> torch.Tensor:
    """Optimizes N points on S^(dim-1) by minimizing pairwise 1/r repulsion."""
    # Good initialization: Fibonacci for 3D, normalized normal vectors otherwise
    if dim == 3:
        init = fibonacci_sphere(n_points, device=device, dtype=dtype)
    else:
        g = torch.Generator(device=device).manual_seed(0)
        init = torch.nn.functional.normalize(torch.randn(n_points, dim, generator=g, device=device, dtype=dtype), dim=-1)

    raw_points = torch.nn.Parameter(init.clone())
    optimizer = torch.optim.Adam([raw_points], lr=lr)
    idx_i, idx_j = torch.triu_indices(n_points, n_points, offset=1, device=device)

    for _ in range(steps):
        optimizer.zero_grad()
        p = torch.nn.functional.normalize(raw_points, dim=-1)
        # Pairwise Euclidean distances (clamped to prevent NaN gradients if points overlap)
        dists = (p[idx_i] - p[idx_j]).pow(2).sum(dim=-1).clamp(min=1e-12).sqrt()
        energy = (1.0 / dists).mean()
        energy.backward()
        optimizer.step()

    with torch.no_grad():
        return torch.nn.functional.normalize(raw_points, dim=-1)

def pipe_menon_dcf(
    coord,
    img_shape=None,
    max_iter=40,
    beta=8,
    width=4,
    fermi_radius=0.9,
    fermi_width=0.05,
    log_dir='logs',
):
    r"""Compute Pipe Menon density compensation factor.

    Perform the following iteration:

    .. math::

        w = \frac{w}{|G^H G w|}

    with :math:`G` as the gridding operator.

    Args:
        coord (array): k-space coordinates, with coordinates in the last dimension.
        img_shape (None or list): Image shape.
        max_iter (int): number of iterations.
        n (int): Kaiser-Bessel sampling numbers for gridding operator.
        beta (float): Kaiser-Bessel kernel parameter.
        width (float): Kaiser-Bessel kernel width.
        log_dir (str): Folder where the weights are saved.


    Returns:
        array: flattened density compensation factor, one weight per coordinate.

    References:
        Pipe, James G., and Padmanabhan Menon.
        Sampling Density Compensation in MRI:
        Rationale and an Iterative Numerical Solution.
        Magnetic Resonance in Medicine 41, no. 1 (1999): 179–86.


    """

    # Initialize to ones
    w = torch.ones(coord.shape[:-1], dtype=torch.complex64, device=coord.device)
    w = torch.reshape(w, (1, -1))
    coord = torch.reshape(coord, (-1, coord.shape[-1]))

    #  create a sphere of points unifrormly distributed in the unit sphere
    kmax = torch.max(torch.norm(coord, dim=-1))
    kr = torch.sqrt(torch.sum(coord**2, dim=-1))
    print('Max k-space radius:', kmax.item())
    fermi_radius = kmax * fermi_radius
    fermi_width = kmax * fermi_width
    fermi = 1.0 / (1.0 + torch.exp((kr - fermi_radius) / fermi_width))
    print('Fermi filter applied with radius', fermi_radius.item(), 'and width', fermi_width.item())

    oversamp = 1.0
    ndim = coord.shape[-1]
    output = coord.clone()
    for i in range(-ndim, 0):
        scale = math.ceil(oversamp * img_shape[i]) / img_shape[i]
        shift = math.ceil(oversamp * img_shape[i]) // 2
        output[..., i] *= scale
        output[..., i] += shift
    coord = output


    for _ in range(max_iter):
        
        # Grid this
        Gw = yanufft.ops.Gridding.apply(w, coord, torch.tensor(img_shape), float(width), float(beta))

        # Compute the adjoint gridding operator
        GHGw =  yanufft.ops.Interpolation.apply(Gw, coord, float(width), float(beta))

        # Update the weight
        #w = (w + torch.finfo(torch.float32).eps) / ( torch.abs(GHGw) + torch.finfo(torch.float32).eps)
        w = fermi * w / torch.abs(GHGw)

        resid = torch.abs(GHGw - 1).mean().item()
        print(f'Residual = {resid} ResMax = {torch.max(w.abs())} Min = {torch.min(w.abs())}')

    w = torch.abs(w).reshape(-1)
    w /= torch.min(w)
    w *= fermi

    # Save the weights to an HDF5 file
    os.makedirs(log_dir, exist_ok=True)
    with h5py.File(os.path.join(log_dir, 'pipe_menon_weights.h5'), 'w') as f:
        f.create_dataset('weights', data=w.cpu().numpy())
        f.create_dataset('coordinates', data=coord.cpu().numpy())
        f.create_dataset('img_shape', data=img_shape)
        f.create_dataset('gw', data=torch.abs(Gw).cpu().numpy())


    return w

def sphere_ft(k, R, size):
    """
    Fourier transform of a uniform solid sphere of radius R (unit density)
    using the convention:
        F(k) = ∫ f(r) e^{-i k·r} d^3r

    Parameters
    ----------
    k : torch.Tensor
        Magnitude of the frequency vector (can be scalar or tensor).
    R : float
        Sphere radius.

    Returns
    -------
    torch.Tensor
        Fourier transform value(s) at |k|.
    """

    # Parameters
    radius =  R * math.pi # sphere radius (in voxel units)

    # Frequency coordinates (normalized so k ranges from -pi to pi)
    freqs = torch.fft.fftfreq(size) * size  # cycles per box
    kx, ky, kz = torch.meshgrid(freqs, freqs, freqs, indexing='ij')

    # Compute magnitude of k-vector
    k = torch.sqrt(kx**2 + ky**2 + kz**2)

    # Avoid division by zero at k=0
    eps = 1e-8
    k_safe = torch.where(k == 0, torch.tensor(eps, dtype=k.dtype), k)

    # Analytic Fourier transform of a sphere (unnormalized)
    F_k = 4.0*math.pi*(torch.sin(k_safe * radius) - (k_safe * radius) * torch.cos(k_safe * radius)) / (k_safe**3)

    # Handle k=0 separately (limit -> volume of sphere)
    F_k[k == 0] = (4.0 / 3.0) * math.pi * (radius**3)

    F_k = F_k / torch.max(torch.abs(F_k)) * size**3 * radius**3

    ## Now F_k is the 3D Fourier transform in frequency space
    ## To get the voxelized sphere, inverse FFT
    #sphere_voxels = torch.fft.fftshift(torch.fft.ifftn(F_k)).real

    print("F_k shape:", F_k.shape)
    #print("Sphere voxel max:", sphere_voxels.max())

    return F_k


def create_phantom( im_shape=(256,256,256), device=torch.device('cpu'), fermi_r=0.9, fermi_w=0.1, opxres=128, num_holes=500):

    # Reset the random seed for reproducibility
    torch.manual_seed(42)
    np.random.seed(42)   

    size = im_shape[0]

    # create an image at double the     
    freqs    = torch.fft.fftshift(torch.fft.fftfreq(size)) * size  # cycles per box
    freqs_hr = torch.fft.fftshift(torch.fft.fftfreq(size*2)) * size*2  # cycles per box for high resolution

    kx, ky, kz = torch.meshgrid(freqs, freqs, freqs, indexing='ij')
    kx_hr, ky_hr, kz_hr = torch.meshgrid(freqs_hr, freqs_hr, freqs_hr, indexing='ij')

    # Compute magnitude of k-vector
    krad = torch.sqrt(kx**2 + ky**2 + kz**2)
    krad_hr = torch.sqrt(kx_hr**2 + ky_hr**2 + kz_hr**2)

    print(f'Max k-space radius = {torch.max(krad)}')
    print(f'Max k-space radius (high res) = {torch.max(krad_hr)}')
    
    rbands = 0.05 + 0.9 * ( torch.linspace(1.0, 0.0, 17) ** 0.5 )
    rbands = rbands[:-2]

    # Put the last band just inide the previous band to avoid a hole in the center of k-space
    rbands[-1] = rbands[-2] - (rbands[-3] - rbands[-2])

    print(f'RBands = {rbands}')

    #rbands = [0.5,0.75]
    v = 1.0

    # Isotropic points on the surface of a sphere
    rng = torch.Generator()
    rng.manual_seed(42)  # Random seed; or use rng.manual_seed(42) for reproducibility

     # Compute hole solid angle 
    solid_angle_theta = 2.0 * torch.asin(torch.sqrt(torch.tensor(0.25) / torch.tensor(num_holes)))

    [z, y, x] = torch.meshgrid(torch.arange(-size//2, size//2, device=device, dtype=torch.float32),
                              torch.arange(-size//2, size//2, device=device, dtype=torch.float32),
                              torch.arange(-size//2, size//2, device=device, dtype=torch.float32), indexing='ij')
    x = x.to(device)
    y = y.to(device)
    z = z.to(device)

    # Create a high resolution grid 
    oversample = 2
    size_hr = size * oversample
    [z_hr, y_hr, x_hr] = torch.meshgrid(torch.arange(-size_hr//2, size_hr//2, device=device, dtype=torch.float32),
                                        torch.arange(-size_hr//2, size_hr//2, device=device, dtype=torch.float32),
                                        torch.arange(-size_hr//2, size_hr//2, device=device, dtype=torch.float32), indexing='ij')
    x_hr = x_hr.to(device)
    y_hr = y_hr.to(device)
    z_hr = z_hr.to(device)

    voxel_dir_norm = torch.nn.functional.normalize(torch.stack((x, y, z), dim=-1), dim=-1)
    voxel_dir_norm_hr = torch.nn.functional.normalize(torch.stack((x_hr, y_hr, z_hr), dim=-1), dim=-1)

    fermi_radius = fermi_r * opxres / 2
    fermi_width = fermi_w * opxres / 2
    fermi_filter = (1 / (1 + torch.exp((krad - fermi_radius) / fermi_width))).to(torch.float32).to(device)
    fermi_filter_hr = (1 / (1 + torch.exp((krad_hr - fermi_radius) / fermi_width))).to(torch.float32).to(device)

    print(f'Fermi filter applied with radius {fermi_radius} and width {fermi_width}')
    print(f'Max fermi filter value = {torch.max(fermi_filter)}')
    print(f'Max fermi filter value (high res) = {torch.max(fermi_filter_hr)}')

    image_k_sum = torch.zeros(im_shape, dtype=torch.complex64, device=device, requires_grad=False)
    image_k_sum_fermi = torch.zeros(im_shape, dtype=torch.complex64, device=device, requires_grad=False)
        
    for idx, r in enumerate(rbands):

        # if idx > 1:
        #     continue  # TEMP

        # Regenerate theta and phi for each band to avoid holes in all bands lining up
        if idx % 2 == 0:
            # Generate points on the surface of a sphere using the Thomson problem
            points_on_sphere = thomson_sphere(num_holes, dim=3, steps=500, lr=0.05, device=device, dtype=torch.float32)

            # Ranomdluy rotate the points on the sphere
            rotation_matrix = random_rotation_matrix(num_matrices=1)[0]
            
            points_on_sphere = torch.from_numpy(rotation_matrix).to(device).to(torch.float32) @ points_on_sphere.T
            points_on_sphere = points_on_sphere.T

        # k-space definition for a sphere of radius r
        k = sphere_ft(krad, r, size).to(device) # * torch.prod(torch.tensor(im_shape)) * 0.1 * r**3

        image_k = torch.fft.fftshift( torch.fft.ifftn(k)).real
        image_k_fermi = torch.fft.fftshift( torch.fft.ifftn(k * torch.fft.ifftshift(fermi_filter))).real

        # Check for nans
        if torch.isnan(image_k).any():
            raise ValueError(f"NaN values found in image_k for band {idx} with radius {r}.")
        
        if torch.isnan(image_k_fermi).any():
            raise ValueError(f"NaN values found in image_k_fermi for band {idx} with radius {r}.")
        
        # Don't add angular mask for last band
        if idx < (len(rbands) - 1):

            angular_mask = torch.ones_like(image_k, device=device)

            # Ensure solid_angle is non-zero to avoid division by zero
            eps = 1e-7
            safe_solid_angle = torch.clamp(torch.as_tensor(solid_angle_theta, device=device), min=eps)

            for idx_hole in range(points_on_sphere.shape[0]):
                # Get the hole direction (3 x 1)
                hole_dir = points_on_sphere[idx_hole, :].to(device)

                # print(f'{hole_dir.shape}')
                # print(f'{voxel_dir_norm_hr.shape}')
                # print(f'{voxel_dir_norm.shape}')

                # atan2 distinguishes opposite directions and returns an angle in radians.
                hole_dir = hole_dir.view(1, 1, 1, 3).expand_as(voxel_dir_norm_hr)
                voxel_dir_norm_temp = voxel_dir_norm_hr.view(-1, 3)
                hole_dir = hole_dir.view(-1, 3)
                sin_angle = torch.cross(voxel_dir_norm_temp, hole_dir, dim=-1).norm(dim=-1)
                cos_angle = (voxel_dir_norm_temp * hole_dir).sum(dim=-1)
                angle_distance = torch.atan2(sin_angle, cos_angle)

                # 1.0 - 1.0 / (1.0 + exp(x)) == torch.sigmoid(x)
                masked_hole = torch.sigmoid((-angle_distance + safe_solid_angle) / (safe_solid_angle * 0.1))
                
                # import matplotlib.pyplot as plt
                # print(f'Masked hole shape before cropping for band {idx} with radius {r}: {masked_hole.shape}')
                # plt.figure()
                # plt.imshow(torch.abs(masked_hole.view(-1, size_hr, size_hr)[:,:,size_hr//2]).detach().cpu().numpy(), cmap='gray')
                # plt.colorbar()
                # plt.title(f'Masked hole before cropping for band {idx} with radius {r}.')
                # plt.show()

                # # FFT and fermi filter with downsampling
                masked_hole = masked_hole.view(size_hr, size_hr, size_hr)
                masked_hole = torch.fft.fftshift(torch.fft.fftn(torch.fft.fftshift(masked_hole))) # In Fourier space
                
                masked_hole *= fermi_filter_hr # Apply fermi filter

                # Crop the masked hole back to the original size
                start_idx = (size_hr - size) // 2
                end_idx = start_idx + size

                # import matplotlib.pyplot as plt
                # plt.figure()
                # plt.imshow(torch.abs(masked_hole[:,:,size_hr//2]).detach().cpu().numpy(), cmap='gray')
                # plt.colorbar()
                # plt.title(f'Masked hole before cropping for band {idx} with radius {r}.')
                # plt.show()

                # Crop in k-space
                masked_hole = masked_hole[start_idx:end_idx, start_idx:end_idx, start_idx:end_idx]

                # Fourier transform back to image space
                masked_hole = torch.fft.fftshift(torch.fft.ifftn(torch.fft.fftshift(masked_hole))).real

                # plt.figure()
                # plt.imshow(torch.abs(masked_hole[:,:,size//2]).detach().cpu().numpy(), cmap='gray')
                # plt.colorbar()
                # plt.title(f'Masked hole after cropping for band {idx} with radius {r}.')
                # plt.show()

                # if torch.isnan(masked_hole).any():
                #     raise ValueError(f"NaN values found in masked_hole for band {idx} with radius {r}.")

                # Apply the hole mask to angular_mask (if not done later in your loop)
                angular_mask -=  masked_hole

            angular_mask = torch.clamp(angular_mask, min=0.0, max=1.0)  # Ensure no values above 1.0 or below 0.0

            # if torch.isnan(angular_mask).any():
            #     raise ValueError(f"NaN values found in angular_mask for band {idx} with radius {r}.")
            
            image_k = image_k * angular_mask
            image_k_fermi = image_k_fermi * angular_mask
  
        # # Show the image 
        import matplotlib.pyplot as plt
        # plt.figure()
        # plt.imshow(torch.abs(image_k[:,:,size//2]).detach().cpu().numpy(), cmap='gray')
        # plt.colorbar()
        # plt.title(f'R = {r}')
        # plt.show()

        # plt.figure()
        # plt.imshow(torch.abs(angular_mask[:,:,size//2]).detach().cpu().numpy(), cmap='gray')
        # plt.colorbar()
        # plt.title(f'R = {r} Angular Mask')
        # plt.show()


        image_k_sum = image_k_sum + image_k * v
        image_k_sum_fermi = image_k_sum_fermi + image_k_fermi * v

        # plt.figure()
        # plt.imshow(torch.abs(image_k_sum[:,:,size//2]).detach().cpu().numpy(), cmap='gray')
        # plt.colorbar()
        # plt.title(f'R = {r} Image Sum')
        # plt.show()

        # Set alternating bands
        v = -v

        print(v)

    # Check for nan values in the final image
    if torch.isnan(image_k_sum).any():
        raise ValueError("NaN values found in the final image_k_sum.")

    if torch.isnan(image_k_sum_fermi).any():
        raise ValueError("NaN values found in the final image_k_sum_fermi.") 
    
    return image_k_sum_fermi, image_k_sum

def get_max_eigen(coords, smaps, kw, device=torch.device('cpu')):
    with torch.no_grad():
        # Update kw using max eig
        x = torch.randn(smaps.shape[1:], dtype=smaps.dtype, device=device) + \
            1j*torch.randn(smaps.shape[1:], dtype=smaps.dtype, device=device)

        for iter in range(20):
            kdata = _sense_forward(coords, x, smaps)
            kdata *= kw
            y = _sense_adjoint(coords, kdata, smaps)

            max_eig = torch.linalg.norm(y).item()
            x = y / max_eig

            print(f'Iter {iter}, Max eig {max_eig}')
        scale = 1./max_eig

    return scale


def RUP_GRD( T_sample):
    return 4e-6 * round(T_sample/4e-6)


def RUP_RF ( T_sample):
    return 1e-6 * round(T_sample/1e-6)


def _scale_gradient_to_area(gradient, target_area, dt):
    area = np.sum(gradient) * dt
    if area == 0:
        if target_area != 0:
            raise ValueError("Cannot scale a zero-area gradient to a nonzero area")
        return np.zeros_like(gradient)
    return gradient * target_area / area


def frequency_analysis(rotation_matrix, grad, dt, TR, g_prewinder, prewind_area, g_rewinder, rewind_area, spoiler_area, name='radial_cone', scanner='magnus'):

    # build the graident
    gx = []
    gy = []
    gz = []
    N = TR / dt
    for pulse_num in range(rotation_matrix.shape[0]):

        g = rotation_matrix[pulse_num] @ grad

        # Area for the prewind / rewind 
        prewind_area_rot = rotation_matrix[pulse_num] @ prewind_area
        rewind_area_rot = rotation_matrix[pulse_num] @ rewind_area
        rewind_area_rot[2] -= spoiler_area

        # Calculate the prewinder to give the correct area
        gx_prewinder = _scale_gradient_to_area(g_prewinder, prewind_area_rot[0], dt)
        gy_prewinder = _scale_gradient_to_area(g_prewinder, prewind_area_rot[1], dt)
        gz_prewinder = _scale_gradient_to_area(g_prewinder, prewind_area_rot[2], dt)

        # Calculate the rewinder to give the correct area
        gx_rewinder = _scale_gradient_to_area(g_rewinder, -rewind_area_rot[0], dt)
        gy_rewinder = _scale_gradient_to_area(g_rewinder, -rewind_area_rot[1], dt)
        gz_rewinder = _scale_gradient_to_area(g_rewinder, -rewind_area_rot[2], dt)

        if pulse_num == 0:
            print(f'Pulse {pulse_num} Gshape {g.shape}')
            print(f'grad = {grad.shape}')
            print(f'Rotation matrix = {rotation_matrix[pulse_num].shape}')
        
        # Concatenate the gradients
        gxt = np.concatenate((gx_prewinder, g[0], gx_rewinder))
        gyt = np.concatenate((gy_prewinder, g[1], gy_rewinder))
        gzt = np.concatenate((gz_prewinder, g[2], gz_rewinder))

        # Pad the gradient to the full length
        g_padded = np.zeros((3, int(N)))
        g_padded[0, :len(gxt)] = gxt
        g_padded[1, :len(gyt)] = gyt
        g_padded[2, :len(gzt)] = gzt

        gx.append(g_padded[0])
        gy.append(g_padded[1])
        gz.append(g_padded[2])

    gx = np.array(gx)
    gy = np.array(gy)
    gz = np.array(gz)

    gx = gx.flatten()
    gy = gy.flatten()
    gz = gz.flatten()
    
    N = len(gx)
    freq_x = np.fft.fft(gx)
    freq_y = np.fft.fft(gy)
    freq_z = np.fft.fft(gz)
    xf = np.fft.fftfreq(N, dt)

    df = xf[1] - xf[0]
    filter_width = 5 # 5 Hz cutoff
    filter_N = int(np.ceil(filter_width / df))

    freq_x = gaussian_filter1d(freq_x, filter_N)
    freq_y = gaussian_filter1d(freq_y, filter_N)
    freq_z = gaussian_filter1d(freq_z, filter_N)
    print(f'Frequency resolution: {df} Hz')
   
    # Only return the positive frequencies greater than 10 Hz
    pos_mask = xf >= 10
    xf = xf[pos_mask]
    freq_x = freq_x[pos_mask]
    freq_y = freq_y[pos_mask]
    freq_z = freq_z[pos_mask]

    # Calculate the amplitude spectrum
    freq_x = np.abs(freq_x) / N
    freq_y = np.abs(freq_y) / N
    freq_z = np.abs(freq_z) / N

    max_freq_x = np.max(freq_x)
    max_freq_y = np.max(freq_y)
    max_freq_z = np.max(freq_z)
    max_freq_all = max(max_freq_x, max_freq_y, max_freq_z)

    spectra = (freq_x, freq_y, freq_z)
    fig, ax = _plot_axes("Gradient frequency spectrum (5 Hz filter)", "Frequency (Hz)",
                         "Amplitude (T/m)")
    for label, color, spectrum in zip(_AXIS_LABELS, _AXIS_COLORS, spectra):
        ax.plot(xf, spectrum, color=color, label=label, linewidth=1.3)
    ax.set_xlim(0, 10000)
    if max_freq_all > 0:
        ax.set_ylim(0, 1.1 * max_freq_all)
    ax.legend(title="Axis", frameon=False, ncol=3)
    _save_figure(fig, name+"frequency_spectrum_full.png")

    bands = {
        "magnus": (
            [(0.5/526e-6, 0.5/355e-6)],
            [(0.5/526e-6, 0.5/391e-6)],
            [(0.5/212e-6, 0.5/199e-6), (0.5/317e-6, 0.5/266e-6)],
        ),
        "premier": (
            [(0.5/459e-6, 0.5/420e-6), (0.5/865e-6, 0.5/816e-6), (1/3448e-6, 1/3263e-6)],
            [(0.5/459e-6, 0.5/420e-6), (0.5/879e-6, 0.5/816e-6), (1/3448e-6, 1/3263e-6)],
            [(1/3448e-6, 1/3263e-6)],
        ),
    }
    for i, (label, color, spectrum) in enumerate(zip(_AXIS_LABELS, _AXIS_COLORS, spectra)):
        fig, ax = _plot_axes(f"{label}-axis spectrum (5 Hz filter)", "Frequency (Hz)",
                             "Amplitude (T/m)")
        ax.plot(xf, spectrum, color=color, label=f"{label} axis", linewidth=1.4)
        for j, (low, high) in enumerate(bands.get(scanner, ((), (), ()))[i]):
            ax.axvspan(low, high, color="#D55E00", alpha=0.18,
                       label="Scanner band" if j == 0 else None)
        ax.set_xlim(500, 3000)
        if max_freq_all > 0:
            ax.set_ylim(0, 1.1 * max_freq_all)
        ax.legend(frameon=False)
        _save_figure(fig, name+f"_g{label.lower()}_frequency_spectrum_zoom.png")

    # Export gradients to hdf5
    with h5py.File(name+"gradients.h5", 'w') as f:
        f.create_dataset('gx', data=gx)
        f.create_dataset('gy', data=gy)
        f.create_dataset('gz', data=gz)

    
def main(cone_angle=35, name='radial_cone', system='magnus', log_dir='logs',
         image_weight=1.0, density_weight=1.0):
    '''
    Design a cone and optimize its rotations with

        loss = image_weight * image loss + density_weight * DensityLoss

    Set either weight to 0 to turn that term off. With image_weight=0 only the rotations are
    optimized (not kw), and images are reconstructed only for the periodic figures.
    '''

    # All figures and exported files are written to the log folder
    os.makedirs(log_dir, exist_ok=True)
    name = os.path.join(log_dir, name)

    # Scan parameters
    phantom_res = 256   # 256 pixels
    opxres = 256        # 256 pixels
    fov = 256e-3        # 256 mm
    oversampling_factor = 2.0 # Oversampling factor for k-space sampling
    frac = 0.5
    #ileaves = 385*174 # ~3x compared to (7min)
    #ileaves = 33495 
    ileaves = 10000
    maxbw = 250e3   # 250 kHz (up to 1 MHz sampling on MAGNUS)
    effective_bw = 62.5e3
 
    # Optimization parameters
    max_iter = 10000
    log_every = 25      # Iterations between logged images, loss plots and printouts
    noise_iter = 4
    device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
    nl = 1e-6 # Noise level for k-space

    if system == 'magnus':
        # MAGNUS
        # Derating max gradient to 14.5 G/cm will allow full slew rate
        gmax = 145e-3   # 145 mT/m (14.5 G/cm)  
        smax = 600      # 600 T/m/s        
    elif system == 'premier':
        # PREMIER
        gmax = 40e-3    # 40 mT/m
        smax = 120      # 120 T/m/s
    
    # Calculate parameters
    readout_time = RUP_GRD(opxres / (2.0 * effective_bw)) # 2.0 oversampling factor
    T = 4e-6    # 4us
    T_sample = 1.0 / (2.0 * maxbw * oversampling_factor)  
    T_sample = RUP_RF(T_sample)

    print(f'T_sample = {T_sample*1e6:.2f} us, readout_time = {readout_time*1e6:.2f} us, oversampling_factor = {oversampling_factor}')
    
    # Create a base cone to be rotate
    g_cone, g_rephased, prewind_area, rewind_area, nstart, nstop, first_moment, pts_to_center = make_base_cone_flex(opxres,fov,maxbw,gmax,smax,readout_time,cone_angle,T,frac)
    plot_gradients(g_rephased, prewind_area, T, fov, name=name)

    # Convert to k-space
    k_full = calc_kspace(g_rephased, prewind_area, T, fov)
    k_full = np.array(k_full)

    # Crop to the sampled region
    k_cone = k_full[:,nstart:-nstop]
    print(f'K_cone at {k_cone[:,nstart-1]}')

    # Interpolate k-space to sampling rate
    k_cone_sample = []
    t_grad = T * np.arange(k_cone.shape[1])
    print(f'Scale {k_cone.shape[1]} samples to {k_cone.shape[1]*T/T_sample} samples')
    t_sample = T_sample * np.arange(k_cone.shape[1]*T/T_sample)
    f_interpX = interp1d(t_grad, k_cone[0], kind='linear', fill_value="extrapolate") # type: ignore[arg-type]
    f_interpY = interp1d(t_grad, k_cone[1], kind='linear', fill_value="extrapolate") # type: ignore[arg-type]
    f_interpZ = interp1d(t_grad, k_cone[2], kind='linear', fill_value="extrapolate") # type: ignore[arg-type]
    k_cone_sample.append(f_interpX(t_sample))
    k_cone_sample.append(f_interpY(t_sample))
    k_cone_sample.append(f_interpZ(t_sample))
    k_cone_sample = np.array(k_cone_sample)

    # Inteprolate the cone gradients to sample rate
    g_cone_sample = []
    f_interpX = interp1d(t_grad, g_cone[0], kind='linear', fill_value="extrapolate") # type: ignore[arg-type]
    f_interpY = interp1d(t_grad, g_cone[1], kind='linear', fill_value="extrapolate") # type: ignore[arg-type]
    f_interpZ = interp1d(t_grad, g_cone[2], kind='linear', fill_value="extrapolate") # type: ignore[arg-type]
    g_cone_sample.append(f_interpX(t_sample))
    g_cone_sample.append(f_interpY(t_sample))
    g_cone_sample.append(f_interpZ(t_sample))
    g_cone_sample = np.array(g_cone_sample)
       

    # Plot the k-space trajectory
    _plot_components([t_sample] * 3, k_cone_sample, "Sampled cone trajectory",
                     "K-space (FOV units)", name+"kspace_cone_sample_vs_time.png")

    _plot_components([t_sample] * 3, g_cone_sample, "Sampled cone gradients",
                     "Gradient (T/m)", name+"gradients_cone_sample_vs_time.png")

    # Initialize the optimizer with random rotations
    cone_optimizer = radial_cones_optimizer(k_cone_sample, g_cone_sample, ileaves, device=device, log_dir=log_dir)
    cone_optimizer = cone_optimizer.to(device)

    # # Create an optimizer
    # Adam moves each element by ~lr per step. For qrot, 1e-2 moves the edge of k-space by a few
    # samples (beyond where the gradient is valid), so it needs a much smaller rate than kw_mod.
    # eps must stay well below the gradient size (kw_mod gradients are ~1e-9 to 1e-7).
    lr_qrot = 3e-4
    lr_kw = 1e-2
    optimizer = torch.optim.Adam([{"params": cone_optimizer.qrot, "lr": lr_qrot},
                                  {"params": cone_optimizer.kw_mod, "lr": lr_kw}], 
                                   lr=1e-3, betas=(0.9, 0.99), eps=1e-12, weight_decay=0, amsgrad=False)

    #optimizer_qrot = torch.optim.Adam([{"params": cone_optimizer.qrot, "lr": 1e-3}], lr=1e-3, betas=(0.9, 0.99), eps=1e-05, weight_decay=0, amsgrad=False)
    #optimizer_kw = torch.optim.AdamW([{"params": cone_optimizer.kw_mod, "lr": 1e-2}], lr=1e-2, weight_decay=0)


    # Cosine annealing: each parameter group decays from its own lr to 0
    scheduler = torch.optim.lr_scheduler.CosineAnnealingLR(optimizer, T_max=max_iter)

    # # constant learning rate
    # scheduler = torch.optim.lr_scheduler.ConstantLR(optimizer_qrot, factor=1.0, total_iters=max_iter)

    # Get a phantom for optimization
    image_fermi, image = create_phantom( im_shape=(phantom_res,phantom_res,phantom_res), device=device, fermi_r=0.9, fermi_w=0.1, opxres=opxres)    
    smaps = torch.ones((1,phantom_res,phantom_res,phantom_res), dtype=torch.complex64, device=device, requires_grad=False)

    # Grab k-space and plot
    cone_optimizer.to(device)
    k_full, kw = cone_optimizer()
    k_full = torch.reshape(k_full, (-1,3))

    # Scale DCF based on max eigenvalue
    scale = get_max_eigen(k_full, smaps, kw, device=device)
    cone_optimizer.kw_base.data *= scale

    # Simple NUFFT recon to get an initial image
    k_full, kw = cone_optimizer()
    k_full = torch.reshape(k_full, (-1,3))
    
    kdata = _sense_forward(k_full, image, smaps)

    # Add noise
    nl_scaled = nl * torch.max(torch.abs(kdata))
    kdata = kdata + nl_scaled*torch.randn(kdata.shape, dtype=torch.complex64, device=device)

    kdata *= kw
    image_est = _sense_adjoint(k_full, kdata, smaps)

    _plot_image_slices(image_est, "Initial reconstruction", name+"image_pre.png")
    _log_cg_image(k_full, image, image_fermi, smaps, nl, "Initial CG reconstruction", name+"image_cg_pre.png")
    _plot_image_slices(image_fermi, "Reference image", name+"image_fermi.png")


    loss_funcs = [loss_utils.L2Loss(), loss_utils.GradientLoss3D()]
    loss_weights = [1e0, 1e0]

    def image_loss(prediction, target):
        return sum(loss_w * loss_f(prediction, target) for loss_f, loss_w in zip(loss_funcs, loss_weights))

    density_loss = None
    if density_weight > 0:
        with torch.no_grad():
            density_loss = DensityLoss(torch.reshape(cone_optimizer()[0], (-1,3)), opxres)

    losses = []
    cg_losses = []  # (iteration, loss) of the CG reconstruction, for monitoring only

    start_time = time.time()
    for iter in range(max_iter):
        optimizer.zero_grad()

        loss_avg = 0.0  # total loss, with the image loss averaged over the random rotations

        # Coil-independent density loss (does not depend on the random rotation)
        density_value = 0.0
        if density_loss is not None:
            k_full, _ = cone_optimizer()
            loss = density_loss(torch.reshape(k_full, (-1,3)))
            density_value = loss.item()
            loss_avg += density_weight * density_value
            (density_weight * loss).backward()

        # Without the image loss, only reconstruct when an image is needed for the figures
        if image_weight > 0:
            image_passes = noise_iter
        else:
            image_passes = 1 if iter % log_every == 0 or iter == max_iter - 1 else 0

        image_value = 0.0
        for ni in range(image_passes):

            # Grab k-space and plot
            k_full, kw = cone_optimizer()
            k_full = torch.reshape(k_full, (-1,3))
            
            # Get a random rotation matrix
            random_matrix = torch.randn(3, 3)
            random_matrix, _ = torch.linalg.qr(random_matrix)  # QR decomposition to get orthogonal matrix
            random_matrix_det = torch.det(random_matrix).sign()
            random_matrix *= random_matrix_det  # Ensure the matrix is a proper rotation matrix
            random_matrix = random_matrix.to(device, dtype=torch.float32)

            # Apply a random rotation to k_full ( for rotational invariance)
            k_full = k_full @ random_matrix  # Apply the rotation

            # Simulate data
            kdata = _sense_forward(k_full, image, smaps)

            # Add noise
            nl_scaled = nl * torch.max(torch.abs(kdata))
            kdata = kdata + nl_scaled*torch.randn(kdata.shape, dtype=torch.complex64, device=device)
            
            # Scale based on max eigen and DCF
            kdata *= kw 

            # Image reconstruction
            image_est = _sense_adjoint(k_full, kdata, smaps)

            ## Get L2 scale
            #image_scale = torch.sum( image_est * image_fermi.conj() ) / torch.sum( image_est * image_est.conj() )
            #image_est = image_est * image_scale

            # Calculate loss
            #loss = torch.sum(torch.abs(image_fermi - image_est)**2)/torch.sum(torch.abs(image_fermi)**2)
            loss = 0
            for loss_f, loss_w in zip(loss_funcs, loss_weights):
                loss += loss_w * loss_f(image_est, image_fermi)
                if iter % log_every == 0:
                    print(f"\tLoss ({loss_f.__class__.__name__}): {loss.item()}")

            # Save images and loss curves every log_every iterations
            if iter % log_every == 0 and ni == 0:
                _plot_image_slices(image_est, f"Reconstruction at iter {iter}", name+f"image_iter_{iter}.png")
                cg_loss = _log_cg_image(k_full, image, image_fermi, smaps, nl,
                                        f"CG reconstruction at iter {iter}", name+f"image_cg_iter_{iter}.png",
                                        loss_fn=image_loss)
                cg_losses.append((iter, cg_loss))
                _plot_loss_curve(losses, f"Loss at iter {iter}", name+f"loss_iter_{iter}.png", cg_losses)

            image_value += loss.item() / image_passes

            # Calculate the backward pass
            if image_weight > 0:
                (image_weight * loss / image_passes).backward()

        loss_avg += image_weight * image_value

        if iter == 0:
            loss0 = loss_avg

        torch.nn.utils.clip_grad_norm_(cone_optimizer.kw_mod, max_norm=1.0)

        # Step gradients and scheduler
        optimizer.step()
        scheduler.step()

        # Print progress
        if iter % log_every == 0:
            current_time = time.time()
            elapsed_time = current_time - start_time
            time_per_iter = elapsed_time / (iter + 1)
            print(f'Iter {iter}, Loss {loss_avg/loss0:.4f}, Abs Loss = {loss_avg:.4f}, Image = {image_value:.4f}, Density = {density_value:.5f}, Time/Iter = {time_per_iter:.4f} s, Total Time = {elapsed_time:.1f} s, Max Image Estimate = {torch.max(torch.abs(image_est)):.4f}')

        # Append for plotting
        losses.append(loss_avg)


    _plot_image_slices(image_est, "Optimized reconstruction", name+"image_post.png")
    cg_loss = _log_cg_image(k_full, image, image_fermi, smaps, nl, "Optimized CG reconstruction",
                            name+"image_cg_post.png", loss_fn=image_loss)
    cg_losses.append((max_iter - 1, cg_loss))

    fig, ax = _plot_axes("CG reconstruction loss (not optimized)", "Iteration", "Loss")
    _plot_cg_loss(ax, cg_losses)
    _save_figure(fig, name+"loss_cg.png")

    fig, ax = _plot_axes("Optimization loss", "Iteration", "Loss")
    ax.semilogy(losses, color=_AXIS_COLORS[0], linewidth=1.5)
    ax.set_xlim(0, len(losses))

    # Clip initial y values
    y_min = min(losses)
    y_max = max(losses)
    ax.set_ylim(y_min * 0.99, y_max * 1.01)

    ax.text(0.98, 0.96, f"Final: {losses[-1]:.3g}", transform=ax.transAxes,
            ha="right", va="top", color="#45515F")
    _save_figure(fig, name+"loss.png")


    rotation_matrix = cone_optimizer.get_rotation_matrix().detach().cpu().numpy()
   
    # Prewinder and rewinder gradients
    prewind_area_max = np.sqrt(np.sum(np.array(prewind_area)**2))
    rewind_area_max = np.sqrt(np.sum(np.array(rewind_area)**2))
    spoiler_area = 2*rewind_area_max
    rewind_area_max += spoiler_area
    print(f'Prewinder area max {prewind_area_max:.4f} T/m*s')
    print(f'Rewinder area max {rewind_area_max:.4f} T/m*s')

    gmax3 = gmax / math.sqrt(3)
    smax3 = smax / math.sqrt(3)
    g_prewinder, res_gprewindera, res_gprewinder = make_trapezoid(gmax3, smax3, prewind_area_max, T)
    g_rewinder, res_grewindera, res_grewinder = make_trapezoid(gmax3, smax3, rewind_area_max, T)

    #Total readout time plus 0.5ms for the RF pulse, deadtime
    TR = T * len(g_rephased[0]) + T * len(g_prewinder) + T * len(g_rewinder) + 0.5e-3 
    frequency_analysis(rotation_matrix, np.array(g_rephased), T, TR, g_prewinder, np.array(prewind_area), g_rewinder, np.array(rewind_area), spoiler_area, name=name, scanner=system)

    def to_us(tin):
        '''
        Convert time in seconds to microseconds
        '''
        return round(tin * 1e6)
    
    # 
    #  Export 
    #
    convert_area = ( 1000./10 ) * 1e6 # Convert T/m*s to G/cm*us
    convert_area = 1.0 
    data = {
        'PW': to_us(T*g_rephased[0].size),
        'RES': int(g_rephased[0].size),
        'NSHOTS': int(ileaves),
        'XRES': int(opxres),
        'FOV': float(fov),
        'SLEW': float(smax),
        'AMPX': float(np.max(np.abs(g_rephased[0]))),
        'AMPY': float(np.max(np.abs(g_rephased[1]))),
        'AMPZ': float(np.max(np.abs(g_rephased[2]))),
        'BW': float(maxbw),
        'M0_X': float(convert_area*prewind_area[0]),
        'M0_Y': float(convert_area*prewind_area[1]),
        'M0_Z': float(convert_area*prewind_area[2]),
        'M1_X': float(first_moment[0]),
        'M1_Y': float(first_moment[1]),
        'M1_Z': float(first_moment[2]),
        'REWINDX': float(convert_area*rewind_area[0]),
        'REWINDY': float(convert_area*rewind_area[1]),
        'REWINDZ': float(convert_area*rewind_area[2]),
        'ISO_DELAY': to_us(T*pts_to_center),
        'CONE_ANGLE': float(cone_angle),
        'READOUT_TIME': to_us(readout_time),
        'T_SAMPLE': to_us(T_sample),
        'T_UPDATE': to_us(T),
        'T_PRE': to_us(nstart * T),
        'T_POST': to_us(nstop * T),
        'ECHO_FRACTION': float(frac),
        'PULSE_X': g_rephased[0].tolist(),
        'PULSE_Y': g_rephased[1].tolist(),
        'PULSE_Z': g_rephased[2].tolist(),
        'ROTATION': cone_optimizer.get_rotation_matrix().detach().cpu().numpy().tolist(),
    }
    
    # with open(f'{name}.yaml', 'w') as file:
    #     yaml.dump(data, file, default_flow_style=False)

    # # Save the full cone
    # data['KW'] = cone_optimizer.get_kw().detach().cpu().numpy().tolist()
    # with open(f'{name}.full.yaml', 'w') as file:
    #     yaml.dump(data, file, default_flow_style=False)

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
        colors = sample_colorscale('viridis', [n / (num_lines - 1) for n in range(num_lines)]) if num_lines >1 else sample_colorscale('viridis', [0])

        # Add each line to the plot
        for i in range(k_full.shape[0]):
            fig.add_trace(go.Scatter3d(
                x=k_full[i,:,0],
                y=k_full[i,:,1],
                z=k_full[i,:,2],
                mode='lines',  # Important: Use 'lines' to connect the points
                line=dict(
                    color=colors[i],  # Use the color from the list
                    width=3
                )
            ))

        # Customize the plot (optional)
        fig.update_layout(
            template="plotly_white",
            title=dict(text="Optimized k-space trajectories", x=0.02),
            scene=dict(
                xaxis_title="Kx (FOV units)",
                yaxis_title="Ky (FOV units)",
                zaxis_title="Kz (FOV units)",
                aspectmode="data",
            ),
            showlegend=False,
            margin=dict(l=0, r=0, b=0, t=50)  # Adjust margins
        )

        # Show the plot
        fig.show()





# %% 
if __name__ == "__main__":

    # phantom_res = 256   # 256 pixels
    # opxres = 64        # 256 pixels
    # device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
    # image_fermi, image = create_phantom( im_shape=(phantom_res,phantom_res,phantom_res), device=device, fermi_r=0.9, fermi_w=0.1, opxres=opxres) 

    # import h5py
    # with h5py.File('fermi_phantom.h5', 'w') as f:
    #     f.create_dataset('image_fermi', data=image_fermi.detach().cpu().abs().numpy())
    #     f.create_dataset('image', data=image.detach().cpu().abs().numpy())

    #for cone_angle in range(60, -1, -10):
    #for cone_angle in range(0, 61, 10):
    for cone_angle in [60,]:
        print(f'Running cone angle {cone_angle} degrees')
        plt.close('all')
        main(cone_angle=cone_angle, name=f'magnus_radial_cone_{cone_angle:03}', system='magnus')
        plt.close('all')
        main(cone_angle=cone_angle, name=f'premier_radial_cone_{cone_angle:03}', system='premier')
