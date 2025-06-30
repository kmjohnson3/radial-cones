# -*- coding: utf-8 -*-
"""FFT and non-uniform FFT (NUFFT) functions.

"""

import torch
import math

# Import the nufft CUDA/C++ extension
import nufft_extension
from torch import Tensor

def centered_fft(input, s=None, dim=None, norm="ortho"):
    """FFT function that supports centering.

    Args:
        input (array): input array.
        s (None or array of ints): output shape.
        dim (None or array of ints): Axes over which to compute the FFT.
        norm (Nonr or ``"ortho"``): Keyword to specify the normalization mode.

    Returns:
        array: FFT result of dimension oshape.
    """

    tmp = torch.fft.ifftshift(input, dim=dim)
    tmp = torch.fft.fftn(tmp, s=s, dim=dim, norm=norm)
    output = torch.fft.fftshift(tmp, dim=dim)

    return output


def centered_ifft(input, s=None, dim=None, norm="ortho"):
    """IFFT function that supports centering.

    Args:
        input (array): input array.
        s (None or array of ints): output shape.
        dim (None or array of ints): Axes over which to compute the FFT.
        norm (Nonr or ``"ortho"``): Keyword to specify the normalization mode.

    Returns:
        array: FFT result of dimension oshape.
    """

    tmp = torch.fft.fftshift(input, dim=dim)
    tmp = torch.fft.ifftn(tmp, s=s, dim=dim, norm=norm)
    output = torch.fft.ifftshift(tmp, dim=dim)

    return output


def nufft(input, coord, oversamp=1.25, width=4):
    """Non-uniform Fast Fourier Transform.

    Args:
        input (tensor): input signal domain array of shape
            (..., n_{ndim - 1}, ..., n_1, n_0),
            where ndim is specified by coord.shape[-1]. The nufft
            is applied on the last ndim axes, and looped over
            the remaining axes.
        coord (tensor): Fourier domain coordinate array of shape (..., ndim).
            ndim determines the number of dimensions to apply the nufft.
            coord[..., i] should be scaled to have its range between
            -n_i // 2, and n_i // 2.
        oversamp (float): oversampling factor.
        width (float): interpolation kernel full-width in terms of
            oversampled grid.

    Returns:
        tensor: Fourier domain data of shape
            input.shape[:-ndim] + coord.shape[:-1].

    References:
        Fessler, J. A., & Sutton, B. P. (2003).
        Nonuniform fast Fourier transforms using min-max interpolation
        IEEE Transactions on Signal Processing, 51(2), 560-574.
        Beatty, P. J., Nishimura, D. G., & Pauly, J. M. (2005).
        Rapid gridding reconstruction with a minimal oversampling ratio.
        IEEE transactions on medical imaging, 24(6), 799-808.

    """
    ndim = coord.shape[-1]
    beta = math.pi * (((width / oversamp) * (oversamp - 0.5)) ** 2 - 0.8) ** 0.5
    os_shape = _get_oversamp_shape(input.shape, ndim, oversamp)

    output = input.clone()

    # Apodize
    _apodize(output, ndim, oversamp, width, beta)

    # Zero-pad
    output = _zeropad(output, os_shape)

    # FFT
    dim = [d for d in range(-ndim,0)]
    output = centered_fft(output, dim=dim)

    # Interpolate
    coord = _scale_coord(coord, input.shape, oversamp,)
    
    # C++ or CUDA backend
    output = nufft_extension.ops.nufft_interpolation(output, coord, float(width), float(beta))
    
    # import sigpy as sp
    # output = sp.interp.interpolate(
    #    output[None,:,:,:].cpu().numpy(), coord.cpu().numpy(), kernel="kaiser_bessel", width=width, param=beta
    # )
    # output = torch.tensor(output[0])

    return output


def _zeropad(input, target_shape):
    """Zero-pad input to shape.

    Args:
        input (array): input array.
        shape (tuple of ints): output shape.

    Returns:
        array: zero-padded array.
    """

    input_shape = input.shape # Get the full shape
    in_z, in_y, in_x = input_shape[-3:] 
    target_z, target_y, target_x = target_shape

    # Check if padding is needed (target size must be >= input size)
    if not (target_z >= in_z and target_y >= in_y and target_x >= in_x):
        raise ValueError("Target size must be greater than or equal to input size for padding.")

    # Calculate total padding needed
    total_pad_z = target_z - in_z
    total_pad_y = target_y - in_y
    total_pad_x = target_x - in_x
    
    # Calculate padding amounts for each side (centering)
    pad_front = total_pad_z // 2
    pad_back = total_pad_z - pad_front

    pad_top = total_pad_y // 2
    pad_bottom = total_pad_y - pad_top

    pad_left = total_pad_x // 2
    pad_right = total_pad_x - pad_left

    # Create the padding tuple in the order F.pad expects
    # (pad_left, pad_right, pad_top, pad_bottom, pad_front, pad_back)
    padding_tuple = (pad_left, pad_right, pad_top, pad_bottom, pad_front, pad_back)

    # --- Apply Padding ---
    padded_tensor = torch.nn.functional.pad(input, padding_tuple, mode='constant', value=0)

    return padded_tensor


def _crop(input, target_shape):
    """Zero-pad input to shape.

    Args:
        input (array): input array.
        shape (tuple of ints): output shape.

    Returns:
        array: zero-padded array.
    """

    input_shape = input.shape # Get the full shape
    in_z, in_y, in_x = input_shape[-3:] 
    target_z, target_y, target_x = target_shape

    # Check if padding is needed (target size must be >= input size)
    if not (target_z <= in_z and target_y <= in_y and target_x <= in_x):
        raise ValueError("Target size must be less than or equal to input size for cropping.")

    # Calculate total padding needed
    total_pad_z = -target_z + in_z
    total_pad_y = -target_y + in_y
    total_pad_x = -target_x + in_x
    
    # Calculate padding amounts for each side (centering)
    pad_front = total_pad_z // 2
    pad_back = total_pad_z - pad_front

    pad_top = total_pad_y // 2
    pad_bottom = total_pad_y - pad_top

    pad_left = total_pad_x // 2
    pad_right = total_pad_x - pad_left

    # Crop 
    cropped_tensor = input[...,pad_front:-pad_back, 
                            pad_top:-pad_bottom, 
                            pad_left:-pad_right]

    return cropped_tensor


def estimate_shape(coord):
    """Estimate array shape from coordinates.

    Shape is estimated by the different between maximum and minimum of
    coordinates in each axis.

    Args:
        coord (array): Coordinates.
    """
    ndim = coord.shape[-1]
    shape = [
        int(coord[..., i].max() - coord[..., i].min()) for i in range(ndim)
    ]

    return shape



def nufft_adjoint(input, coord, oshape=None, oversamp=1.25, width=4):
    """Adjoint non-uniform Fast Fourier Transform.

    Args:
        input (array): input Fourier domain array of shape
            (...) + coord.shape[:-1]. That is, the last dimensions
            of input must match the first dimensions of coord.
            The nufft_adjoint is applied on the last coord.ndim - 1 axes,
            and looped over the remaining axes.
        coord (array): Fourier domain coordinate array of shape (..., ndim).
            ndim determines the number of dimension to apply nufft adjoint.
            coord[..., i] should be scaled to have its range between
            -n_i // 2, and n_i // 2.
        oshape (tuple of ints): output shape of the form
            (..., n_{ndim - 1}, ..., n_1, n_0).
        oversamp (float): oversampling factor.
        width (float): interpolation kernel full-width in terms of
            oversampled grid.

    Returns:
        array: signal domain array with shape specified by oshape.

    See Also:
        :func:`sigpy.nufft.nufft`

    """
    ndim = coord.shape[-1]
    beta = math.pi * (((width / oversamp) * (oversamp - 0.5)) ** 2 - 0.8) ** 0.5
    if oshape is None:
        oshape = list(input.shape[: -coord.ndim + 1]) + estimate_shape(coord)
    else:
        oshape = list(oshape)

    os_shape = _get_oversamp_shape(oshape, ndim, oversamp)

    # Gridding
    coord = _scale_coord(coord, oshape, oversamp)
    
    # CUDA or C++ backend
    output = nufft_extension.ops.nufft_gridding(
        input, coord, torch.tensor(os_shape), float(width), float(beta)
    ) 

    # # C++ 
    # output = torch_nufft.adjoint(
    #    input, coord, torch.tensor(os_shape), float(width), float(beta)
    # ) #kernel="kaiser_bessel", width=width, param=beta
    
    # # sigpy
    # import sigpy as sp
    # output = sp.interp.gridding(
    #     input[None,:].cpu().numpy(), coord.cpu().numpy(), kernel="kaiser_bessel", width=width, param=beta, shape=os_shape
    # )
    # output = torch.tensor(output)
    # # print(f'Gridding shape: {output.shape} {os_shape} {coord.shape}')

    # IFFT
    dim = [d for d in range(-ndim, 0)]
    output = centered_ifft(output, dim=dim)

    # Crop
    output = _crop(output, oshape)
    
    # Apodize
    _apodize(output, ndim, oversamp, width, beta)

    return output


def toeplitz_psf(coord, shape, oversamp=1.25, width=4):
    """Toeplitz PSF for fast Normal non-uniform Fast Fourier Transform.

    While fast, this is more memory intensive.

    Args:
        coord (array): Fourier domain coordinate array of shape (..., ndim).
            ndim determines the number of dimension to apply nufft adjoint.
            coord[..., i] should be scaled to have its range between
            -n_i // 2, and n_i // 2.
        shape (tuple of ints): shape of the form
            (..., n_{ndim - 1}, ..., n_1, n_0).
            This is the shape of the input array of the forward nufft.
        oversamp (float): oversampling factor.
        width (float): interpolation kernel full-width in terms of
            oversampled grid.

    Returns:
        array: PSF to be used by the normal operator defined in
            `sigpy.linop.NUFFT`

    See Also:
        :func:`sigpy.linop.NUFFT`

    """
    xp = backend.get_array_module(coord)
    with backend.get_device(coord):
        ndim = coord.shape[-1]

        new_shape = _get_oversamp_shape(shape, ndim, 2)
        new_coord = _scale_coord(coord, new_shape, 2)

        idx = [slice(None)] * len(new_shape)
        for k in range(-1, -(ndim + 1), -1):
            idx[k] = new_shape[k] // 2

        d = xp.zeros(new_shape, dtype=xp.complex64)
        d[tuple(idx)] = 1

        psf = nufft(d, new_coord, oversamp, width)
        psf = nufft_adjoint(psf, new_coord, d.shape, oversamp, width)
        fft_axes = tuple(range(-1, -(ndim + 1), -1))
        psf = fft(psf, axes=fft_axes, norm=None) * (2**ndim)

        return psf



def _scale_coord(coord, shape, oversamp):
    ndim = coord.shape[-1]
    output = coord.clone()
    for i in range(-ndim, 0):
        scale = math.ceil(oversamp * shape[i]) / shape[i]
        shift = math.ceil(oversamp * shape[i]) // 2
        output[..., i] *= scale
        output[..., i] += shift

    return output


def _get_oversamp_shape(shape, ndim, oversamp):
    return list(shape)[:-ndim] + [math.ceil(oversamp * i) for i in shape[-ndim:]]


def _apodize(input, ndim, oversamp, width, beta):
    
    output = input
    for a in range(-ndim, 0):
        i = output.shape[a]
        os_i = math.ceil(oversamp * i)
        idx = torch.arange(i, device=output.device).to(output.dtype)

        # Calculate apodization
        apod = (
            beta**2 - (math.pi * width * (idx - i // 2) / os_i) ** 2
        ) ** 0.5
        apod /= torch.sinh(apod)
        output *= apod.reshape([i] + [1] * (-a - 1))

    return output



class NUFFT(torch.autograd.Function):
    @staticmethod
    def forward(ctx, coord, im, smaps):
        """

        :param coord: Tensor (total pts, ndim). need to be on gpu
        :param im: Tensor (xres, yres, zres). need to be on gpu
        :param smaps: Tensor (c, xres, yres, zres). can be on cpu
        :return: kdata, tensor of (c, total pts) on gpu
        """
        ctx.save_for_backward(coord, im, smaps)
        A = Nufft_op3D(smaps, coord)
        output = A.forward(im)

        return output

    @staticmethod
    def backward(ctx, grad_output):
        #print(f'grad_output shape {grad_output.shape}')
        coord, im, smaps = ctx.saved_tensors
        A = Nufft_op3D(smaps, coord)
        grad_input = A.backward_forward(im, grad_output)
        grad_input_im = A.adjoint(grad_output)
        
        return grad_input, grad_input_im, None


class NUFFTadjoint(torch.autograd.Function):
    @staticmethod
    def forward(ctx, coord, y, smaps):
        ctx.save_for_backward(coord, y, smaps)
        A = Nufft_op3D(smaps, coord)
        output = A.adjoint(y)
        return output

    @staticmethod
    def backward(ctx, grad_output):
        #print(f'grad_output shape {grad_output.shape}')
        coord, y, smaps = ctx.saved_tensors
        A = Nufft_op3D(smaps, coord)
        
        grad_input = A.backward_adjoint(y, grad_output)      # (klength, 2)
        grad_input_y = A.forward(grad_output)
        
        return grad_input, grad_input_y, None


class Nufft_op3D():
    def __init__(self, smaps: Tensor, coord: Tensor):
        self.torch_dtype = torch.float32
        self.torch_cpxdtype = torch.complex64

        self.smaps = smaps
        self.coord = coord

        # Shape of image 
        self.nx = smaps.shape[1]
        self.ny = smaps.shape[2]
        self.nz = smaps.shape[3]

        # Get Image shape
        self.image_shape = smaps.shape[1:]
        self.ncoils = smaps.shape[0]

        # Coordinates
        self.xx = torch.arange(self.nx, dtype=self.torch_dtype, device=smaps.device) - self.nx / 2.
        self.xy = torch.arange(self.ny, dtype=self.torch_dtype, device=smaps.device) - self.ny / 2.
        self.xz = torch.arange(self.nz, dtype=self.torch_dtype, device=smaps.device) - self.nz / 2.
        self.XX, self.XY, self.XZ = torch.meshgrid(self.xx, self.xy, self.xz)

    def forward(self, im: Tensor) -> Tensor:
        
        # Get kspace for each coil
        y = []
        for coil in range(self.ncoils):
            y.append(nufft(self.smaps[coil]*im, self.coord))
        y = torch.stack(y, dim=0)
        #print(f'forward: y shape {y.shape}')  # torch.Size([ncoils, total pts])
        return y

    def adjoint(self, y: Tensor)-> Tensor:
        # ff = nufft_adjoint(y[0], self.coord, oshape=self.image_shape)
        #print(f'adjoint: ff shape {ff.shape}')  # torch.Size([256, 256, 256])
        #print(f'smaps shape {self.smaps[0].shape}')  # torch.Size([1, 256, 256, 256])

        im = nufft_adjoint(y[0], self.coord, oshape=self.image_shape)*torch.conj(self.smaps[0])
        for coil in range(1,self.ncoils-1):
            im += nufft_adjoint(y[coil],self.coord, oshape=self.image_shape)*torch.conj(self.smaps[coil])
     
        return im

    def backward_forward(self, im, g):
        grad = torch.zeros(self.coord.shape, dtype=self.torch_dtype, device=im.device)
        vec_fx = torch.mul(self.XX, im)
        vec_fy = torch.mul(self.XY, im)
        vec_fz = torch.mul(self.XZ, im)

        # print(f'backward_forward: vec_fx shape {vec_fx.shape}')     # torch.Size([256, 256, 256])

        # CT 03/2023 implementation of Guanhua's paper. See original nufftbindings for Alban's method.
        # The results are the same.
        xrd = self.forward(vec_fx)
        grad[:, 0] = ((torch.conj(xrd.mul_(0 - 1j)).mul_(g)).real * 2).sum(axis=0)
        xrd = self.forward(vec_fy)
        grad[:, 1] = ((torch.conj(xrd.mul_(0 - 1j)).mul_(g)).real * 2).sum(axis=0)
        xrd = self.forward(vec_fz)
        grad[:, 2] = ((torch.conj(xrd.mul_(0 - 1j)).mul_(g)).real * 2).sum(axis=0)

        return grad

    def backward_adjoint(self, y, g):
        grad = torch.zeros(self.coord.shape, dtype=self.torch_dtype, device=y.device)

        vecx_grad_output = torch.mul(self.XX, g)
        vecy_grad_output = torch.mul(self.XY, g)
        vecz_grad_output = torch.mul(self.XZ, g)

        # CT 03/2023 implementation of Guanhua's paper. See original nufftbindings for Alban's method
        tmp = self.forward(vecx_grad_output)
        grad[:, 0] = ((tmp.mul_(torch.conj(y) * (0 - 1j))).real * 2).sum(axis=0)
        tmp = self.forward(vecy_grad_output)
        grad[:, 1] = ((tmp.mul_(torch.conj(y) * (0 - 1j))).real * 2).sum(axis=0)
        tmp = self.forward(vecz_grad_output)
        grad[:, 2] = ((tmp.mul_(torch.conj(y) * (0 - 1j))).real * 2).sum(axis=0)

        return grad




if __name__ == "__main__":
    # Test the nufft and nufft_adjoint functions with fake data
    print("Testing NUFFT and NUFFT Adjoint...")

    # Fake data
    N = 256
    image = torch.zeros((N,N,N)).to(torch.complex64)
    image[64:-64,64:-64,64:-64] = 1.0
    smaps = torch.ones((1,N,N,N),dtype=torch.complex64)

    # 3D Radial coordinates
    kr = torch.linspace(-N/2, N/2, 2*N+1, dtype=torch.float32)

    def sample_isotropic_directions_torch(n_points, device='cpu'):
        phi = torch.rand(n_points, device=device) * 2 * torch.pi  # Uniform in [0, 2π]
        cos_theta = torch.rand(n_points, device=device) * 2 - 1   # Uniform in [-1, 1]
        theta = torch.acos(cos_theta)                             # θ ∈ [0, π]

        x = torch.sin(theta) * torch.cos(phi)
        y = torch.sin(theta) * torch.sin(phi)
        z = torch.cos(theta)

        return torch.stack((x, y, z), dim=1)

    n_points = 20000
    direction = sample_isotropic_directions_torch(n_points)

    print(f'direction shape: {direction.shape}')
    print(f'kr shape: {kr.shape}')
    coord = direction[:, None, :] * kr[None,:, None]

    coord = coord.reshape(-1,3)  # Reshape to (Npts, 3)
    Npts = coord.shape[0]       

    dcf = torch.ones((Npts,), dtype=torch.float32)
    dcf = torch.sum(coord**2, dim=-1)

    kdata = torch.ones((Npts,)).to(torch.complex64)
    Ntensor = torch.tensor([N,N,N])

    import time
    start = time.time()
    #grid = nufft(image, coord)
    grid = NUFFT.apply(coord, image, smaps)
    print(f'Took {time.time()-start}')

    import time
    start = time.time()
    #out_image = nufft_adjoint(grid*dcf, coord, oshape=[N,N,N])
    out_image = NUFFTadjoint.apply(coord, grid*dcf, smaps)
    print(f'Took {time.time()-start}')
    
    image_numpy = out_image.abs().numpy()

    import matplotlib.pyplot as plt 
    plt.figure()
    plt.subplot(221)
    plt.imshow(image_numpy[N // 2])
    plt.subplot(222)
    plt.imshow(image_numpy[:,N // 2])
    plt.subplot(223)
    plt.imshow(image_numpy[:,:,N // 2])
    plt.subplot(224)
    plt.imshow(image_numpy[10])
    plt.show()

