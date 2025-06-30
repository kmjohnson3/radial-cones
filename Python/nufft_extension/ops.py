import torch
from torch import Tensor

__all__ = ["nufft_gridding", "nufft_interpolation"]

# @torch.library.register_fake("nufft_extension::nufft_interpolation")
# def _(input, coords, width, beta):
#  os_shape = coords.shape[:-1]
#  return torch.empty(os_shape, dtype=input.dtype, device=input.device)

def nufft_gridding(input: Tensor, coord: Tensor, os_shape: Tensor, width: float, beta: float) -> Tensor:
    """Performs a * b + c in an efficient fused kernel"""
    return torch.ops.nufft_extension.nufft_gridding.default(input, coord, os_shape, width, beta)

def nufft_interpolation(input: Tensor, coords: Tensor, width: float, beta: float) -> Tensor:
    """Performs a * b + c in an efficient fused kernel"""
    return torch.ops.nufft_extension.nufft_interpolation.default(input, coords, width, beta)
