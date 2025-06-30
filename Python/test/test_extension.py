import torch
from torch.testing._internal.common_utils import TestCase
from torch.testing._internal.optests import opcheck
import unittest
import nufft_extension
from torch import Tensor
from typing import Tuple
import torch.nn.functional as F


class TestGridding(TestCase):

    def _gendata(self, device):
        #coord = 8*torch.ones((60,3), dtype=torch.float32, requires_grad=False, device=device)
        coord = 8 + (torch.rand((60,3), dtype=torch.float32, requires_grad=False, device=device)-0.5)*16
        kdata = torch.ones((60,), dtype=torch.complex64, requires_grad=False, device=device)
        kdata[0] = 5.0j
        image = torch.ones((16,16,16), dtype=torch.complex64, device=device)
        N = torch.tensor([16,16,16], dtype=torch.int64, device=device)

        return coord, kdata, image, N

    def _test_op(self, device):
        coord, kdata, image, N = self._gendata(device)
        width = 5
        beta = 9

        a = nufft_extension.ops.nufft_gridding(kdata, coord, N, width, beta)

    def test_correctness_cpu(self):
        self._test_op("cpu")

    @unittest.skipIf(not torch.cuda.is_available(), "requires cuda")
    def test_agreement(self):
        coord, kdata, image, N = self._gendata('cpu')
        width = 5
        beta = 9
        a_cpu = nufft_extension.ops.nufft_gridding(kdata, coord, N, width, beta)
        print(a_cpu[8,5:12,5:12])

        coord = coord.to('cuda')
        kdata = kdata.to('cuda')
        N = N.to('cuda')
        image = image.to('cuda')
        a_gpu = nufft_extension.ops.nufft_gridding(kdata, coord, N, width, beta)
        print(a_gpu[8,5:12,5:12])
        a_gpu = a_gpu.cpu()
        self.assertTrue(torch.allclose(a_cpu, a_gpu, atol=1e-6, rtol=1e-6))

    @unittest.skipIf(not torch.cuda.is_available(), "requires cuda")
    def test_correctness_cuda(self):
        self._test_op("cuda")

class TestInterpolation(TestCase):

    def _gendata(self, device):
        #coord = 8*torch.ones((60,3), dtype=torch.float32, requires_grad=False, device=device)
        coord = 8 + (torch.rand((60,3), dtype=torch.float32, requires_grad=False, device=device)-0.5)*16
        kdata = torch.ones((60,), dtype=torch.complex64, requires_grad=False, device=device)
        kdata[0] = 5.0j
        image = torch.ones((16,16,16), dtype=torch.complex64, device=device)
        N = torch.tensor([16,16,16], dtype=torch.int64, device=device)

        return coord, kdata, image, N

    def _test_op(self, device):
        coord, kdata, image, N = self._gendata(device)
        width = 5
        beta = 9

        a = nufft_extension.ops.nufft_interpolation(image, coord, width, beta)

    def test_correctness_cpu(self):
        self._test_op("cpu")
    
    @unittest.skipIf(not torch.cuda.is_available(), "requires cuda")
    def test_agreement(self):
        coord, kdata, image, N = self._gendata('cpu')
        width = 5
        beta = 9

        a_cpu = nufft_extension.ops.nufft_interpolation(image, coord, width, beta)
        
        coord = coord.to('cuda')
        kdata = kdata.to('cuda')
        N = N.to('cuda')
        image = image.to('cuda')
        a_gpu = nufft_extension.ops.nufft_interpolation(image, coord, width, beta)
        a_gpu = a_gpu.cpu()
        self.assertTrue(torch.allclose(a_cpu, a_gpu, atol=1e-6, rtol=1e-6))


    @unittest.skipIf(not torch.cuda.is_available(), "requires cuda")
    def test_correctness_cuda(self):
        self._test_op("cuda")


if __name__ == "__main__":
    unittest.main()