import doctest
import pytest, math
import numpy
from aosat._array import np
from aosat import util
from aosat import aosat_cfg
import os

from astropy import units
import pdb

def test_util_doctests():
    result = doctest.testmod(util, optionflags=doctest.ELLIPSIS)
    assert result.failed == 0
    assert result.attempted > 0


def test_rv():
    a=np.random.randn(100)
    b=(0.,0.,0.)
    for i in range(100):
        b = util.rolling_variance(b,a[i])
    assert b[0] == 100
    assert math.isclose(b[1],a.mean())
    assert math.isclose(b[2]/b[0], a.var())

def test_zernike():
    x,y = np.mgrid[-256:256,-256:256]
    r=(x**2+y**2)**0.5
    tm = (r<=255)*1.0
    zb = util.zernike_basis(10,512,tm)
    s = np.array([zb[i]*i/1e1 for i in range(10)]).sum(axis=0)
    v=util.basis_expand(s,zb,tm)
    assert not any(np.abs(v-np.arange(10)/1e1)>3e-3)


@pytest.mark.parametrize("aosat_gpu", [False, True])
@pytest.mark.parametrize("poppy_backend", ["numpy", "cupy", "legacy"])
def test_zernike_basis_backend_conversion(monkeypatch, aosat_gpu, poppy_backend):
    class DeviceArray(numpy.ndarray):
        __module__ = "cupy"

    class DeviceBackend:
        @staticmethod
        def asarray(value):
            return numpy.asarray(value).view(DeviceArray)

        @staticmethod
        def asnumpy(value):
            return numpy.asarray(value)

    device = DeviceBackend()
    monkeypatch.setattr(util, "np", device if aosat_gpu else numpy)
    if poppy_backend == "legacy":
        monkeypatch.delattr(util.zernike, "xp", raising=False)
    else:
        monkeypatch.setattr(util.zernike, "xp",
                            device if poppy_backend == "cupy" else numpy,
                            raising=False)

    def arbitrary_basis(aperture, nterms, outside):
        assert isinstance(aperture, DeviceArray) == (poppy_backend == "cupy")
        numpy.testing.assert_array_equal(aperture, numpy.arange(36).reshape(6, 6)[1:5, 1:5])
        assert (nterms, outside) == (2, 0.0)
        basis = numpy.stack([numpy.asarray(aperture)] * nterms)
        return device.asarray(basis) if poppy_backend == "cupy" else basis

    monkeypatch.setattr(util.zernike, "arbitrary_basis", arbitrary_basis)
    aperture = numpy.arange(36).reshape(6, 6)
    if aosat_gpu:
        aperture = device.asarray(aperture)
    basis = util.zernike_basis(2, 4, aperture)
    assert isinstance(basis, DeviceArray) == aosat_gpu
    numpy.testing.assert_array_equal(basis[0], numpy.arange(36).reshape(6, 6)[1:5, 1:5])


def test_apodize():
    mask=np.zeros((5,5))
    mask[1:4,1:4]=1.0
    outmask = np.array([[0.        , 0.        , 0.        , 0.        , 0.        ],
                        [0.        , 0.06250295, 0.06250295, 0.06250295, 0.        ],
                        [0.        , 0.06250295, 1.        , 0.06250295, 0.        ],
                        [0.        , 0.06250295, 0.06250295, 0.06250295, 0.        ],
                        [0.        , 0.        , 0.        , 0.        , 0.        ]])
    assert(np.abs(util.apodize_mask(mask,steps=1)-outmask).sum()<1e-8)
