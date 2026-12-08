import doctest

from aosat import aosat_cfg


def test_configuration_doctests():
    result = doctest.testmod(aosat_cfg, optionflags=doctest.ELLIPSIS)
    assert result.failed == 0
    assert result.attempted > 0
