from periodictable.util import parse_uncertainty

def test_parse_uncertainty():
    # Documented forms
    assert parse_uncertainty("23.0035(12)") == (23.0035, 0.0012)
    assert parse_uncertainty("23(1)") == (23.0, 1.0)
    assert parse_uncertainty("23.0(1.0)") == (23.0, 1.0)
    assert parse_uncertainty("23(1.0)") == (23.0, 1.0)
    assert parse_uncertainty("39.95(16)") == (39.95, 0.16)

    # Uncertainty digits are aligned with the last digit of the value,
    # so they can extend into the integer part: 23.0(12) is 23.0 +/- 1.2,
    # not 23.0 +/- 0.12.  The 18.7(28) form appears in the neutron
    # scattering length history recorded in periodictable/nsf.py.
    assert parse_uncertainty("23.0(12)") == (23.0, 1.2)
    assert parse_uncertainty("23.00(123)") == (23.0, 1.23)
    assert parse_uncertainty("18.7(28)") == (18.7, 2.8)
    assert parse_uncertainty("-18.7(28)") == (-18.7, 2.8)
