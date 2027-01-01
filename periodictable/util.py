# This program is in the public domain
# Author: Paul Kienzle
"""
Helper functions
"""
from math import sqrt

def parse_uncertainty(s: str) -> tuple[float, float]|tuple[None, None]:
    """
    Given a floating point value plus uncertainty return the pair (val, unc).

    Format is val, val(unc), [nominal] or [low,high].

    The val(unc) form is like 23.0035(12), but also 23(1), 23.0(1.0), or
    maybe even 23(1.0). The uncertainty digits are aligned with the last
    digit of the value, so they can extend into the integer part, as in
    23.0(12) for 23.0 +/- 1.2. This parser does not handle exponential
    notation such as 1.032(4)E10

    The nominal form has zero uncertainty, as does a bare value.

    The [low,high] form is assumed to be a rectangular distribution of 1-sigma
    equivalent width (high-low)/sqrt(12).

    An empty string is returned as None,None rather than 0,inf.
    """
    if s == "": # missing
        # TODO: maybe 0 +/- inf ?
        return None, None

    # Parse [nominal] or [low,high]
    if s.startswith('['):
        s = s[1:-1]
        parts = s.split(',')
        if len(parts) > 1:
            low, high = float(parts[0]), float(parts[1])
            # Use equivalent 1-sigma width for a rectangular distribution
            return (high+low)/2, (high-low)/sqrt(12)
        else:
            return float(parts[0]), 0

    # Parse value(unc) with perhaps '#' at the end
    parts = s.split('(')
    if len(parts) > 1:
        # Split the value and uncertainty.
        value, unc = parts[0], parts[1].split(')')[0]
        # The uncertainty digits are aligned with the last digit of the
        # value, so scale them by the number of decimal places in the
        # value.  This also handles uncertainty digits extending into
        # the integer part, e.g. 23.0(12) is 23.0 +/- 1.2, whereas
        # building "0.00...0{unc}" would give 0.12 for that input.
        # An uncertainty with its own decimal point, e.g. 23.0(1.0),
        # is already in absolute units.
        if '.' not in unc:
            decimals = len(value.partition('.')[2])
            return float(value), int(unc)/10**decimals
        return float(value), float(unc)

    # Plain value with no uncertainty
    return float(s), 0

def cell_volume(a=None, b=None, c=None, alpha=None, beta=None, gamma=None) -> float:
    r"""
    Compute cell volume from lattice parameters.

    :Parameters:
        *a*, *b*, *c* : float | |Ang|
            Lattice spacings.  *a* is required.
            *b* and *c* default to *a*.
        *alpha*, *beta*, *gamma* : float | |deg|
            Lattice angles.  *alpha* defaults to 90\ |deg|.
            *beta* and *gamma* default to *alpha*.

    :Returns:
        *V* : float | |Ang^3|
            Cell volume

    :Raises:
        *TypeError* : missing lattice parameters or incompatible parameter types

        *ValueError* : lattice angles give a negative volume radicand

    The following formula works for all lattice types:

    .. math::

        V = a b c \sqrt{1 - \cos^2 \alpha - \cos^2 \beta - \cos^2 \gamma
                          + 2 \cos \alpha \cos \beta \cos \gamma}

    For numerical stability in highly skew or near-degenerate cells, this is
    evaluated in the equivalent factored form, with
    $s = (\alpha + \beta + \gamma)/2$:

    .. math::

        V = 2 a b c \sqrt{\sin s \sin(s-\alpha) \sin(s-\beta) \sin(s-\gamma)}
    """
    from math import fsum, radians, sin, sqrt
    if a is None:
        raise TypeError('missing lattice parameters')
    if b is None:
        b = a
    if c is None:
        c = a
    alpha = alpha if alpha is not None else 90
    beta = beta if beta is not None else alpha
    gamma = gamma if gamma is not None else alpha
    # Convert through the existing real-number protocol before unary minus:
    # unsigned NumPy scalars would otherwise wrap before fsum sees them.
    # Unlike float(), singleton fsum rejects numeric strings.
    alpha, beta, gamma = fsum((alpha,)), fsum((beta,)), fsum((gamma,))
    # Sum in degrees before conversion so exact planar relationships survive.
    # fsum also preserves small signed differences next to these boundaries.
    s = fsum((alpha, beta, gamma))/2
    # sin(s) = sin(180-s); use the complement near the upper boundary.
    if s > 90:
        s = fsum((360, -alpha, -beta, -gamma))/2
    sa = fsum((beta, gamma, -alpha))/2
    sb = fsum((alpha, gamma, -beta))/2
    sc = fsum((alpha, beta, -gamma))/2
    if alpha == beta == gamma == 90:
        # Orthogonal cells have an exact unit angular factor.
        angular = 1.0
    else:
        # Factor the Gram determinant to avoid cancellation for skew cells.
        angular = 2*sqrt(sin(radians(s))*sin(radians(sa))
                         *sin(radians(sb))*sin(radians(sc)))
    # Keep the dimensionless factor separate: 2*a can overflow needlessly.
    return a*b*c*angular
