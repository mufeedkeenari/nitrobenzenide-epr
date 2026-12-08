"""Derivative CW-EPR for a nitrobenzenide multiplet in a high magnetic field."""

from itertools import product

import numpy as np
from scipy.special import wofz

FIELD_G_GHZ = 714.47735
SPINS = (1., .5, 1., 1., 1.5)
PROTON_PAIR = ((0., 0.), (1., -1.), (1., 0.), (1., 1.))
SUBSTATES = (((1., -1.), (1., 0.), (1., 1.)), ((.5, -.5), (.5, .5)),
             PROTON_PAIR, PROTON_PAIR, tuple((1.5, m) for m in (-1.5, -.5, .5, 1.5)))


def shifts(center, coupling, spin, magnetic):
    return -coupling * magnetic - coupling**2 * (spin * (spin + 1) - magnetic**2) / (2 * center)


def fourier_profile(parameters, k, first_field, length, count, step):
    """Factor the multiplet into nuclear contributions in Fourier space."""
    center, *couplings = parameters[:6]
    lorentzian = parameters[6:9]
    sigma = parameters[9]
    magnetic = np.arange(-1., 2.)
    nitrogen_shift = shifts(center, couplings[0], SPINS[0], magnetic)
    profile = np.exp((-lorentzian[:, None] - 1j * nitrogen_shift[:, None]) * k).mean(axis=0)
    for coupling, spin in zip(couplings[1:], SPINS[1:]):
        magnetic = np.arange(-spin, spin + 1)
        offset = shifts(center, coupling, spin, magnetic)
        phases = np.exp(-1j * offset[:, None] * k).mean(axis=0)
        profile *= (1 + 3 * phases) / 4 if spin == 1 else phases
    phase = np.exp(-1j * (center - first_field) * k - .5 * (sigma * k)**2)
    return np.fft.irfft(1j * k * phase * profile, n=length)[:count] / step


def field_profile(field, parameters):
    """Check the Fourier result by summing derivative Voigt lines in field space."""
    center, *couplings = parameters[:6]
    count = 5 if couplings[-1] else 4
    states = np.array(list(product(*SUBSTATES[:count])))
    spin, magnetic = states.transpose(2, 0, 1)
    locations = center + shifts(center, np.asarray(couplings[:count]), spin, magnetic).sum(axis=1)
    width = parameters[7 + magnetic[:, 0].astype(int)]
    sigma = parameters[9]
    pieces = []
    for block in np.array_split(field, max(1, (len(field) + 511) // 512)):
        delta = block[:, None] - locations
        if sigma < 1e-5:
            values = -2 * width * delta / (np.pi * (delta**2 + width**2)**2)
        else:
            z = (delta + 1j * width) / (np.sqrt(2) * sigma)
            values = (-2 * z * wofz(z)).real / (2 * np.sqrt(np.pi) * sigma**2)
        pieces.append(values.mean(axis=1))
    return np.concatenate(pieces)
