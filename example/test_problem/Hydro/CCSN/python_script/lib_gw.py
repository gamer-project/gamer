#!/usr/bin/env python3
"""
Library for gravitational wave emissions.
"""

__all__ = (
    "resampling",
    "calc_amplitude",
    "calc_strain",
    "calc_spectrum",
    "calc_spectrogram",
)

import numpy as np
import pycwt as wavelet
from scipy.fftpack import fft
from scipy.interpolate import interp1d
from scipy.signal import periodogram


# Physical constants
kpc2cm = 3.086e21  # kpc to cm



def resampling(time, data, fs = 8192.0, time_window = None):
    """
    Resample the given time-series data to the specified sampling frequency using linear interpolation.

    Parameters
    ----------
    time : array-like of float
        Time stamp of each data, in second.
    data : array-like of float
        Measurements at each time stamp.
    fs : float, optional
        Target sampling frequency, in Hz.
    time_window : array-like of float, optional
        Beginning and end of time window to keep, in second.

    Returns
    -------
    time_sample : numpy.ndarray
        Uniformly spaced time stamps after resampling, in seconds.
    data_sample : numpy.ndarray
        Interpolated data values corresponding to `time_sample`.
    """
    if len(time) != len(data):
        raise ValueError ("Mismatch between the length of time and data arrays.")

    if not np.all(np.diff(time) > 0.0):
        raise ValueError ("The time stamp must increase monotonically.")

    # Set the time window
    if time_window is None:
        time_window = [-np.inf, np.inf]
    else:
        time_window = list(time_window)

        if time_window[0] is None:
            time_window[0] = time[0]

        if time_window[1] is None:
            time_window[1] = time[-1]

    time_window[0] = max(time_window[0], time[ 0])
    time_window[1] = min(time_window[1], time[-1])

    # Generate the time stamp of new time-series data
    time_sample = np.arange(*time_window, 1.0 / fs)

    # Sample the data at the specified time stamp
    interp_func = interp1d(time, data)
    data_sample = interp_func(time_sample)

    return time_sample, data_sample


def calc_amplitude(Ixx, Ixy, Ixz, Iyy, Iyz, Izz, phi, theta):
    """
    Compute the GW amplitudes, A_plus and A_cross, from the second-order time derivative
    of the mass quadrupole moment in Cartesian coordinate.

    Parameters
    ----------
    Ixx : array-like of float
        xx component of the second-order time derivative of the mass quadrupole moment.
    Ixy : array-like of float
        xy component of the second-order time derivative of the mass quadrupole moment.
    Ixz : array-like of float
        xz component of the second-order time derivative of the mass quadrupole moment.
    Iyy : array-like of float
        yy component of the second-order time derivative of the mass quadrupole moment.
    Iyz : array-like of float
        yz component of the second-order time derivative of the mass quadrupole moment.
    Izz : array-like of float
        zz component of the second-order time derivative of the mass quadrupole moment.
    phi : float
        Azimuthal observation angle, in radians.
    theta : float
        Polar observation angle, in radians.

    Returns
    -------
    A_plus : numpy.ndarray
        Plus polarization of GW amplitude.
    A_cross : numpy.ndarray
        Cross polarization of GW amplitude.
    """
    # Convert the mass quadrupole moment from Cartesian coordinates to spherical coordinates
    sin_phi   = np.sin(phi)
    cos_phi   = np.cos(phi)
    sin_theta = np.sin(theta)
    cos_theta = np.cos(theta)

    Ipp = Ixx * sin_phi**2 + Iyy * cos_phi**2 - 2 * Ixy * sin_phi * cos_phi

    Itp = (Iyy - Ixx) * cos_theta * sin_phi * cos_phi \
        + Ixy * cos_theta * (cos_phi**2 - sin_phi**2) \
        + Ixz * sin_theta * sin_phi \
        - Iyz * sin_theta * cos_phi

    Itt = (Ixx * cos_phi**2 + Iyy * sin_phi**2 + 2 * Ixy * sin_phi * cos_phi) * cos_theta**2 \
        + Izz * sin_theta**2 \
        - 2 * (Ixz * cos_phi + Iyz * sin_phi) * sin_theta * cos_theta

    # Compute the plus and cross components of the amplitude
    A_plus  = Itt - Ipp
    A_cross = 2 * Itp

    return A_plus, A_cross


def calc_strain(A_plus, A_cross, dist = 10.0):
    """
    Compute the GW strain via

        h = sqrt( A_plus^2 + A_cross^2 ) / dist

    where we ignore the polarization response functions.

    Parameters
    ----------
    A_plus : array-like of float
        Plus-polarization amplitude, including the G/c^4 prefactor.
    A_cross : array-like of float
        Cross-polarization amplitude, including the G/c^4 prefactor.
    dist : float, optional
        Distance to the observer, in kpc.

    Returns
    -------
    strain : numpy.ndarray
        GW strain.
    """
    factor = 1.0 / (dist * kpc2cm)

    if A_plus is None:
        strain = factor * A_cross
    elif A_cross is None:
        strain = factor * A_plus
    else:
        strain = factor * np.hypot(A_plus, A_cross)

    return strain


def calc_spectrum(time, strain, fs = 8192.0, time_window = None,
                  detrend = "linear", **kwargs_periodogram):
    """
    Compute the amplitude spectral density (ASD) of the GW emissions using the periodogram method.

    Parameters
    ----------
    time : array-like of float
        Time stamp of each data, in second.
    strain : array-like of float
        Measurement of strain at each time stamp.
    fs : float, optional
        Target sampling frequency, in Hz.
    time_window : array-like of float, optional
        Beginning and end of time window to keep, in second.
    detrend : string, optional
        Method used for detrending the time-series data. See scipy.signal.periodogram().
    kwargs_periodogram : dict, optional
        Additional keyword arguments passed to scipy.signal.periodogram().

    Returns
    -------
    freq : numpy.ndarray
        Frequencies at which the amplitude spectral density is evaluated, in Hz.
    ASD : numpy.ndarray
        Amplitude spectral density corresponding to `freq`, in units of 1/sqrt(Hz).
    """
    # Re-sample the data
    _, strain = resampling(time, strain, fs = fs, time_window = time_window)

    # Compute the power spectral density (PSD) using scipy.periodogram
    # --> (1) note that the scaling must be "density"
    #     (2) the returned PSD is in unit of V^2 / Hz, where V denotes the unit of the data
    freq, Pxx = periodogram(strain, fs = fs, window = "hann", scaling = "density",
                            detrend = detrend, **kwargs_periodogram)

    # Compute the amplitude spectral density (ASD) via ASD = sqrt(PSD)
    # --> Note that `return_onesided` defaults to True in scipy.periodogram(),
    #     so the normalization factor 2 is already included.
    #
    #     The characteristic strain is sqrt(PSD * freq)
    ASD = np.sqrt(Pxx)

    return freq, ASD


def calc_spectrogram(time, strain, fs = 8192.0, time_window = None, **kwargs):
    """
    Compute the spectrogram of GW strains using the wavelet method.

    Parameters
    ----------
    time : array-like of float
        Time stamp of each data, in second.
    strain : array-like of float
        Measurement of strain at each time stamp.
    fs : float, optional
        Target sampling frequency, in Hz.
    time_window : array-like of float, optional
        Beginning and end of time window to keep, in second.
    kwargs : dict, optional
        Additional keyword arguments passed to wavelet.cwt().

    Returns
    -------
    time : numpy.ndarray
        Physical times at which the spectrogram is evaluated, in second.
    freq : numpy.ndarray
        Frequencies at which the spectrogram is evaluated, in Hz.
    spectrogram : numpy.ndarray
        Spectrogram corresponding to `time` and `freq`.

    Notes
    -----
    The wavelet coefficients returned by pycwt.wavelet.cwt() include a normalization factor
    proportional to sqrt(scales / dt). After the scale-dependent amplitude rectification,
    we multiply the coefficients by sqrt(dt) to remove the explicit sampling-interval
    dependence of this normalization factor.
    """
    # Re-sample the data
    time, strain = resampling(time, strain, fs = fs, time_window = time_window)

    # Create the mother wavelet, defaults to Morlet().
    mother = wavelet.Morlet(6)

    # Set the parameters passed to wavelet.cwt()
    dt = 1.0 / fs

    s0_fac = kwargs.get("s0_fac", 2.0)
    dj     = kwargs.get("dj", 0.01)    # number of sub-octaves per octaves
    J_fac  = kwargs.get("J_fac", 7.0)  # J_fac-th powers of two with dj sub-octaves
    s0     = s0_fac * dt               # smallest scale of the wavelet
    J      = J_fac / dj

    # Compute the spectrum
    # --> The returned fft is already normalized by sqrt(N), where N is the number of data
    wave, scales, freq, coi, fft, fftfreq = wavelet.cwt(strain, dt, dj, s0, J, mother)

    # Apply the scale-dependent amplitude rectification according to Liu+ (2007)
    spectrogram = np.abs(wave) / np.sqrt(scales[:, None])

    # The normalization factor in pycwt.wavelet.cwt() contains sqrt(scales / dt).
    # Multiplying by sqrt(dt) therefore removes the explicit sampling-interval
    # dependence of this factor.
    spectrogram *= np.sqrt(dt)

    return time, freq, spectrogram
