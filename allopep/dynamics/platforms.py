"""OpenMM platform selection.

A platform can be present and still unusable: a CUDA build whose PTX is
newer than the installed driver raises only when a context is created. So
selection constructs a throwaway context instead of trusting the platform
list, and records which platform and device actually ran the simulation.
"""

from .models import PLATFORM_CHOICES

#: Fastest first. CPU always works, so it terminates the search.
_PREFERENCE = ('CUDA', 'OpenCL', 'CPU')

_PRECISION_PROPERTY = {'CUDA': 'Precision', 'OpenCL': 'Precision'}
_DEVICE_PROPERTY = {'CUDA': 'DeviceName', 'OpenCL': 'DeviceName'}


def platform_properties(name, precision):
    if name in _PRECISION_PROPERTY:
        return {_PRECISION_PROPERTY[name]: precision}
    return {}


def _probe(name, precision):
    """Build a one-particle context, returning the device name or raising."""
    import openmm as mm

    platform = mm.Platform.getPlatformByName(name)
    system = mm.System()
    system.addParticle(1.0)
    integrator = mm.VerletIntegrator(0.001)
    context = mm.Context(system, integrator, platform,
                         platform_properties(name, precision))
    try:
        device = ''
        if name in _DEVICE_PROPERTY:
            device = platform.getPropertyValue(
                context, _DEVICE_PROPERTY[name])
        return platform, device
    finally:
        del context


def select_platform(name='auto', precision='mixed'):
    """Return ``(platform, properties, device_name)`` for a usable platform.

    A named platform that fails is an error: silently dropping to the CPU
    would turn a requested GPU run into a month-long one.
    """
    if name not in PLATFORM_CHOICES:
        raise ValueError(
            f'platform must be one of {", ".join(PLATFORM_CHOICES)}')
    if name != 'auto':
        platform, device = _probe(name, precision)
        return platform, platform_properties(name, precision), device

    failures = []
    for candidate in _PREFERENCE:
        try:
            platform, device = _probe(candidate, precision)
        except Exception as exc:  # noqa: BLE001 - platform errors vary widely
            failures.append(f'{candidate}: {exc}')
            continue
        return (platform, platform_properties(candidate, precision), device)
    raise RuntimeError('No usable OpenMM platform; tried '
                       + '; '.join(failures))
