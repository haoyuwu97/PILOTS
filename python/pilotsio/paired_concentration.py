"""Volume-weighted spatial contrasts of two time-averaged concentration fields."""
from collections.abc import Mapping, Sequence

import numpy as np

from .frames import _token


def _positive_geometry(values):
    v = np.asarray(values)
    if (v.ndim != 1 or not v.size or v.dtype.kind not in 'iuf' or v.dtype.itemsize > 8
            or not np.isfinite(v).all() or (v <= 0).any()):
        raise ValueError('cell_volumes must contain finite, positive cell volumes')
    return v.astype(float)


def _region_cells(indices, size):
    a = np.asarray(indices)
    if (a.ndim != 1 or not a.size or a.dtype.kind not in 'iu'
            or (a < 0).any() or (a >= size).any() or len(np.unique(a)) != len(a)):
        raise ValueError('each region needs distinct integer cell indices inside the common grid')
    return a.astype(np.intp)


def paired_log_contrast(concentration, *, cell_volumes, reference_cells, sample_cells,
                        concentration_unit, volume_unit, history_id):
    """Compare average log-products in two disjoint regions of one sampled history.

    concentration maps two species names to synchronous, finite, nonnegative
    cell-average concentrations (observations, cells). Both channels must use
    concentration_unit and the same registered fixed-volume cells. Observations
    have equal weight. A numerical zero denotes an observed absence. Missing
    observations must be removed jointly before calling. Each species is first
    averaged over every observation, including zeros. The region then averages
    the sum of the two cell log-means with physical cell volume as weight.
    The returned contrast is reference minus sample and is independent of a
    common concentration-unit conversion. Individual log-products are relative
    to one unit of the declared concentration for each species. A cell with
    zero support in either channel makes its region value and the contrast
    undefined. Simultaneous support is reported separately for each cell.
    """
    if concentration_unit not in ('mol/m3', 'mol/L', 'mmol/L', 'sites/nm3', 'sites/angstrom3'):
        raise ValueError('unsupported common concentration unit')
    if volume_unit not in ('m3', 'nm3', 'angstrom3'):
        raise ValueError('unsupported cell volume unit')
    _token(history_id, 'history ID')
    if not isinstance(concentration, Mapping) or len(concentration) != 2:
        raise ValueError('supply exactly two named concentration channels')
    species = [_token(name, 'species name') for name in concentration]
    volume = _positive_geometry(cell_volumes)
    reference = _region_cells(reference_cells, len(volume))
    sample = _region_cells(sample_cells, len(volume))
    if np.intersect1d(reference, sample).size:
        raise ValueError('reference and sample regions must be disjoint')

    channels = []
    for name in species:
        a = np.asarray(concentration[name])
        if (a.ndim != 2 or not a.shape[0] or a.shape[1] != len(volume)
                or a.dtype.kind not in 'iuf' or a.dtype.itemsize > 8
                or not np.isfinite(a).all() or (a < 0).any()):
            raise ValueError('each species needs nonnegative finite concentrations on the shared grid')
        channels.append(a.astype(float, copy=False))
    if channels[0].shape != channels[1].shape:
        raise ValueError('the two channels must have the same observations and cells')

    seen = np.stack([np.count_nonzero(a, axis=0) for a in channels])
    supported = (seen > 0).all(axis=0)
    simultaneous = np.sum((channels[0] > 0) & (channels[1] > 0), axis=0)
    log_product = np.zeros(len(volume))
    for a in channels:
        observed = a[:, supported]
        peak = observed.max(axis=0)
        # Work relative to a nonzero scale to avoid overflow and subnormal means.
        log_product[supported] += np.log(peak) + np.log((observed / peak).mean(axis=0))

    def summarize(cells):
        weights = volume[cells] / volume[cells].max()
        weights /= weights.sum()
        valid = supported[cells]
        value = float(weights @ log_product[cells]) if valid.all() else None
        return dict(cells=cells.tolist(), supported_cells=int(valid.sum()),
                    supported_volume_fraction=float(weights[valid].sum()),
                    mean_log_product=value)

    ref = summarize(reference)
    target = summarize(sample)
    value = None
    if ref['mean_log_product'] is not None and target['mean_log_product'] is not None:
        value = ref['mean_log_product'] - target['mean_log_product']
    return dict(schema='pilotsio.paired_log_contrast.v1', history_id=history_id,
                species=species, concentration_unit=concentration_unit, volume_unit=volume_unit,
                observation_count=channels[0].shape[0], positive_observations=dict(zip(species, seen.tolist())),
                simultaneous_positive_observations=simultaneous.tolist(), reference=ref, sample=target,
                reference_minus_sample=value)


def paired_profile_covariance(blocks, *, species, cells, concentration_unit, history_id):
    """Accumulate the spatial covariance of two synchronous concentration profiles.

    Each nonempty block yields ordered (integer step, {name: profile}) pairs
    from one history. Every profile follows the supplied cell order; each
    complete observed frame carries equal weight. Step values must increase
    across block boundaries. Input gaps do not create interpolated frames.
    The population covariance uses N as its denominator. Its within term
    pools centered block sums divided by N, and its between term weights
    block means by frame counts. Features are species-major, then cell-major.
    The stream is consumed once. Arrays have fixed size O((2*cells)**2)
    independently of the lengths and number of blocks.
    """
    from hashlib import sha256
    from numbers import Integral

    if concentration_unit not in ('mol/m3', 'mol/L', 'mmol/L', 'sites/nm3', 'sites/angstrom3'):
        raise ValueError('unsupported common concentration unit')
    _token(history_id, 'history ID')
    if any(not isinstance(seq, Sequence) or isinstance(seq, (str, bytes)) for seq in (species, cells)):
        raise ValueError('supply ordered sequences of species and cell names')
    names = [_token(x, 'species name') for x in species]
    labels = [_token(x, 'cell name') for x in cells]
    required = set(names)
    if len(names) != 2 or len(required) != 2:
        raise ValueError('supply two different species names')
    if not labels or len(set(labels)) != len(labels):
        raise ValueError('supply distinct cell names')

    size = 2 * len(labels)
    mean = np.zeros(size)
    within = np.zeros((size, size))
    between = np.zeros_like(within)
    first = last = None
    count = block_count = 0
    schedule = sha256()

    # Weighted outer products of shifts are symmetric and positive semidefinite.
    # Keeping the between term separately also retains very small within noise.
    with np.errstate(over='raise', invalid='raise'):
        for block in blocks:
            n = 0
            block_mean = np.zeros(size)
            for step, concentrations in block:
                if isinstance(step, bool) or not isinstance(step, Integral):
                    raise ValueError('frame steps must be integers')
                step = int(step)
                if last is not None and step <= last:
                    raise ValueError('frame steps must strictly increase across the full history')
                if not isinstance(concentrations, Mapping) or set(concentrations) != required:
                    raise ValueError('each frame needs exactly the same two named species')
                channels = []
                for name in names:
                    data = np.asarray(concentrations[name])
                    if (data.shape != (len(labels),) or data.dtype.kind not in 'iuf'
                            or data.dtype.itemsize > 8 or not np.isfinite(data).all() or (data < 0).any()):
                        raise ValueError('supply a finite nonnegative concentration per cell')
                    channels.append(data.astype(float, copy=False))
                x = np.concatenate(channels)
                if n:
                    delta = x - block_mean
                    within += np.outer(delta*(n/(n+1)), delta)
                    block_mean += delta/(n+1)
                else:
                    block_mean[:] = x
                n += 1
                if first is None:
                    first = step
                last = step
                schedule.update(f'{step}\n'.encode('ascii'))
            if n == 0:
                raise ValueError('empty temporal block')
            schedule.update(b'\n')
            if count:
                delta = block_mean - mean
                between += np.outer(delta*(count*(n/(count+n))), delta)
                mean += delta*(n/(count+n))
            else:
                mean[:] = block_mean
            count += n
            block_count += 1

        if not count:
            raise ValueError('no paired observations')
        within /= count
        between /= count
        total = within + between
    return dict(schema='pilotsio.paired_profile_covariance.v1', history_id=history_id,
                species=names, cells=labels, concentration_unit=concentration_unit,
                observation_count=count, block_count=block_count, first_step=first,
                last_step=last, step_and_block_sha256=schedule.hexdigest(),
                mean=mean.tolist(), within=within.tolist(), between=between.tolist(),
                covariance=total.tolist())
