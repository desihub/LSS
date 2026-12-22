"""Photometric property splits for subsampled clustering catalogs."""

import re

import numpy as np


_CUT = re.compile(
    r"^prop-(color|rw1|lum)-(lo|hi)-p(\d+(?:\.\d+)?)-dz(\d+(?:\.\d+)?)$"
)
_CUT_RANGE = re.compile(
    r"^prop-(color|rw1|lum)-p(\d+(?:\.\d+)?)to(\d+(?:\.\d+)?)"
    r"-dz(\d+(?:\.\d+)?)$"
)
_CUT_RANGE_NAMED = re.compile(
    r"^prop-(color|rw1|lum)-range-p(\d+(?:\.\d+)?)to(\d+(?:\.\d+)?)"
    r"-dz(\d+(?:\.\d+)?)$"
)
_CUT_RANGE_SEPARATE = re.compile(
    r"^prop-(color|rw1|lum)-p(\d+(?:\.\d+)?)"
    r"-p(\d+(?:\.\d+)?)?-dz(\d+(?:\.\d+)?)$"
)

_BANDS = {
    'BGS': {'color': ('R', 'G'), 'rw1': ('W1', 'R'), 'lum': ('R',)},
    'LRG': {'color': ('Z', 'R'), 'rw1': ('W1', 'R'), 'lum': ('Z',)},
    'ELG': {'color': ('R', 'G'), 'rw1': ('W1', 'R'), 'lum': ('G',)},
    'QSO': {'color': ('W1', 'R'), 'rw1': ('W1', 'R'), 'lum': ('R',)},
}


def parse_cut(ccut):
    """Parse single-sided or ranged property cuts.

    Single-sided: prop-<property>-<lo|hi>-p<percentile>-dz<width>.
    Range: prop-<property>-p<low>to<high>-dz<width>.
    """
    match = _CUT.fullmatch(ccut)
    if match is not None:
        prop, half, percentile, dz = match.groups()
        percentile, dz = float(percentile), float(dz)
        if not 0 < percentile < 100 or not np.isfinite(dz) or dz <= 0:
            raise ValueError('property percentile must be between 0 and 100 and dz must be positive')
        return prop, half, percentile, dz

    match = _CUT_RANGE.fullmatch(ccut) or _CUT_RANGE_NAMED.fullmatch(ccut)
    if match is not None:
        prop, low, high, dz = match.groups()
        low, high, dz = float(low), float(high), float(dz)
        if not 0 <= low < high <= 100 or not np.isfinite(dz) or dz <= 0:
            raise ValueError('property percentile range must satisfy 0 <= low < high <= 100 and dz must be positive')
        return prop, 'range', low, high, dz

    match = _CUT_RANGE_SEPARATE.fullmatch(ccut)
    if match is not None:
        prop, low, high, dz = match.groups()
        if high is None:
            raise ValueError('invalid property cut: ' + ccut)
        low, high, dz = float(low), float(high), float(dz)
        if not 0 <= low < high <= 100 or not np.isfinite(dz) or dz <= 0:
            raise ValueError('property percentile range must satisfy 0 <= low < high <= 100 and dz must be positive')
        return prop, 'range', low, high, dz

    raise ValueError('invalid property cut: ' + ccut)


def property_values(data, tracer, prop):
    """Return extinction-corrected flux ratios or minus apparent magnitude."""
    try:
        bands = _BANDS[tracer[:3]][prop]
    except KeyError as exc:
        raise ValueError('unsupported tracer or property: ' + tracer + ', ' + prop) from exc
    with np.errstate(divide='ignore', invalid='ignore'):
        flux = [np.asarray(data['FLUX_' + band], dtype='f8') /
                np.asarray(data['MW_TRANSMISSION_' + band], dtype='f8')
                for band in bands]
        if prop == 'lum':
            value = 2.5 * np.log10(flux[0]) - 22.5
            valid = np.isfinite(value)
        else:
            value = flux[0] / flux[1]
            valid = np.isfinite(value) & np.isfinite(flux[0]) & np.isfinite(flux[1]) & (flux[1] > 0)
    return value, valid


def photometric_regions(data):
    """Return N, SnotDES, DES indices using the same footprint as mkclusran."""
    import healpy as hp
    from regressis import footprint

    photsys = np.asarray(data['PHOTSYS']).astype('U')
    if np.any(~np.isin(photsys, ['N', 'S'])):
        raise ValueError('PHOTSYS must be N or S for property splits')
    foot = footprint.DR9Footprint(256, mask_lmc=False, clear_south=True,
                                 mask_around_des=False, cut_desi=False)
    _, _, des = foot.get_imaging_surveys()
    pix = hp.ang2pix(256, np.radians(90 - data['DEC']),
                     np.radians(data['RA']), nest=True)
    south = photsys == 'S'
    return np.where(~south, 0, np.where(des[pix], 2, 1))


def select_property(data, parent, tracer, ccut, regions, zmin, zmax):
    """Select a property percentile or percentile range per z slice and region.

    Weighted percentiles are determined from parent clustering objects.
    Full-catalog objects use the resulting thresholds; matched parent objects
    retain their exact weighted-rank labels, including ties at thresholds.
    """
    parsed = parse_cut(ccut)
    prop, mode = parsed[:2]
    if mode == 'range':
        _, _, low_percentile, high_percentile, dz = parsed
    else:
        _, half, percentile, dz = parsed
    if not np.isfinite(zmin) or not np.isfinite(zmax) or zmax <= zmin:
        raise ValueError('invalid tracer redshift range')
    nbins = int(np.ceil((zmax - zmin) / dz))
    if nbins > 1000000:
        raise ValueError('property redshift width produces more than 1000000 bins')
    regions = np.asarray(regions)
    if regions.shape != (len(data),) or np.any(~np.isin(regions, [0, 1, 2])):
        raise ValueError('invalid imaging regions')

    ids = np.asarray(data['TARGETID'])
    pids = np.asarray(parent['TARGETID'])
    if not len(ids) or not len(pids):
        raise ValueError('full and parent clustering catalogs must not be empty')
    order = np.argsort(ids)
    if np.any(ids[order][1:] == ids[order][:-1]) or len(np.unique(pids)) != len(pids):
        raise ValueError('TARGETID must be unique in the full and parent clustering catalogs')
    matches = np.searchsorted(ids, pids, sorter=order)
    if np.any(matches == len(ids)) or np.any(ids[order[matches.clip(max=len(ids) - 1)]] != pids):
        raise ValueError('parent clustering TARGETIDs are missing from the full catalog')
    indices = order[matches]

    value, valid = property_values(data, tracer, prop)
    zcol = 'Z' if 'Z' in data.dtype.names else 'Z_not4clus'
    z = np.asarray(data[zcol], dtype='f8')
    if not np.all(np.isclose(z[indices], parent['Z'], rtol=1e-6, atol=1e-8)):
        raise ValueError('parent clustering and full catalog redshifts do not match')
    in_range = np.isfinite(z) & (z >= zmin) & (z < zmax)
    valid &= in_range
    bins = np.zeros(len(data), dtype=np.int64)
    bins[valid] = np.floor((z[valid] - zmin) / dz + 1e-9).astype(np.int64)
    bins[valid] = np.minimum(bins[valid], nbins - 1)
    parent_z = np.asarray(parent['Z'], dtype='f8')
    parent_in_range = (parent_z >= zmin) & (parent_z < zmax)
    parent_bins = np.zeros(len(parent), dtype=np.int64)
    parent_bins[parent_in_range] = np.minimum(
        np.floor((parent_z[parent_in_range] - zmin) / dz + 1e-9).astype(np.int64),
        nbins - 1)
    if np.any((in_range[indices] != parent_in_range) |
              (valid[indices] & (bins[indices] != parent_bins))):
        raise ValueError('parent and full catalog redshifts fall in different split bins')

    weights = np.asarray(parent['WEIGHT'], dtype='f8')
    if np.any(~np.isfinite(weights) | (weights <= 0)):
        raise ValueError('parent clustering weights must be finite and positive')
    good = valid[indices]
    if not np.any(good):
        raise ValueError('no valid parent objects for property split')
    parent_rows = np.flatnonzero(good)
    full_rows = indices[parent_rows]
    rank = np.lexsort((ids[full_rows], value[full_rows],
                       bins[full_rows], regions[full_rows]))
    parent_rows, full_rows = parent_rows[rank], full_rows[rank]
    keys = regions[full_rows] * nbins + bins[full_rows]
    starts = np.r_[0, np.flatnonzero(np.diff(keys)) + 1]
    ends = np.r_[starts[1:], len(keys)]
    if mode == 'range':
        lower_thresholds = np.full(3 * nbins, np.nan)
        upper_thresholds = np.full(3 * nbins, np.nan)
        parent_range = np.zeros(len(parent), dtype=bool)
    else:
        thresholds = np.full(3 * nbins, np.nan)
        parent_hi = np.zeros(len(parent), dtype=bool)
    for start, end in zip(starts, ends):
        cumulative = np.cumsum(weights[parent_rows[start:end]])
        if mode == 'range':
            lower_upper = cumulative > low_percentile / 100 * cumulative[-1]
            upper_upper = cumulative > high_percentile / 100 * cumulative[-1]
            parent_range[parent_rows[start:end]] = (
                lower_upper & ~upper_upper
            )
            lower_thresholds[keys[start]] = value[
                full_rows[start:end][np.flatnonzero(lower_upper)[0]]
            ]
            upper_thresholds[keys[start]] = value[
                full_rows[start:end][np.flatnonzero(upper_upper)[0]]
            ]
        else:
            upper = cumulative > percentile / 100 * cumulative[-1]
            parent_hi[parent_rows[start:end]] = upper
            thresholds[keys[start]] = value[
                full_rows[start:end][np.flatnonzero(upper)[0]]
            ]

    if mode == 'range':
        lower_cut = lower_thresholds[regions * nbins + bins]
        upper_cut = upper_thresholds[regions * nbins + bins]
        selected = valid & np.isfinite(lower_cut) & np.isfinite(upper_cut)
        selected &= (value >= lower_cut) & (value <= upper_cut)
        selected[indices] = good & parent_range
    else:
        cut = thresholds[regions * nbins + bins]
        selected = valid & np.isfinite(cut)
        selected &= value > cut if half == 'hi' else value <= cut
        selected[indices] = good & (parent_hi if half == 'hi' else ~parent_hi)
    return selected
