#!/usr/bin/env python
# coding: utf-8

"""
Note
----
The script can be called with multiple processes as (e.g. on 2 nodes, 64 threads for each):
```
srun -n 2 python xirunpc.py --nthreads 64 ...
```
Privilege nthreads over MPI processes.
"""

import os
import argparse
import logging

import numpy as np

from astropy.table import Table, vstack
from matplotlib import pyplot as plt

from pycorr import TwoPointCorrelationFunction, TwoPointEstimator, KMeansSubsampler, utils, setup_logging

from LSS.common_tools import calculate_density_realizations
from LSS.tabulated_cosmo import TabulatedDESI
import LSS.cosmodesi_io_tools as io
import sys


logger = logging.getLogger('xirunpc')


def compute_angular_weights(nthreads=8, gpu=False, dtype='f8', tracer='ELG', tracer2=None, mpicomm=None, mpiroot=None,nreal=129, **kwargs):
    logger.info('Computing angular weights')
    autocorr = tracer2 is None
    catalog_kwargs = kwargs

    fibered_data_positions1, fibered_data_weights1, fibered_data_positions2, fibered_data_weights2 = None, None, None, None
    parent_data_positions1, parent_data_weights1, parent_data_positions2, parent_data_weights2 = None, None, None, None
    parent_randoms_positions1, parent_randoms_weights1, parent_randoms_positions2, parent_randoms_weights2 = None, None, None, None

    if mpicomm is None or mpicomm.rank == mpiroot:

        fibered_data = io.read_full_positions_weights(name='data', fibered=True, tracer=tracer, **catalog_kwargs)
        parent_data, parent_randoms = io.read_full_positions_weights(name=['data', 'randoms'], fibered=False, tracer=tracer, **catalog_kwargs)
        fibered_data_positions1, fibered_data_weights1 = io.concatenate_data_randoms(fibered_data)
        (parent_data_positions1, parent_data_weights1), (parent_randoms_positions1, parent_randoms_weights1) = io.concatenate_data_randoms(parent_data, parent_randoms, **catalog_kwargs)
        if not autocorr:
            fibered_data = io.read_full_positions_weights(name='data', fibered=True, tracer=tracer2, **catalog_kwargs)
            parent_data, parent_randoms = io.read_full_positions_weights(name=['data', 'randoms'], fibered=False, tracer=tracer2, **catalog_kwargs)
            fibered_data_positions2, fibered_data_weights2 = io.concatenate_data_randoms(fibered_data)
            (parent_data_positions2, parent_data_weights2), (parent_randoms_positions2, parent_randoms_weights2) = io.concatenate_data_randoms(parent_data, parent_randoms, **catalog_kwargs)

    tedges = np.logspace(-4., 0.5, 41)
    # First D1D2_parent/D1D2_PIP angular weight
    wangD1D2 = TwoPointCorrelationFunction('theta', tedges, data_positions1=fibered_data_positions1, data_weights1=fibered_data_weights1,
                                            data_positions2=fibered_data_positions2, data_weights2=fibered_data_weights2,
                                            randoms_positions1=parent_data_positions1, randoms_weights1=parent_data_weights1,
                                            randoms_positions2=parent_data_positions2, randoms_weights2=parent_data_weights2,
                                            estimator='weight', engine='corrfunc', position_type='rdd', nthreads=nthreads, gpu=gpu,
                                            dtype=dtype, mpicomm=mpicomm, mpiroot=mpiroot,weight_attrs={'normalization': 'counter','nrealizations':nreal})

    # First D1R2_parent/D1R2_IIP angular weight
    # Input bitwise weights are automatically turned into IIP
    if autocorr:
         parent_randoms_positions2, parent_randoms_weights2 = parent_randoms_positions1, parent_randoms_weights1
    wangD1R2 = TwoPointCorrelationFunction('theta', tedges, data_positions1=fibered_data_positions1, data_weights1=fibered_data_weights1,
                                            data_positions2=parent_randoms_positions2, data_weights2=parent_randoms_weights2,
                                            randoms_positions1=parent_data_positions1, randoms_weights1=parent_data_weights1,
                                            randoms_positions2=parent_randoms_positions2, randoms_weights2=parent_randoms_weights2,
                                            estimator='weight', engine='corrfunc', position_type='rdd', nthreads=nthreads, gpu=gpu,
                                            dtype=dtype, mpicomm=mpicomm, mpiroot=mpiroot,weight_attrs={'normalization': 'counter','nrealizations':nreal})
    wangR1D2 = None
    if not autocorr:
        wangR1D2 = TwoPointCorrelationFunction('theta', tedges, data_positions1=parent_randoms_positions1, data_weights1=parent_randoms_weights1,
                                               data_positions2=fibered_data_positions2, data_weights2=fibered_data_weights2,
                                               randoms_positions1=parent_randoms_positions1, randoms_weights1=parent_randoms_weights1,
                                               randoms_positions2=parent_data_positions2, randoms_weights2=parent_data_weights2,
                                               estimator='weight', engine='corrfunc', position_type='rdd', nthreads=nthreads, gpu=gpu,
                                               dtype=dtype, mpicomm=mpicomm, mpiroot=mpiroot,weight_attrs={'normalization': 'counter','nrealizations':nreal})

    wang = {}
    wang['D1D2_twopoint_weights'] = wangD1D2
    wang['D1R2_twopoint_weights'] = wangD1R2
    wang['R1D2_twopoint_weights'] = wangR1D2

    return wang


def compute_correlation_function(corr_type, edges, distance, nthreads=8, gpu=False, dtype='f8', wang=None, split_randoms_above=30., weight_type='default', tracer='ELG', tracer2=None, recon_dir=None, rec_type=None, njack=120, nradjack=1, option=None, mpicomm=None, mpiroot=None, cat_read=None, dat_cat=None, ran_cat=None, rpcut=None, thetacut=None,nreal=129, **kwargs):

    wsum_data = None
    wsum_randoms = None
    autocorr = tracer2 is None
    catalog_kwargs = kwargs.copy()
    catalog_kwargs['weight_type'] = weight_type
    #catalog_kwargs['recon_dir'] = recon_dir
    with_shifted = rec_type is not None or recon_dir != "n"

    if 'angular' in weight_type and wang is None:
        wang = compute_angular_weights(nthreads=nthreads, gpu=gpu, dtype=dtype, weight_type=weight_type, tracer=tracer, tracer2=tracer2, mpicomm=mpicomm, mpiroot=mpiroot,nreal=nreal, **kwargs)
        logger.info('Done computing angular weights')

    data_positions1, data_weights1, data_samples1, data_positions2, data_weights2, data_samples2 = None, None, None, None, None, None
    randoms_positions1, randoms_weights1, randoms_samples1, randoms_positions2, randoms_weights2, randoms_samples2 = None, None, None, None, None, None
    shifted_positions1, shifted_weights1, shifted_samples1, shifted_positions2, shifted_weights2, shifted_samples2 = None, None, None, None, None, None
    jack_positions = None

    if mpicomm is None or mpicomm.rank == mpiroot:

        data, randoms = io.read_clustering_positions_weights(distance, name=['data', 'randoms'], recon_dir=recon_dir,rec_type=rec_type, tracer=tracer, option=option, cat_read=cat_read, dat_cat=dat_cat, ran_cat=ran_cat, **catalog_kwargs)

        if (with_shifted) & (cat_read == None):
            shifted = randoms  # above returned shifted randoms
            randoms = io.read_clustering_positions_weights(distance, name='randoms', rec_type=False, tracer=tracer, option=option, **catalog_kwargs)
        (data_positions1, data_weights1), (randoms_positions1, randoms_weights1) = io.concatenate_data_randoms(data, randoms, **catalog_kwargs)
        if with_shifted:
            shifted_positions1, shifted_weights1 = io.concatenate_data_randoms(data, shifted, **catalog_kwargs)[1]
        jack_positions = data_positions1

        if not autocorr:
            data, randoms = io.read_clustering_positions_weights(distance, name=['data', 'randoms'], recon_dir=recon_dir, rec_type=rec_type, tracer=tracer2, option=option, **catalog_kwargs)
            if with_shifted:
                shifted = randoms
                randoms = io.read_clustering_positions_weights(distance, name='randoms', rec_type=False, tracer=tracer2, option=option, **catalog_kwargs)
            (data_positions2, data_weights2), (randoms_positions2, randoms_weights2) = io.concatenate_data_randoms(data, randoms, **catalog_kwargs)
            if with_shifted:
                shifted_positions2, shifted_weights2 = io.concatenate_data_randoms(data, shifted, **catalog_kwargs)[1]
            jack_positions = [np.concatenate([p1, p2], axis=0) for p1, p2 in zip(jack_positions, data_positions2)]

    if njack >= 2:
        subsampler = KMeansSubsampler('angular', positions=jack_positions, nsamples=njack, nside=512, random_state=42, position_type='rdd',
                                      dtype=dtype, mpicomm=mpicomm, mpiroot=mpiroot)

        if mpicomm is None or mpicomm.rank == mpiroot:

            if nradjack > 1:
                # Define radial jack-knife bins to be approx. equal number in each bin, ignoring angular regions
                radial_edges = np.percentile(data_positions1[2], np.linspace(0, 100, nradjack + 1))
                # Ensure randoms and everything else is within the radial edges
                all_positions = [p[2] for p in randoms_positions1 if p is not None]
                all_positions.append(data_positions1[2])
                if shifted_positions1 is not None:
                    all_positions.append(shifted_positions1[2])
                if data_positions2 is not None:
                    all_positions.append(data_positions2[2])
                if randoms_positions2 is not None:
                    all_positions.extend([p[2] for p in randoms_positions2 if p is not None])
                if shifted_positions2 is not None:
                    all_positions.append(shifted_positions2[2])
                min_val = min([np.min(pos) for pos in all_positions])
                max_val = max([np.max(pos) for pos in all_positions])
                radial_edges[0] = min_val*0.99
                radial_edges[-1] = max_val*1.01
                logger.info(f'Using radial jack-knife edges: {radial_edges}')
                
            def get_label(positions):
                ang_labels = subsampler.label(positions)
                if nradjack < 2:
                    return ang_labels
                ra, dec, d = positions
                dlabels = np.digitize(d, radial_edges) - 1
                return ang_labels*nradjack + dlabels

            data_samples1 = get_label(data_positions1)
            randoms_samples1 = [get_label(p) for p in randoms_positions1]
            if with_shifted:
                shifted_samples1 = [get_label(p) for p in shifted_positions1]
            if not autocorr:
                data_samples2 = get_label(data_positions2)
                randoms_samples2 = [get_label(p) for p in randoms_positions2]
                if with_shifted:
                    shifted_samples2 = [get_label(p) for p in shifted_positions2]
    
        if args.ndens_cov:
            wsum_data, wsum_randoms = calculate_density_realizations(data_samples1, data_weights1, randoms_samples1, randoms_weights1, args.njack*args.nradjack)

    # These keyword arguments are where the 'angular' upweighting gets threaded through to corrfunc
    kwargs = {}
    kwargs.update(wang or {})
    selection_attrs = None
    if rpcut is not None: selection_attrs = {'rp': (rpcut, np.inf)}
    if thetacut is not None: selection_attrs = {'theta': (thetacut, np.inf)}
    randoms_kwargs = dict(randoms_positions1=randoms_positions1, randoms_weights1=randoms_weights1, randoms_samples1=randoms_samples1,
                          randoms_positions2=randoms_positions2, randoms_weights2=randoms_weights2, randoms_samples2=randoms_samples2,
                          shifted_positions1=shifted_positions1, shifted_weights1=shifted_weights1, shifted_samples1=shifted_samples1,
                          shifted_positions2=shifted_positions2, shifted_weights2=shifted_weights2, shifted_samples2=shifted_samples2)

    zedges = np.array(list(zip(edges[0][:-1], edges[0][1:])))
    mask = zedges[:,0] >= split_randoms_above
    zedges = [zedges[~mask], zedges[mask]]
    split_edges, split_randoms = [], []
    for ii, zedge in enumerate(zedges):
        if zedge.size:
            split_edges.append([np.append(zedge[:,0], zedge[-1,-1])] + list(edges[1:]))
            split_randoms.append(ii > 0)

    results = []
    if mpicomm is None:
        nran = len(randoms_positions1)
    else:
        nran = mpicomm.bcast(len(randoms_positions1) if mpicomm.rank == mpiroot else None, root=mpiroot)
    for i_split_randoms, edges in zip(split_randoms, split_edges):
        result = 0
        D1D2 = None
        for iran in range(nran if i_split_randoms else 1):
            tmp_randoms_kwargs = {}
            if i_split_randoms:
                # On scales above split_randoms_above, sum correlation function over multiple randoms
                for name, arrays in randoms_kwargs.items():
                    if arrays is None:
                        continue
                    else:
                        tmp_randoms_kwargs[name] = arrays[iran]
            else:
                # On scales below split_randoms_above, concatenate randoms
                for name, arrays in randoms_kwargs.items():
                    if arrays is None:
                        continue
                    elif isinstance(arrays[0], (tuple, list)):  # e.g., list of bitwise weights
                        array = [np.concatenate([arr[iarr] for arr in arrays], axis=0) for iarr in range(len(arrays[0]))]
                    else:
                        array = np.concatenate(arrays, axis=0)
                    tmp_randoms_kwargs[name] = array

            tmp = TwoPointCorrelationFunction(corr_type, edges, data_positions1=data_positions1, data_weights1=data_weights1, data_samples1=data_samples1,
                                              data_positions2=data_positions2, data_weights2=data_weights2, data_samples2=data_samples2,
                                              engine='corrfunc', position_type='rdd', nthreads=nthreads, gpu=gpu, dtype=dtype, **tmp_randoms_kwargs, **kwargs,
                                              D1D2=D1D2, mpicomm=mpicomm, mpiroot=mpiroot, selection_attrs=selection_attrs,weight_attrs={'normalization': 'counter','nrealizations':nreal}) 
            
            D1D2 = tmp.D1D2
            result += tmp
        results.append(result)
    return results[0].concatenate_x(*results), wang, wsum_data, wsum_randoms


def get_edges(corr_type='smu', bin_type='lin'):
    """
    Return bin-edge arrays for the requested 2-point correlation-function measurement.

    This helper centralizes the definition (or loading) of the bin edges used by
    :class:`pycorr.TwoPointCorrelationFunction` within this script.

    Parameters
    ----------
    corr_type : {{'smu', 'rppi', 'theta'}}, default='smu'
        The correlation-function parameterization
    bin_type : str, default='lin'
        Binning specification. Supported values depend on ``corr_type``:
        **Built-in presets**
            - ``'lin'``: use the script's default linear binning for the given ``corr_type``.
            - ``'log'``: use the script's default logarithmic binning (where applicable).
        **Custom binning from files**
            - Path to an ``.npz`` file:
                Load edges from a NumPy archive created with ``numpy.savez``.
                The archive must contain 1D edge arrays with names depending on ``corr_type``:

                - ``corr_type == 'rppi'``: arrays ``'rp'`` and ``'pi'``
                - ``corr_type == 'smu'`` : arrays ``'s'`` and ``'mu'``
                - ``corr_type == 'theta'``: array ``'theta'``
                This mode supports edge arrays of different lengths
            - Path to a text file readable by ``numpy.loadtxt``:
                If the file loads as a 1D array, it is interpreted as the edges for the
                primary axis (``s`` for ``smu``, ``rp`` for ``rppi``, or ``theta`` for ``theta``),
                with the secondary axis falling back to the default for that ``corr_type``.
                If the file loads as a 2D array, the first two rows are interpreted as
                the edges for the two axes (e.g. ``(rp_edges, pi_edges)`` for ``rppi``).
                The two rows must be the same length.


    Returns
    -------
    edges : tuple of ndarray
        Tuple of one or two 1D NumPy arrays containing bin edges:
        - for ``'smu'`` : ``(s_edges, mu_edges)``
        - for ``'rppi'``: ``(rp_edges, pi_edges)``
        - for ``'theta'``: ``(theta_edges,)``
        Edge arrays are monotonically increasing and define ``N-1`` bins for ``N`` edges.
    """


    if isinstance(bin_type, str) and bin_type.endswith('.npz'):
        dat = np.load(bin_type)
        if corr_type == 'rppi':
            return (dat['rp'], dat['pi'])
        elif corr_type == 'smu':
            return (dat['s'], dat['mu'])
        elif corr_type == 'theta':
            return (dat['theta'],)
        else:
            raise ValueError('corr_type must be one of ["smu", "rppi", "theta"]')

    if corr_type == 'smu':
        if bin_type == 'log':
            sedges = np.geomspace(0.01, 100., 49)
        elif bin_type == 'lin':
            sedges = np.linspace(0., 200, 201)
        else:
            read = np.loadtxt(bin_type)
            if read.ndim == 1:
                sedges = read
            elif read.ndim == 2:
                return (read[0], read[1])
            else:
                raise ValueError('if bin_type is a file path, the file must be text readable as a 1d or 2d array of values.')
        
        return (sedges, np.linspace(-1., 1., 201)) #s is input edges and mu evenly spaced between -1 and 1

    if corr_type == 'rppi':
        if bin_type == 'log':
            return (np.geomspace(0.01, 100., 49), np.linspace(-40., 40., 81))
        elif bin_type == 'lin':
            return (np.linspace(0., 200, 201), np.linspace(-40., 40, 101)) #transverse and radial separations are coded to be the same here
        else:
            read = np.loadtxt(bin_type)
            if read.ndim == 1:
                return (read, np.linspace(-40., 40., 81))
            elif read.ndim == 2:
                return (read[0], read[1])
            else:
                raise ValueError('if bin_type is a file path, the file must be text readable as a 1d or 2d array of values.')
            
    if corr_type == 'theta':
        if bin_type == 'log' or bin_type == 'lin':
            return (np.linspace(0., 4., 101), )
        else:
            read = np.loadtxt(bin_type)
            if read.ndim == 1:
                return (read, )
            else:
                raise ValueError('if bin_type is a file path, the file must be text readable as a 1d array of values for theta.')

    raise ValueError('corr_type must be one of ["smu", "rppi", "theta"]')


def corr_fn(file_type='npy', region='', tracer='ELG', tracer2=None, zmin=0, zmax=np.inf, recon_dir='n',rec_type=False, weight_type='default', bin_type='lin', njack=0, nradjack=0, nrandoms=8, split_randoms_above=10, out_dir='.', option=None, wang=None, rpcut=None, thetacut=None):
    if tracer2: tracer += '_' + tracer2
    if rec_type: tracer += '_' + rec_type
    if region: tracer += '_' + region
    if option:
        zmax = str(zmax) + option
    #if recon_dir != 'n':
    #    out_dir += recon_dir+'/'
    split = '_split{:.0f}'.format(split_randoms_above) if split_randoms_above < np.inf else ''
    wang = '{}_'.format(wang) if wang is not None else ''
    radjack = 'x{:d}'.format(nradjack) if nradjack > 1 else ''
    root = '{}{}_{}_{}_{}_{}_njack{:d}{}_nran{:d}{}'.format(wang, tracer, zmin, zmax, weight_type, bin_type, njack, radjack, nrandoms, split)
    if rpcut is not None:
        root += '_rpcut{}'.format(rpcut)
    if thetacut is not None:
        root += '_thetacut{}'.format(thetacut)
    if file_type == 'npy':
        return os.path.join(out_dir, 'allcounts_{}.npy'.format(root))
    if file_type == 'ndens':
        return os.path.join(out_dir, 'ndens_{}.npy'.format(root))
    return os.path.join(out_dir, '{}_{}.txt'.format(file_type, root))


def parse_zlims(tokens):
    """
    Parse redshift-limit tokens into a list of (zmin, zmax) ranges.
    Plain numbers are edges: each run of consecutive increasing edges becomes adjacent bins;
    an edge not greater than the previous one starts a new run.
    'zmin:zmax' tokens are explicit ranges (may overlap others) and also end the current run of edges.
    E.g. ['0', '0.1', '0.2', '0.3', '0.1:0.3'] -> [(0, 0.1), (0.1, 0.2), (0.2, 0.3), (0.1, 0.3)],
    ['0', '0.1', '0.2', '0.3', '0.1', '0.3'] -> [(0, 0.1), (0.1, 0.2), (0.2, 0.3), (0.1, 0.3)].
    """
    zlims, edges = [], []

    def flush():
        if len(edges) == 1:
            raise ValueError('lone redshift edge {} needs a larger neighbor after it; edges must increase within a run (or use zmin:zmax syntax)'.format(edges[0]))
        zlims.extend(zip(edges[:-1], edges[1:]))
        edges.clear()

    for token in tokens:
        if ':' in token:
            flush()
            bounds = token.split(':')
            if len(bounds) != 2:
                raise ValueError('redshift range {} must be of the form zmin:zmax'.format(token))
            zmin, zmax = map(float, bounds)
            if zmin >= zmax:
                raise ValueError('redshift range {} must have zmin < zmax'.format(token))
            zlims.append((zmin, zmax))
        else:
            edge = float(token)
            if edges and edge <= edges[-1]:  # non-increasing edge starts a new run
                flush()
            edges.append(edge)
    flush()
    return list(dict.fromkeys(zlims))  # drop duplicates, keep order


def resolve_zlims(zlim, tracer, tracer2=None, option=None):
    """
    Turn the --zlim argument into a list of (zmin, zmax) ranges, and the (possibly updated) option.
    None -> tracer defaults; a named first token (e.g. "highz"; no dots or colons, not a plain integer)
    -> tracer defaults for that option; otherwise numbers/ranges parsed by parse_zlims.
    """
    if zlim is None:
        zlims = io.get_zlims(tracer, tracer2=tracer2)
        zlims = list(zip(zlims[:-1], zlims[1:])) #this doesn't run the whole range
    elif not ('.' in zlim[0] or ':' in zlim[0] or zlim[0].isdigit()):  # named options have no dots or colons and are not plain integers
        if option is not None:
            sys.exit('conflicting options, need to fix code if both are needed')
        option = zlim[0]
        zlims = io.get_zlims(tracer, tracer2=tracer2, option=option)
        zlims = list(zip(zlims[:-1], zlims[1:])) #this doesn't run the whole range
    else:
        zlims = parse_zlims(zlim)
    return zlims, option


if __name__ == '__main__':

    parser = argparse.ArgumentParser()
    parser.add_argument('--tracer', help='tracer(s) to be selected - 2 for cross-correlation', type=str, nargs='+', default=['LRG'])
    # Set basedir to the actual location of catalogs when starting with full (not clustering) catalogs for mocks. No need to set survey, verspec, version then.
    parser.add_argument('--basedir', help='where to find catalogs', type=str, default='/dvs_ro/cfs/cdirs/desi/survey/catalogs/')
    parser.add_argument('--survey', help='e.g., SV3, DA02, etc.', type=str, default='Y1')
    parser.add_argument('--verspec', help='version for redshifts', type=str, default='iron')
    parser.add_argument('--version', help='catalog version', type=str, default='test')
    parser.add_argument('--region', help='regions; by default, run on NGC, SGC; N and NGCS select PHOTSYS N and S from the NGC catalogs', type=str, nargs='*', choices=['N', 'S', 'NS', 'NGC', 'SGC', 'NGCS', 'DES', 'SGCnotDES', 'ALL'], default=None)
    parser.add_argument('--zlim', help='redshift ranges to run, any mix of: increasing edges, run as adjacent bins (0.4 0.6 0.8 -> 0.4-0.6, 0.6-0.8); '
                        'explicit ranges zmin:zmax, which may overlap others (0.4:0.8). An edge not above the previous one, or a zmin:zmax token, starts a new run of edges, '
                        'so 0.4 0.6 0.8 0.4 0.8 and 0.4 0.6 0.8 0.4:0.8 both run 0.4-0.6, 0.6-0.8, 0.4-0.8. '
                        'Alternatively, a single named option for the tracer defaults, e.g. "highz", "lowz", "fullonly". Default: tracer-specific adjacent bins', type=str, nargs='*', default=None)
    parser.add_argument('--maglim', help='absolute r-band magnitude limits', type=str, nargs='*', default=None)
    parser.add_argument('--option', help='place to put extra options for cutting catalogs', default=None)
    parser.add_argument('--corr_type', help='correlation type', type=str, nargs='*', choices=['smu', 'rppi', 'theta'], default=['smu'])
    parser.add_argument('--weight_type', help='types of weights to use; use "default_angular_bitwise" for PIP with angular upweighting; "default" just uses WEIGHT column', type=str, default='default')
    # Need to add support for fkp weights for use_arrays option
    parser.add_argument('--bin_type', help='binning type: log, lin, or a custom filepath defining the edges (see get_edges)', type=str, default='lin')
    parser.add_argument('--nran', help='number of random files to combine together (1-18 available)', type=int, default=4)
    parser.add_argument('--split_ran_above', help='separation scale above which RR are summed over each random file;\
                                                   typically, most efficient for xi < 1, i.e. sep > 10 Mpc/h;\
                                                   see https://arxiv.org/pdf/1905.01133.pdf', type=float, default=20)
    parser.add_argument('--njack', help='number of angular jack-knife subsamples; < 2 for no jack-knife error estimates', type=int, default=0)
    parser.add_argument('--nradjack', help='number of radial jack-knife subsamples; total jack-knives are njack*nradjack', type=int, default=1)
    parser.add_argument('--ndens_cov', help='whether to add in a number density column to the covariance matrix (use with njack)', default='n')
    parser.add_argument('--gpu', help='whether to run on the GPU', action='store_true')
    parser.add_argument('--nthreads', help='number of threads (defaults to 4 if --gpu else 128)', type=int, default=None)
    parser.add_argument('--outdir', help='base directory for output (default: SCRATCH)', type=str, default=None)
    #parser.add_argument('--mpi', help='whether to use MPI', action='store_true', default=False)
    parser.add_argument('--vis', help='show plot of each xi?', action='store_true', default=False)
    parser.add_argument('--rebinning', help='whether to rebin the xi or just keep the original .npy file', default='y')
    # arguments relevant for when running directly from full catalogs.
    parser.add_argument('--use_arrays', help = 'use pre-stored arrays rather than reading from memory again', default = 'n')
    parser.add_argument('--write_arrays', help = 'save the pre-stored arrays', default = 'n')
    #only relevant for reconstruction
    parser.add_argument('--rec_type', help='reconstruction algorithm + reconstruction convention, but only if included in the catalog filename between dots, otherwise leave blank', choices=['IFTPrecsym', 'IFTPreciso','IFTrecsym', 'IFTreciso', 'MGrecsym', 'MGreciso'], type=str, default=None)
    parser.add_argument('--recon_dir', help='if recon catalogs are in a subdirectory, put that here', type=str, default='n')
    parser.add_argument('--cosmo', help='e.g., AbacusSummit cosmology', type=int, default=0)

    parser.add_argument('--rpcut', help='apply the rp-cut', type=float, default=None)
    parser.add_argument('--thetacut', help='apply the theta-cut (more up-to-date fibre collision correction), standard: 0.05', type=float, default=None)
    parser.add_argument('--nreal', help='number of realizations for bitweights', type=int, default=129)
    setup_logging()
    args = parser.parse_args()

    gpu, nthreads = args.gpu, args.nthreads
    if nthreads is None:
        if gpu: nthreads = 4
        else: nthreads = 128
    write_arrays = args.write_arrays
    
    if args.rebinning == 'n':
        args.rebinning = False
    if args.rebinning == 'y':
        args.rebinning = True

    if args.ndens_cov == 'y' and args.njack > 1:
        args.ndens_cov = True
    elif args.ndens_cov == 'n':
        args.ndens_cov = False
    else:
        raise ValueError('ndens_cov must be y or n')

    mpicomm, mpiroot = None, None
    if True:#args.mpi:
        from pycorr import mpi
        mpicomm = mpi.COMM_WORLD
        mpiroot = 0

    if args.use_arrays == 'y':
        import LSS.main.cattools as ct
        print("Using arrays")
        tracer2 = None
        tracer = args.tracer[0]
        outaa = args.outdir
        flaa = args.basedir
        outaa = outaa + "/" + tracer
        flaa = flaa + "/" + tracer
        flinr = args.basedir + "/" + tracer + "_"

        rann = 1

        if tracer == "LRG":
            zminr = 0.4
            zmaxr = 1.1
        if tracer == "ELG":
            zminr = 0.8
            zmaxr = 1.6
        if tracer == "QSO":
            zminr = 0.8
            zmaxr = 3.5
        data_ = ct.mkclusdat(flaa,weighttileloc=True,zmask=False,tp=tracer,dchi2=None,tsnrcut=0,rcut=None,ntilecut=0,ccut=None,ebits=None,zmin=zminr,zmax=zmaxr,write_cat=write_arrays,return_cat='y')

        randoms_ = ct.mkclusran(flinr,flinr,rann,rcols=['Z','WEIGHT'],zmask=False,tsnrcut=0,tsnrcol='TSNR2_ELG',utlid=False,ebits=None,write_cat=write_arrays,return_cat='y', clus_arrays = data_)
        out_dir = args.outdir

    
    elif args.use_arrays == 'n':
        logger.info("use_arrays set to false")
        if os.path.normpath(args.basedir) == os.path.normpath('/dvs_ro/cfs/cdirs/desi/survey/catalogs/'):
            cat_dir = io.catalog_dir(base_dir=args.basedir, survey=args.survey, verspec=args.verspec, version=args.version)
        elif os.path.normpath(args.basedir) == os.path.normpath('/global/project/projectdirs/desi/users/acarnero/mtl_mock000_univ1/'):
            cat_dir = args.basedir
            args.region = ['']
        else:
            cat_dir = args.basedir
        if mpicomm is None or mpicomm.rank == mpiroot:
            logger.info('Catalog directory is {}.'.format(cat_dir))

        if args.outdir is None:
            out_dir = os.path.join(io.get_scratch_dir(), args.survey,args.version)
        else:
            out_dir = args.outdir
        if mpicomm is None or mpicomm.rank == mpiroot:
            logger.info('Output directory is {}.'.format(out_dir))

        tracer, tracer2 = args.tracer[0], None
        if len(args.tracer) > 1:
            tracer2 = args.tracer[1]
            if len(args.tracer) > 2:
                raise ValueError('Provide <= 2 tracers!')
        if tracer2 == tracer:
            tracer2 = None # otherwise counting of self-pairs
        catalog_kwargs = dict(tracer=tracer, tracer2=tracer2, survey=args.survey, cat_dir=cat_dir, recon_dir=args.recon_dir,rec_type=args.rec_type) # survey required for zdone
        
    if args.cosmo == 0:
        distance = TabulatedDESI().comoving_radial_distance
    else:
        from cosmoprimo.fiducial import AbacusSummit
        cosmo = AbacusSummit(args.cosmo)
        distance = cosmo.comoving_radial_distance

    regions = args.region
    if regions is None:
        regions = io.get_regions(args.survey, rec=bool(args.rec_type))

    zlims, option = resolve_zlims(args.zlim, tracer, tracer2=tracer2, option=args.option)


    if args.maglim is not None:
        magmin = float(args.maglim[0])
        magmax = float(args.maglim[1])
        maglims = (magmin,magmax)
        logger.info('Using magnitude limits: {} < r < {}'.format(magmin, magmax))
        logger.warning('Consider defining a subsample with mkCat_subsamp where the magnitude cut is made instead. You can reprocess imaging systematics and increase the number of randoms available by doing so.')
    else:
        maglims = None

    if args.bin_type != 'log' and args.bin_type != 'lin' and not os.path.exists(args.bin_type):
        raise ValueError('bin_type must be one of ["log", "lin"] or a path to a file with edges.')
    bintype_str = args.bin_type

    # to also run the whole range, add it explicitly, e.g. --zlim 0.4 0.6 0.8 1.1 0.4:1.1
    
    if os.path.exists(args.bin_type):
        bintype_str = 'custom'
        rebinning_factors = [1]
        pi_rebinning_factors = [1]
    else:
        rebinning_factors = [1, 4, 5, 10] if 'lin' in args.bin_type else [1, 2, 4]
        pi_rebinning_factors = [1, 4, 5, 10] if 'log' in args.bin_type else [1]

    if mpicomm is None or mpicomm.rank == mpiroot:
        logger.info('Computing correlation functions {} in regions {} in redshift ranges {}.'.format(args.corr_type, regions, zlims))

    for zmin, zmax in zlims:
        base_file_kwargs = dict(tracer=tracer, tracer2=tracer2, zmin=zmin, zmax=zmax, recon_dir=args.recon_dir,rec_type=args.rec_type, weight_type=args.weight_type, bin_type=bintype_str, njack=args.njack, nradjack=args.nradjack, nrandoms=args.nran, split_randoms_above=args.split_ran_above, option=option, rpcut=args.rpcut, thetacut=args.thetacut)
        for region in regions:
            if args.use_arrays == 'y':
                if region == "N":
                    catalog_kwargs = dict(tracer=tracer, tracer2=tracer2, recon_dir=args.recon_dir, rec_type=args.rec_type, cat_read='Y', dat_cat=data_[0], ran_cat=randoms_[0])
                if region == "S":
                    catalog_kwargs = dict(tracer=tracer, tracer2=tracer2, recon_dir=args.recon_dir, rec_type=args.rec_type, cat_read='Y', dat_cat=data_[1], ran_cat=randoms_[1])
                
            wang = None
            for corr_type in args.corr_type:
                if mpicomm is None or mpicomm.rank == mpiroot:
                    logger.info('Computing correlation function {} in region {} in redshift range {}.'.format(corr_type, region, (zmin, zmax)))
                edges = get_edges(corr_type=corr_type, bin_type=args.bin_type)
            
                result, wang, wsum_data, wsum_randoms = compute_correlation_function(corr_type, edges=edges, distance=distance, nrandoms=args.nran, split_randoms_above=args.split_ran_above, nthreads=nthreads, gpu=gpu, region=region, zlim=(zmin, zmax), maglim=maglims, weight_type=args.weight_type, njack=args.njack, nradjack=args.nradjack, wang=wang, mpicomm=mpicomm, mpiroot=mpiroot, option=option, rpcut=args.rpcut, thetacut=args.thetacut,nreal=args.nreal, **catalog_kwargs)
                # Save pair counts
                if mpicomm is None or mpicomm.rank == mpiroot:
                    result.save(corr_fn(file_type='npy', region=region, out_dir=os.path.join(out_dir, corr_type), **base_file_kwargs))
                    # Save density realizations
                    if wsum_data is not None and wsum_randoms is not None:
                        np.save(corr_fn(file_type='ndens', region=region, out_dir=os.path.join(out_dir, corr_type), **base_file_kwargs), (wsum_data, wsum_randoms))

            if mpicomm is None or mpicomm.rank == mpiroot:
                if wang is not None:
                    for name in wang:
                        if wang[name] is not None:
                            wang[name].save(corr_fn(file_type='npy', region=region, out_dir=os.path.join(out_dir, 'wang'), **base_file_kwargs, wang=name))

        # Save combination and .txt files
        for corr_type in args.corr_type:
            all_regions = regions.copy()
            if mpicomm is None or mpicomm.rank == mpiroot:
                if 'N' in regions and 'S' in regions:  # let's combine
                    result = sum([TwoPointCorrelationFunction.load(
                                  corr_fn(file_type='npy', region=region, out_dir=os.path.join(out_dir, corr_type), **base_file_kwargs)).normalize() for region in ['N', 'S']])
                    result.save(corr_fn(file_type='npy', region='NScomb', out_dir=os.path.join(out_dir, corr_type), **base_file_kwargs))
                    all_regions.append('NScomb')
                if 'NGC' in regions and 'SGC' in regions:  # let's combine
                    result = sum([TwoPointCorrelationFunction.load(
                                  corr_fn(file_type='npy', region=region, out_dir=os.path.join(out_dir, corr_type), **base_file_kwargs)).normalize() for region in ['NGC', 'SGC']])
                    result.save(corr_fn(file_type='npy', region='GCcomb', out_dir=os.path.join(out_dir, corr_type), **base_file_kwargs))
                    all_regions.append('GCcomb')
                    if args.ndens_cov:
                        (wsum_data, wsum_randoms) = sum([np.load(corr_fn(file_type='ndens', region=region, out_dir=os.path.join(out_dir, corr_type), **base_file_kwargs)) for region in ['NGC', 'SGC']])
                        np.save(corr_fn(file_type='ndens', region='GCcomb', out_dir=os.path.join(out_dir, corr_type), **base_file_kwargs), (wsum_data, wsum_randoms))

                if args.rebinning:
                    for region in all_regions:
                        txt_kwargs = base_file_kwargs.copy()
                        txt_kwargs.update(region=region, out_dir=os.path.join(out_dir, corr_type))
                        result = TwoPointCorrelationFunction.load(corr_fn(file_type='npy', **txt_kwargs))
                        for factor in rebinning_factors:
                            #result = TwoPointEstimator.load(fn)
                            rebinned = result[:(result.shape[0] // factor) * factor:factor]
                            txt_kwargs.update(bin_type=bintype_str+str(factor))
                            if corr_type == 'smu':
                                fn_txt = corr_fn(file_type='xismu', **txt_kwargs)
                                rebinned.save_txt(fn_txt)
                                fn_txt = corr_fn(file_type='xipoles', **txt_kwargs)
                                rebinned.save_txt(fn_txt, ells=(0, 2, 4), ignore_nan=True)
                                fn_txt = corr_fn(file_type='xiwedges', **txt_kwargs)
                                rebinned.save_txt(fn_txt, wedges=(-1., -2./3, -1./3, 0., 1./3, 2./3, 1.))
                            elif corr_type == 'rppi':
                                fn_txt = corr_fn(file_type='wp', **txt_kwargs)
                                rebinned.save_txt(fn_txt, pimax=40.)
                                for pifac in pi_rebinning_factors:
                                    rebinned = result[:(result.shape[0]//factor)*factor:factor,:(result.shape[1]//pifac)*pifac:pifac]
                                    txt_kwargs.update(bin_type=bintype_str+str(factor)+'_'+str(pifac))
                                    fn_txt = corr_fn(file_type='xirppi', **txt_kwargs)
                                    rebinned.save_txt(fn_txt)
                            elif corr_type == 'theta':
                                fn_txt = corr_fn(file_type='theta', **txt_kwargs)
                                rebinned.save_txt(fn_txt)

                            if args.vis:
                                if corr_type == 'smu':
                                    sep, xis = rebinned(ells=(0, 2, 4), return_sep=True, return_std=False)
                                elif corr_type == 'rppi':
                                    sep, xis = rebinned(pimax=40, return_sep=True, return_std=False)
                                else:
                                    sep, xis = rebinned(return_sep=True, return_std=False)
                                if args.bin_type == 'lin':
                                    for xi in xis: plt.plot(sep, sep**2 * xi)
                                else:
                                    for xi in xis: plt.loglog(sep, xi)
                                tracers = tracer
                                if tracer2 is not None: tracers += ' x ' + tracer2
                                plt.title('{} {:.2f} < z {:.2f} in {}'.format(tracers, zmin, zmax, region))
                                plt.show()
