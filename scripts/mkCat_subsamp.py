"""
Script to read in existing LSS catalog information for some tracer and create a subsample
Expectation is that users will copy this and create their own criteria, following the example
Example submission below creates Mr < 20.5 cut based on FastSpecFit plus ad hoc e correction with a further selection of 35% lowest star formation rate (percentile at which data looked bimodal)

works in either desihub or cosmodesi, e.g.:
source /global/common/software/desi/users/adematti/cosmodesi_environment.sh main
PYTHONPATH=$HOME/LSS/py:$PYTHONPATH #change $HOME to wherever you git clone the LSS rep
srun -N 1 -C cpu -t 04:00:00 --qos interactive --account desi python scripts/mkCat_subsamp.py --input_tracer BGS_BRIGHT --mkfulldat y --clusd y --clusran y --nz y --splitGC y --ccut FSFABSmagwecorr-R-20.5-SFRlper-35 --imsys_clus y --imsys_clus_ran y
Up to imaging systematics regression takes ~7 minutes ; imaging systematics takes another ~3 minutes

Photometric property cuts use --ccut prop-<property>-<lo|hi>-p<percentile>-dz<width>,
for example prop-color-hi-p50-dz0.01. Properties are color, rw1 and lum; their
bands follow the tracer's DR2 property splits. Percentiles use parent clustering
WEIGHT separately in each redshift slice and N, SnotDES and DES imaging region.
Color is the extinction-corrected red/blue flux ratio: R/G for BGS and ELG,
Z/R for LRG, W1/R for QSO; rw1 is W1/R for all tracers. Lum is minus the
extinction-corrected apparent magnitude in R, Z, G and R respectively.
The parent NGC and SGC clustering catalogs must exist in the input nonKP (or
PIP for altmtl) directory, and must have matching full-catalog redshifts.
Parent objects at the threshold are assigned by weighted rank, with TARGETID
breaking ties; other full-catalog objects at the threshold go in the lower
split. Invalid properties, cells without parent objects and objects outside the
tracer redshift range are excluded. Use --des_resamp y to sample and normalize
randoms separately in the three imaging regions for any tracer.
"""
#
#standard python
# import sys
import os
# import shutil
# import unittest
# from datetime import datetime
# import json
import numpy as np
import fitsio
# import glob
import argparse
from astropy.table import Table,join,vstack#,unique
# from matplotlib import pyplot as plt

import logging
logname = 'mkCat'
logger = logging.getLogger(logname)
logger.setLevel(logging.INFO)

# create console handler and set level to debug
ch = logging.StreamHandler()
ch.setLevel(logging.INFO)

# create formatter
formatter = logging.Formatter('%(asctime)s - %(name)s - %(levelname)s - %(message)s')

# add formatter to ch
ch.setFormatter(formatter)

# add ch to logger
logger.addHandler(ch)

#LSS code, requires it git clone
import LSS.main.cattools as ct
import LSS.common_tools as common

from LSS.globals import main

class RawDescriptionArgumentDefaultsHelpFormatter(argparse.RawDescriptionHelpFormatter, argparse.ArgumentDefaultsHelpFormatter):
    "Help message formatter that both retains any formatting in descriptions and adds default values to argument help"
    pass


parser = argparse.ArgumentParser(description=__doc__, formatter_class=RawDescriptionArgumentDefaultsHelpFormatter)

subsample_group = parser.add_argument_group('subsample selection/cut options')
subsample_group.add_argument("--ccut", help="a string that is used to define your subsample. The default encodes a Mr < 20.5 cut based on FastSpecFit plus ad hoc e correction and a selection of the 50%% highest u-z colors. Absolute magnitude limits can be two-sided with 'to', e.g. FSFABSmagwecorr-R-20.5to22-umzgper-50 for -22 < Mr < -20.5, or --ccut=-22.5to-21.35 / --ccut=zcmb-22.5to-21.35 for cuts without k-correction. Property splits can be specified as prop-color-hi-p50-dz0.01 to select the upper weighted color half in redshift slices of width 0.01. For more options, check the code.", default='FSFABSmagwecorr-R-20.5-umzgper-50')

input_data_group = parser.add_argument_group('input data options', description='arguments to find input data')
input_data_group.add_argument("--input_tracer", help="tracer type that subsample will come from", required=True)
input_data_group.add_argument("--basedir", help="base directory for input, a versioning structure is expected under it", default='/global/cfs/cdirs/desi/survey/catalogs/')
input_data_group.add_argument("--outdir", help="directory for output, the catalogs will be saved directly under it", default=os.environ['SCRATCH'])
input_data_group.add_argument("--version", help="catalog version for input", default='v2')
input_data_group.add_argument("--survey", help="e.g., Y1, DA2", default='DA2')
input_data_group.add_argument("--verspec", help="version for redshifts", default='loa-v1')
input_data_group.add_argument("--use_map_veto", help="string to include in full file name denoting whether map veto was applied", default='_HPmapcut')
#input_data_group.add_argument("--extra_clus_dir", help="an optional extra layer of directory structure for clustering catalog",default='')

completeness_group = parser.add_argument_group('completeness mode', description='the method for completeness weight computations')
completeness_group.add_argument("--compmd", choices=['not_altmtl', 'altmtl', 'NN'], help="use altmtl to use PROB_OBS for completeness weights in clustering catalogs", default='not_altmtl')

catalog_steps_group = parser.add_argument_group('catalog creation steps', description='options for which steps to run (set all to y to get NGC/SGC clustering catalogs output). for finer selections, keep in mind that next steps often depend on previous steps')
catalog_steps_group.add_argument("--mkfulldat", choices=['n', 'y'], help="whether to make the initial cut file that gets used throughout", default='n')
catalog_steps_group.add_argument("--clusd", choices=['n', 'y'], help="make the 'clustering' catalog intended for paircounts", default='n')
catalog_steps_group.add_argument("--clusran", choices=['n', 'y'], help="make the random clustering files; these are cut to a small subset of columns", default='n')
catalog_steps_group.add_argument("--splitGC", choices=['n', 'y'], help="convert to NGC/SGC catalogs", default='n')
catalog_steps_group.add_argument("--nz", choices=['n', 'y'], help="get n(z) for type and all subtypes (splitGC is required to have been done first)", default='n')

random_group = parser.add_argument_group('random catalogs options')
random_group.add_argument("--minr", help="minimum number for random files", default=0, type=int)
random_group.add_argument("--maxr", help="maximum number for random files (plus one), 18 (0 through 17) are available (it is worth running all in parallel, see the option below)", default=18, type=int)
random_group.add_argument("--par", choices=['y', 'n'], help="run different random numbers in parallel? (recommended for processing multiple randoms, but typically requires a compute node with more memory, should not be run in parallel on a login node)", default='y')
random_group.add_argument("--des_resamp", choices=['auto', 'y'], default='auto',
                          help="sample and normalize randoms separately in N, SnotDES and DES; auto retains the tracer default (three regions for QSO, N/S otherwise)")

imsys_group = parser.add_argument_group('imaging systematics regression options', description='options on linear regression for imaging systematics; the first two can be seen as additional catalog creation steps')
imsys_group.add_argument("--imsys_clus", choices=['n', 'y'], help="add weights for imaging systematics using eboss method, applied to clustering catalogs?", default='n')
imsys_group.add_argument("--imsys_clus_ran", choices=['n', 'y'], help="add weights for imaging systematics using eboss method, applied to clustering catalogs, to randoms?", default='n')
imsys_group.add_argument("--nran4imsys", help="number of random files to using for linear regression", default=1, type=int)
imsys_group.add_argument("--usemaps", help="the list of maps to use; defaults to what is set by globals", type=str, nargs='*', default=None)
imsys_group.add_argument("--imsys_nside", help="healpix nside used for imaging systematic regressions", default=256, type=int)
imsys_group.add_argument("--imsys_zbin", choices=['n', 'y', 'hi', 'fine'], help="use separate redshift bins for imaging systematic regressions? (choose fine for dz=0.1 bins, or hi for a wider redshift range for BGS)", default='n')


args = parser.parse_args()
common.printlog(str(args),logger)

rm = int(args.minr)
rx = int(args.maxr)

#get some parameters that depend on the tracer
mainp = main(args.input_tracer,args.verspec,survey=args.survey) #parameters contained in mainp

dchi2 = mainp.dchi2 #used for good redshift selection when making clustering catalogs
#clustering catalogs will have these redshift bounds:
zmin = mainp.zmin
zmax = mainp.zmax



#set up input directory

dirin = os.path.join(args.basedir, args.survey, 'LSS', args.verspec, 'LSScats', args.version) + '/'

lssmapdirout = dirin + 'hpmaps/' #maps for imaging systematics regressions
    
if not os.path.exists(dirin):
    raise RuntimeError('issue with '+dirin+': it does not exist')

common.printlog('running subsampling '+dirin+args.input_tracer +' catalogs according to '+args.ccut,logger)

#parse arguments to toggle options
    
mkclusdat = False
mkclusran = False
if args.clusd == 'y':
    mkclusdat = True
    
if mkclusdat:
    common.printlog('making clustering catalog for data',logger)
    
if args.clusran == 'y':
    mkclusran = True
    
if mkclusran:
    common.printlog('making clustering catalog for randoms, files '+str(rm)+ ' through '+str(rx),logger)
    common.printlog('(if running all, consider doing in parallel)',logger)  

def get_FSF_loa(indata,fsf_cols,fsf_dir='/dvs_ro/cfs/cdirs/desi/vac/dr2/fastspecfit/loa/v1.0/catalogs/',prog='bright'):
    #add the fsf_cols to the existing data based on a TARGETID match
    #works with the data model that is new as of loa
    fsl = []
    for hp in range(0,12):
        fsi = fitsio.read(fsf_dir+'fastspec-loa-main-'+prog+'-nside1-hp'+str(hp).zfill(2)+'.fits', ext='SPECPHOT', columns=fsf_cols)
        fsl.append(fsi)
    fs = np.concatenate(fsl)
    del fsl
    ol = len(indata)
    indata = join(indata,fs,keys=['TARGETID']) #note, anything missing from fastspecfit will now be missing
    del fs
    common.printlog('length before/after fastspecfit join '+str(ol)+' '+str(len(indata)),logger)
    return indata

tracer_out = args.input_tracer+args.ccut

if args.mkfulldat == 'y':

    common.printlog('reading full data file '+dirin+args.input_tracer+'_full'+args.use_map_veto+'.dat.fits',logger)
    fulldat = fitsio.read(dirin.replace('global','dvs_ro')+args.input_tracer+'_full'+args.use_map_veto+'.dat.fits')
    
    def parse_mag_range(s, negate=False):
        """Parse an absolute magnitude limit string into (bright, faint) limits.
        A single value gives a one-sided cut: '-21.35' -> (-inf, -21.35).
        Two values separated by 'to' give a two-sided cut in either order: '-22.5to-21.35' -> (-22.5, -21.35).
        negate=True flips the signs, for the unsigned values used in the FSFABSmag syntax: '20.5to22' -> (-22, -20.5)."""
        vals = [float(v) * (-1 if negate else 1) for v in s.split('to')]
        if len(vals) == 1:
            return -np.inf, vals[0]
        if len(vals) != 2:
            raise ValueError('absolute magnitude range '+s+' should have at most two values separated by "to"')
        bright, faint = sorted(vals)
        return bright, faint

    def is_mag_range(s):
        "Short check if a string can be parsed by parse_mag_range"
        try:
            parse_mag_range(s)
            return True
        except ValueError:
            return False

    #for selections based on fastspecfit; other cases can be written similarly
    if 'FSFABSmag' in args.ccut:
        #this is an example that can make subsamples based on fastspecfit absolute magnitudes
        #other critera can be added
        csplit : list[str] = args.ccut.split('-')
        bnd = csplit[1]
        abmag_bright, abmag_faint = parse_mag_range(csplit[2], negate=True) # e.g. '20.5' for M < -20.5 or '20.5to22' for -22 < M < -20.5
        common.printlog('absolute magnitude limits (before e-correction): '+str(abmag_bright)+' < M_'+bnd+' < '+str(abmag_faint),logger)
        fsf_cols = ['TARGETID','ABSMAG01_SDSS_'+bnd]
        #add more columns here based on args.ccut
        if 'umz' in args.ccut:
            fsf_cols.append('ABSMAG01_SDSS_U')
            fsf_cols.append('ABSMAG01_SDSS_Z')
            umz_str = csplit[3]
            umz_split = float(csplit[4]) #value to split on
            common.printlog('splitting on U-Z ' + 'percentile ' * ('per' in umz_str) + str(umz_split), logger)
        if 'SFR' in args.ccut:
            fsf_cols.append('SFR')
            sfr_str = csplit[3]
            sfr_split = float(csplit[4]) #value to split on
            common.printlog('splitting on SFR ' + 'percentile ' * ('per' in sfr_str) + str(sfr_split), logger)
        if 'gmr' in args.ccut:
            fsf_cols.append('ABSMAG01_SDSS_G')
            fsf_cols.append('ABSMAG01_SDSS_R')
            gmr_str = csplit[3].removeprefix('gmr') # remove the 'gmr' prefix to prevent issues with the g/l logic below for greater/less than
            gmr_split = float(csplit[4]) #value to split on
            common.printlog('splitting on G-R ' + 'percentile ' * ('per' in gmr_str) + str(gmr_split), logger)
        common.printlog('about to get columns from fastspecfit '+str(fsf_cols),logger)
        fulldat = get_FSF_loa(fulldat,fsf_cols)
        ecorr = 0 # doesn't need to be an array at this point
        if 'ecorr' in args.ccut:
            ecorr = -0.8*(fulldat['Z_not4clus']-0.1) #seemed best here for getting constant n(z) /global/cfs/cdirs/desi/survey/catalogs/DA2/analysis/loa-v1/LSScats/BGS_explore.ipynb
        sel = fulldat['ABSMAG01_SDSS_'+bnd] < abmag_faint + ecorr
        sel &= fulldat['ABSMAG01_SDSS_'+bnd] > abmag_bright + ecorr # no-op for a one-sided cut (abmag_bright = -inf)
        del ecorr # delete arrays to free memory, no longer used
        common.printlog('length after Absmag selection '+str(np.sum(sel)),logger)
        if 'SFR' in args.ccut: # perform SFR cut
            if 'per' in sfr_str: # 'per' for percentile; otherwise, use the value directly
                sfr_split = np.percentile(fulldat[sel]['SFR'], sfr_split)
            sel_sfr = fulldat['SFR'] > sfr_split
            if 'g' in sfr_str: #'g' for greater than
                sel &= sel_sfr
            else:
                sel &= ~sel_sfr
            common.printlog('length after SFR selection '+str(np.sum(sel)),logger)
            del sel_sfr # delete arrays to free memory, no longer used
        if 'umz' in args.ccut: # perform U-Z color cut
            if 'per' in umz_str: # 'per' for percentile; otherwise, use the value directly
                umz_split = np.percentile((fulldat[sel]['ABSMAG01_SDSS_U']-fulldat[sel]['ABSMAG01_SDSS_Z']), umz_split)
            sel_umz = (fulldat['ABSMAG01_SDSS_U']-fulldat['ABSMAG01_SDSS_Z']) > umz_split
            if 'g' in umz_str: #'g' for greater than
                sel &= sel_umz
            else:
                sel &= ~sel_umz
            common.printlog('length after UMZ selection '+str(np.sum(sel)),logger)
            del sel_umz # delete arrays to free memory, no longer used
        if 'gmr' in args.ccut: # perform G-R color cut
            if 'per' in gmr_str: # 'per' for percentile; otherwise, use the value directly
                gmr_split = np.percentile((fulldat[sel]['ABSMAG01_SDSS_G']-fulldat[sel]['ABSMAG01_SDSS_R']), gmr_split)
            sel_gmr = (fulldat['ABSMAG01_SDSS_G']-fulldat['ABSMAG01_SDSS_R']) > gmr_split
            if 'g' in gmr_str: # 'g' for greater than; 'gmr' prefix was removed earlier to avoid confusion with this logic
                sel &= sel_gmr
            else:
                sel &= ~sel_gmr
            common.printlog('length after GMR selection '+str(np.sum(sel)),logger)
            del sel_gmr # delete arrays to free memory, no longer used

    # add `elif`s for any additional selections here
        
    elif args.ccut.startswith('prop-'):
        from LSS.property_splits import parse_cut, photometric_regions, select_property

        parse_cut(args.ccut)
        parent_dir = 'PIP' if args.compmd == 'altmtl' else 'nonKP'
        parent = []
        for region in ['NGC', 'SGC']:
            filename = os.path.join(dirin, parent_dir, args.input_tracer + '_' + region + '_clustering.dat.fits')
            common.printlog('reading parent clustering catalog ' + filename, logger)
            parent.append(fitsio.read(filename.replace('global', 'dvs_ro'),
                                      columns=['TARGETID', 'Z', 'WEIGHT']))
        parent = np.concatenate(parent)
        regions_full = photometric_regions(fulldat)
        sel = select_property(fulldat, parent, args.input_tracer, args.ccut,
                              regions_full, zmin, zmax)
        common.printlog('length after property selection ' + str(np.sum(sel)), logger)
        del parent, regions_full

    elif is_mag_range(args.ccut): # supports one- or two-sided absolute magnitude cuts without k-correction.
        mag_bright, mag_faint = parse_mag_range(args.ccut)
        # might want to check that the float value is negative or within some reasonable range, although it probably depends on the tracer and redshift range
        common.printlog('applying the '+args.ccut+' selection on absolute magnitude without k-correction',logger)
        from LSS.tabulated_cosmo import TabulatedDESI
        cosmo = TabulatedDESI()
        dis_dc = cosmo.comoving_radial_distance
        z2use = np.copy(fulldat['Z_not4clus'])
        selz = z2use <= 0
        selz |= z2use > 2
        z2use[selz] = 2
        dm = 5.*np.log10(dis_dc(z2use)*(1.+z2use)) + 25.
        cfluxr = fulldat['FLUX_R']/fulldat['MW_TRANSMISSION_R']
        r_dered = 22.5 - 2.5*np.log10(cfluxr)
        abr = r_dered -dm
        sel = abr < mag_faint
        sel &= abr > mag_bright # no-op for a one-sided cut (mag_bright = -inf)
        sel &= z2use < 2
        del z2use, selz, dm, cfluxr, r_dered, abr # delete arrays to free memory, no longer used

    elif args.ccut.startswith('zcmb') and is_mag_range(args.ccut[len('zcmb'):]): # like the above absolute magnitude cut without k-correction, but with redshifts corrected to the CMB frame
        # might want to check that the float value is negative or within some reasonable range, although it probably depends on the tracer and redshift range
        ccut_mag_str = args.ccut[len('zcmb'):]
        mag_bright, mag_faint = parse_mag_range(ccut_mag_str)
        common.printlog('applying the '+ccut_mag_str+' selection on absolute magnitude without k-correction and correcting redshifts to the cmb frame',logger)
        tracer_out = tracer_out.replace('zcmb'+ccut_mag_str, ccut_mag_str+'_zcmb')
        from LSS.tabulated_cosmo import TabulatedDESI
        cosmo = TabulatedDESI()
        dis_dc = cosmo.comoving_radial_distance
        fulldat = Table(fulldat)
        zcmb = common.get_zcmbdipole(fulldat['RA'],fulldat['DEC'])
        newz = (1+fulldat['Z_not4clus'])*(1+zcmb)-1
        fulldat['Z_not4clus'] = newz

        z2use = np.copy(fulldat['Z_not4clus'])
        selz = z2use <= 0
        selz |= z2use > 2
        z2use[selz] = 2
        dm = 5.*np.log10(dis_dc(z2use)*(1.+z2use)) + 25.
        cfluxr = fulldat['FLUX_R']/fulldat['MW_TRANSMISSION_R']
        r_dered = 22.5 - 2.5*np.log10(cfluxr)
        abr = r_dered -dm
        sel = abr < mag_faint
        sel &= abr > mag_bright # no-op for a one-sided cut (mag_bright = -inf)
        sel &= z2use < 2
        del zcmb, newz, z2use, selz, dm, cfluxr, r_dered, abr # delete arrays to free memory, no longer used
    elif args.ccut == 'stQSO':
        sel = fulldat['SPECTYPE'] == 'QSO'
    else:
        raise ValueError(args.ccut+' should not have made it here, whatever you entered for --ccut did not trigger a cut, check code')
    
    # write output to new "full" catalog at your defined location
    fout = args.outdir+'/'+tracer_out+'_full'+args.use_map_veto+'.dat.fits'
    common.write_LSS_scratchcp(fulldat[sel],fout,logger=logger)
    del fulldat, sel # delete arrays to free memory, no longer used
    
    
#create "clustering" catalogs for data with no NGC/SGC split or FKP weights 
#needs to happen before randoms so randoms can get z and weights
weightileloc=True
if args.compmd == 'altmtl':
    weightileloc = False
redo_fracz=False
NN = False
nzcompmd = 'ran'
if args.compmd == 'altmtl':
    nzcompmd = 'altmtl' # as in mkCat_main.py: PROB_OBS already accounts for FRAC_TLOBS_TILES, so it should not enter random weights, n(z) area or NX
if args.compmd == 'NN':
    redo_fracz=True
    NN = True
    nzcompmd = 'dat'
    common.printlog('Using nearest neighbor for completeness weight instead of FRAC_TLOBS_TILES on randoms',logger)
    #common.printlog('recalculating FRACZ_TILELOCID weight from masked data',logger)

    
    
    
if mkclusdat:
    common.printlog('about to start mkclusdat',logger)
    ct.mkclusdat(args.outdir+'/'+tracer_out,redo_fracz=redo_fracz,NN=NN,weighttileloc=weightileloc,tp=tracer_out,dchi2=dchi2,zmin=zmin,zmax=zmax,use_map_veto=args.use_map_veto,logger=logger)

#make clustering catalogs for randoms
rcols=['Z','WEIGHT','WEIGHT_SYS','WEIGHT_COMP','WEIGHT_ZFAIL','TARGETID_DATA'] #columns to make sure are in the randoms
inds = np.arange(rm,rx)
if mkclusran:
    ranin = dirin.replace('global','dvs_ro') + args.input_tracer +'_'

    clus_arrays = [fitsio.read(args.outdir.replace('global','dvs_ro')+'/'+tracer_out+'_clustering.dat.fits')]
    def _parfun_cr(ii):
        ct.mkclusran(ranin,args.outdir+'/'+tracer_out+'_',ii,rcols=rcols,clus_arrays=clus_arrays,use_map_veto=args.use_map_veto,compmd=nzcompmd,logger=logger,tp=args.input_tracer,des_resamp=args.des_resamp == 'y')
    if args.par == 'y':
        from multiprocessing import Pool
        with Pool() as pool:
            res = pool.map(_parfun_cr, inds)

    else:
        for ii in inds:#range(rm,rx):
            _parfun_cr(ii)
    del clus_arrays # free memory, this one is no longer used

#define P0 value used for fiducial FKP weights and dz used for creating n(z)
if tracer_out[:3] == 'QSO':
    dz = 0.02
    P0 = 6000    
else:    
    dz = 0.01

if tracer_out[:3] == 'LRG':
    P0 = 10000
if tracer_out[:3] == 'ELG':
    P0 = 4000
if tracer_out[:3] == 'BGS':
    P0 = 7000

nran = rx-rm
regions = ['NGC', 'SGC']

#function to take a file and split it NGC/SGC
def splitGC(flroot,datran='.dat',rann=0):
    import LSS.common_tools as common
    # from astropy.coordinates import SkyCoord
    # import astropy.units as u
    app = 'clustering'+datran+'.fits'
    if datran == '.ran':
        app = str(rann)+'_clustering'+datran+'.fits'

    fn = Table(fitsio.read(flroot.replace('global','dvs_ro') +app))
    sel_ngc = common.splitGC(fn)#gc.b > 0
    outf_ngc = flroot+'NGC_'+app
    common.write_LSS_scratchcp(fn[sel_ngc],outf_ngc,logger=logger)
    outf_sgc = flroot+'SGC_'+app
    common.write_LSS_scratchcp(fn[~sel_ngc],outf_sgc,logger=logger)


dirout = args.outdir #just because original copied code used dirout

#split catalogs NGC/SGC
if args.splitGC == 'y':
    fb = dirout+'/'+tracer_out+'_'
    splitGC(fb,'.dat')
    def _spran(rann):
        splitGC(fb,'.ran',rann)
    inds = np.arange(nran)
    if args.par == 'y':
        from multiprocessing import Pool
        with Pool() as pool:
            res = pool.map(_spran, inds)
    else:
        for rn in inds:#range(rm,rx):
             _spran(rn)

#this 1) calculates the n(z) for the sample
#2) adds the n(z) as a function of completeness to the catalogs (column NX)
#3) calculates the FKP weights based on NX
#4) refactors the weights (section 8.2 of the KP3 paper arXiv:2411.12020)
#5) writes the NGC/SGC clustering catalogs back out for data and randoms
#It needs to take inputs for completeness and mean weight as a function of NTILE, of the non-subsampled catalog, so that the angular upweighting option can remain consistent
def get_ntile_info(clus_orig_fname):
    fd = fitsio.read(clus_orig_fname.replace('global','dvs_ro'), columns=['NTILE', 'WEIGHT_COMP', 'FRAC_TLOBS_TILES'])
    weight_ntl = np.bincount(fd['NTILE']-1, weights=fd['WEIGHT_COMP']) / np.bincount(fd['NTILE']-1) # mean of WEIGHT_COMP for each (positive integer) NTILE in the data. Note that the NTILE values are shifted down by 1 to avoid guaranteed division by zero for NTILE=0
    comp_ntl = 1 / weight_ntl # the completeness is the inverse of the mean weight (for each NTILE). Indexed by NTILE-1
    if args.compmd != 'altmtl' and args.compmd != 'NN':
        fttl = np.bincount(fd['NTILE']-1, weights=fd['FRAC_TLOBS_TILES']) / np.bincount(fd['NTILE']-1) # mean of FRAC_TLOBS_TILES for each (positive integer) NTILE in data (although shouldn't this be computed in randoms?). Note that the NTILE values are shifted down by 1 to avoid guaranteed division by zero for NTILE=0
        comp_ntl *= fttl # if not using altmtl, also multiply by the mean FRAC_TLOBS_TILES for each NTILE to get the completeness. Both are indexed by NTILE-1
    return comp_ntl, weight_ntl # both are indexed by NTILE-1 as common.addnbar expects

def get_ntile_info_from_full(full_orig_fname, tp, reg, ismock=False):
    columns = ['RA', 'DEC', 'NTILE']
    if tp[:3] == 'QSO': columns += ['Z', 'ZWARN']
    if tp[:3] == 'ELG': columns += ['ZWARN', 'o2c', 'LOCATION_ASSIGNED']
    if tp[:3] == 'LRG' or tp[:3] == 'LGE': columns += ['Z', 'ZWARN', 'DELTACHI2']
    if tp[:3] == 'BGS': columns += ['ZWARN', 'DELTACHI2']
    if ismock: columns += ['TARGETID']
    columns += ['FRACZ_TILELOCID', 'FRAC_TLOBS_TILES'] if weightileloc else ['PROB_OBS']
    if args.compmd == 'NN':
       columns += ['NEW_WEIGHTFRACZ']
    ff = fitsio.read(full_orig_fname.replace('global','dvs_ro'), columns=columns)
    # select region (NGC/SGC)
    sel = common.splitGC(ff)
    if reg == 'SGC': sel = ~sel
    ff = ff[sel]
    del sel
    # define "good z" cuts from the full catalog to the clustering catalog, based on the tracer type, in accordance with the mkclusdat function
    if tp[:3] == 'QSO':
        #good redshifts are currently just the ones that should have been defined in the QSO file when merged in full
        wz = ff['Z']*0 == 0
        wz &= ff['Z'] != 999999
        wz &= ff['Z'] != 1.e20
        wz &= ff['ZWARN'] != 999999
        if ismock:
            wz &= ff['TARGETID'] < 419430400000000
    if tp[:3] == 'ELG':
        wz = ff['ZWARN']*0 == 0
        wz &= ff['ZWARN'] != 999999
        if dchi2 is not None:
            wz &= ff['o2c'] > dchi2
        wz &= ff['LOCATION_ASSIGNED'] == 1
        if ismock:
            wz &= ff['TARGETID'] < 838860800000000
    if tp[:3] == 'LRG' or tp[:3] == 'LGE':
        print('applying extra cut for LRGs')
        # Custom DELTACHI2 vs z cut from Rongpu
        wz = ff['ZWARN'] == 0
        wz &= ff['ZWARN']*0 == 0
        wz &= ff['ZWARN'] != 999999
        if ismock:
            wz &= ff['Z']<1.5
        else:
            if dchi2 is not None:
                from LSS import ssr_tools
                selg = ssr_tools.LRG_goodz(ff)
                wz &= selg
    if tp[:3] == 'BGS':
        wz = ff['ZWARN'] == 0
        wz &= ff['ZWARN']*0 == 0
        wz &= ff['ZWARN'] != 999999
        if dchi2 is not None:
            wz &= ff['DELTACHI2'] > dchi2
    ff = ff[wz] # apply the "good z" cut to get the same objects as in the clustering catalog
    del wz
    if args.compmd == 'NN':
        weights_comp = ff['NEW_WEIGHTFRACZ']
    elif  weightileloc:
        weights_comp = 1./ff['FRACZ_TILELOCID'] 
    else:
        weights_comp = 129/(1+128*ff['PROB_OBS']) # compute WEIGHT_COMP in accordance with the mkclusdat function
    weight_ntl = np.bincount(ff['NTILE']-1, weights=weights_comp) / np.bincount(ff['NTILE']-1) # mean of WEIGHT_COMP for each (positive integer) NTILE in the data. Note that the NTILE values are shifted down by 1 to avoid guaranteed division by zero for NTILE=0
    comp_ntl = 1 / weight_ntl # the completeness is the inverse of the mean weight (for each NTILE). Indexed by NTILE-1
    if args.compmd != 'altmtl':
        fttl = np.bincount(ff['NTILE']-1, weights=ff['FRAC_TLOBS_TILES']) / np.bincount(ff['NTILE']-1) # mean of FRAC_TLOBS_TILES for each (positive integer) NTILE in data (although shouldn't this be computed in randoms?). Note that the NTILE values are shifted down by 1 to avoid guaranteed division by zero for NTILE=0
        comp_ntl *= fttl # if not using altmtl, also multiply by the mean FRAC_TLOBS_TILES for each NTILE to get the completeness. Both are indexed by NTILE-1
    return comp_ntl, weight_ntl # both are indexed by NTILE-1 as common.addnbar expects
 
if args.nz == 'y':
    for reg in regions:#allreg:
        #file names
        fb = dirout+'/'+tracer_out+'_'+reg
        fcr = fb+'_0_clustering.ran.fits'
        fcd = fb+'_clustering.dat.fits'
        fout = fb+'_nz.txt'
        #make n(z)
        common.mknz(fcd,fcr,fout,bs=dz,zmin=zmin,zmax=zmax,compmd=nzcompmd)
        #do steps 2-5 above
        extra_dir = 'nonKP'
        if args.compmd == 'altmtl':
            extra_dir = 'PIP'
        clus_orig = dirin+'/'+extra_dir+'/'+args.input_tracer+'_'+reg+'_clustering.dat.fits' # use original uncut data to get info for consistency / so that angular upweighting can be weighted consistently (for altmtl/PIP)
        if os.path.isfile(clus_orig): # use clustering catalog if it exists (then the process is simpler)
            comp_ntl, weight_ntl = get_ntile_info(clus_orig)
        else: # if the clustering catalog does not exist, use the full catalog to get the NTILE info (particularly for DR3 BGS)
            comp_ntl, weight_ntl = get_ntile_info_from_full(dirin+args.input_tracer+'_full'+args.use_map_veto+'.dat.fits', tp=args.input_tracer, reg=reg)
        common.addnbar(fb,bs=dz,zmin=zmin,zmax=zmax,P0=P0,nran=nran,par=args.par,compmd=nzcompmd,comp_ntl=comp_ntl,weight_ntl=weight_ntl,logger=logger)

# determine linear weights for imaging systematics
# this is new for doing after the fact based on clustering catalogs
if args.imsys_clus == 'y':
    #import package
    from LSS.imaging import densvar
    import numpy.lib.recfunctions as rfn
    
    #setup redshift bins to use for regressions; you might find something else works better!
    if args.input_tracer[:3] == 'ELG':
        if args.imsys_zbin == 'y':
            zrl = [(0.8,1.1),(1.1,1.6)]
        else:
            zrl = [(0.8,1.6)]
        zsysmin = 0.8
        zsysmax = 1.6
    if args.input_tracer[:3] == 'QSO':
        if args.imsys_zbin == 'y':
            zrl = [(0.8,1.3),(1.3,2.1),(2.1,3.5)] 
        else:
            zrl = [(0.8,3.5)]   
        zsysmin = 0.8
        zsysmax = 3.5
    if args.input_tracer[:3] == 'LRG':
        if args.imsys_zbin == 'y':
            zrl = [(0.4,0.6),(0.6,0.8),(0.8,1.1)] 
        else:
            zrl = [(0.4,1.1)]  
        zsysmin = 0.4
        zsysmax = 1.1
    if args.input_tracer[:3] == 'BGS':
        if args.imsys_zbin == 'hi':
            zrl = [(0,0.5)]
        elif args.imsys_zbin == 'y':
            zrl = [(0,0.3),(0.3,0.5)]    
        else:
            zrl = [(0.1,0.4)]
        zsysmin = 0.1
        zsysmax = 0.4

    if args.imsys_zbin == 'fine':
        dz = 0.1
        zm = zsysmin
        zrl = []
        while zm < zsysmax:
            zx = round(zm + dz, 1)
            zrl.append((zm, zx))
            zm = zx

    common.printlog('the redshift bins that will be fit are '+str(zrl), logger)

    
    #get maps to regress against
    if args.usemaps == None:
        fit_maps = mainp.fit_maps
    else:
        fit_maps = [mapn for mapn in args.usemaps]

    # fiducial column name for imaging systematics weights
    syscol = 'WEIGHT_IMLIN_CLUS'
    #get NGC/SGC catalogs and stack them (weights will be fit splitting the data into different photometric regions)
    fname = os.path.join(dirout, tracer_out+'_NGC_clustering.dat.fits')
    dat_ngc = Table(fitsio.read(fname.replace('global','dvs_ro')))
    if syscol in dat_ngc.colnames:
        dat_ngc.remove_column(syscol)
    fname = os.path.join(dirout, tracer_out+'_SGC_clustering.dat.fits')
    dat_sgc = Table(fitsio.read(fname.replace('global','dvs_ro')))
    if syscol in dat_sgc.colnames:
        dat_sgc.remove_column(syscol)
    dat = vstack([dat_sgc,dat_ngc])
    #foutname = os.path.join(dirout, tracer_clus+'_clustering.dat.fits')
    #get randoms
    ranl = []
    for i in range(0,args.nran4imsys):
        ran = fitsio.read(os.path.join(dirout.replace('global','dvs_ro'), tracer_out+'_NGC_'+str(i)+'_clustering.ran.fits'))
        ranl.append(ran)
        ran = fitsio.read(os.path.join(dirout.replace('global','dvs_ro'), tracer_out+'_SGC_'+str(i)+'_clustering.ran.fits'))
        ranl.append(ran)
    # ensure that randoms either all have this column or all don't, otherwise the concatenation will fail. the mix may result from previously performed imaging systematics added to randoms with some randoms having been processed and some not
    ran_has_syscol = [syscol in rfn.get_names_flat(ran.dtype) for ran in ranl]
    if not all(ran_has_syscol):
        for i in range(len(ranl)):
            if ran_has_syscol[i]:
                ranl[i] = rfn.rec_drop_fields(ranl[i], [syscol]) # drop the column from any randoms that have it, so that all randoms should have the same columns for concatenation
    rands = np.concatenate(ranl)
    del ranl # delete arrays to free memory, no longer used
    
    # initialize the fiducial column name for weights as 1
    dat[syscol] = np.ones(len(dat))
    #photometric regions
    regl = ['S','N']
    if args.input_tracer[:3] == 'QSO':
        regl = ['DES','SnotDES','N']
    
    #do fit looping over regions and redshift bins
    for reg in regl:
        #handling for loading maps of potential systematics to regress against
        regu = reg
        if reg == 'DES' or reg == 'SnotDES':
            regu = 'S'
        mptr = args.input_tracer
        if args.input_tracer[:3] == 'BGS':
            mptr = 'BGS_BRIGHT' #bright and any/faint cover the same footprint so the same map is used for both
        pwf = lssmapdirout+mptr+'_mapprops_healpix_nested_nside256_'+regu+'.fits'
        sys_tab = Table.read(pwf)
        cols = list(sys_tab.dtype.names)
        for col in cols:
            #apply extinction corrections to depth to get total depth estimate
            if 'DEPTH' in col:
                bnd = col.split('_')[-1]
                sys_tab[col] *= 10**(-0.4*common.ext_coeff[bnd]*sys_tab['EBV'])
        #Delta EBV using DESI EBV maps
        debv = common.get_debv()
        for ec in ['GR','RZ']:
            if 'EBV_DIFF_'+ec in fit_maps: 
                sys_tab['EBV_DIFF_'+ec] = debv['EBV_DIFF_'+ec]
        del debv # delete arrays to free memory, no longer used
        
        selr = rands['PHOTSYS'] == reg

        for zr in zrl:
            zmin = zr[0]
            zmax = zr[1]
            
            common.printlog('getting weights for region '+reg+' and '+str(zmin)+'<z<'+str(zmax),logger)
            if args.input_tracer == 'LRG' and args.usemaps == None:
                if reg == 'N':
                    fitmapsbin = fit_maps
                else:
                    if zmax == 0.6:
                        fitmapsbin = mainp.fit_maps46s
                    if zmax == 0.8:
                        fitmapsbin = mainp.fit_maps68s
                    if zmax == 1.1:
                        fitmapsbin = mainp.fit_maps81s
            else:
                fitmapsbin = fit_maps
            use_maps = fitmapsbin
            #now, everything in place to actually perform regression for this reg and zbin
            wsysl = densvar.get_imweight(dat,rands,zmin,zmax,reg,fitmapsbin,use_maps,sys_tab=sys_tab,zcol='Z',modoutname = dirout+'/'+tracer_out+'_'+reg+'_'+str(zmin)+str(zmax)+'_linfitparam.txt',figname=dirout+'/'+tracer_out+'_'+reg+'_'+str(zmin)+str(zmax)+'_linclusimsysfit.png',wtmd='clus')
            #we want to update the weights for the selection of data just input to the regression
            sel = wsysl != 1 
            dat[syscol][sel] = wsysl[sel]
            del wsysl # delete arrays to free memory, no longer used
        del sys_tab # delete arrays to free memory, no longer used
    #attach data to NGC/SGC catalogs, write those out
    #we will do a join
    dat.keep_columns(['TARGETID',syscol])
    
    dat_ngc = join(dat_ngc,dat,keys=['TARGETID'])
    #apply weight to final weight columns, remove any previous weighting
    dat_ngc['WEIGHT'] /= dat_ngc['WEIGHT_SYS']
    dat_ngc['WEIGHT_SYS'] = dat_ngc[syscol]
    dat_ngc['WEIGHT'] *= dat_ngc['WEIGHT_SYS']
    #write out NGC
    common.write_LSS_scratchcp(dat_ngc,os.path.join(dirout, tracer_out+'_NGC_clustering.dat.fits'),logger=logger)
    #do SGC
    dat_sgc = join(dat_sgc,dat,keys=['TARGETID'])
    #apply weight to final weight columns
    dat_sgc['WEIGHT'] /= dat_sgc['WEIGHT_SYS']
    dat_sgc['WEIGHT_SYS'] = dat_sgc[syscol]
    dat_sgc['WEIGHT'] *= dat_sgc['WEIGHT_SYS']
    #write out SGC
    common.write_LSS_scratchcp(dat_sgc,os.path.join(dirout, tracer_out+'_SGC_clustering.dat.fits'),logger=logger)
    del dat_ngc, dat_sgc, dat, rands # delete arrays to free memory, no longer used

#column needs to be added to randoms
if args.imsys_clus_ran == 'y':
    #do randoms
    syscol = 'WEIGHT_IMLIN_CLUS'
    fname = os.path.join(dirout, tracer_out+'_NGC_clustering.dat.fits')
    dat_ngc = Table(fitsio.read(fname,columns=['TARGETID',syscol]))
    fname = os.path.join(dirout, tracer_out+'_SGC_clustering.dat.fits')
    dat_sgc = Table(fitsio.read(fname,columns=['TARGETID',syscol]))
    dat = vstack([dat_sgc,dat_ngc])
    del dat_ngc, dat_sgc # delete arrays to free memory, no longer used
    dat.rename_column('TARGETID','TARGETID_DATA') #randoms have their weights modulated based on the data used for the redshift
    regl = ['NGC','SGC']
    def _add2ran(rann):
        for reg in regl:
            ran_fn = os.path.join(dirout, tracer_out+'_'+reg+'_'+str(rann)+'_clustering.ran.fits')
            ran = Table(fitsio.read(ran_fn))
            if syscol in ran.colnames:
                ran.remove_column(syscol)
            ran = join(ran,dat,keys=['TARGETID_DATA'])
            ran['WEIGHT'] /= ran['WEIGHT_SYS'] #remove effect of any original weighting
            ran['WEIGHT'] *= ran[syscol]
            ran['WEIGHT_SYS'] = ran[syscol]
            common.write_LSS_scratchcp(ran,ran_fn,logger=logger)

    if args.par == 'y':
        from multiprocessing import Pool
        with Pool() as pool:
            res = pool.map(_add2ran, inds)
    else:
        for rn in inds:#range(rm,rx):
             _add2ran(rn)
    del dat # delete arrays to free memory, no longer used (probably useless at the end of the script, but just in case e.g. there is more code added later)

