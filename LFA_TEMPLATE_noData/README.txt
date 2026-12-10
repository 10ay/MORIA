LFA_TEMPLATE -- Roman lens flux analysis (MORIA port)
================================================================
The code and checklists of the pipeline, with no data or outputs, for
full-chip Roman WFI images in F146, F213 and F087.

New target:
   $ cd /Users/skterry/Desktop/quick_com_analysis
   $ cp -R LFA_TEMPLATE <TARGET>_LFA
then follow <TARGET>_LFA/00.commands, 01.commands, ... 06.commands in
order.  Every script is already in its module directory.

   00.DATA/<F>/ASDFs/   download the *_cal.asdf + *_wcs.asdf here
   00.DATA/             target_info.py (where is the target, which
                        detector), make_dumo_fits.py (SCI = data + dumo)
   01.XYM/<F>           rst1pass catalogs, xym2mat/xym2bar, master list
   02.CMD               CMD and the PSF / reference / calibration stars
   03.LOC_TRANS/<F>     local transformations, pixel extraction
   04.EXTRACT_PSF/<F>   neighbor subtraction, empirical PSF
   06.FIT/<F>           1- and 2-star MCMC fits of the target
   xym_source_files     the 01.XYM scripts (copied into 01.XYM/<F>)
