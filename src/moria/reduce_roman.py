"""
MORIA for Roman

The functions are in the order of the pipeline. Each section says which notebook
uses it, and every function says where it is used.

LFA_TEMPLATE_noData scripts that have been changed:

1. img2sam_roman.F (makes outputq.fits):
    - Original script stopped with "THE EXPOSURES DO NOT ALL HAVE THE SAME STDGDC FILE". 
    - I changed it to read one STDGDC file per exposure. It reads the corrected-to-raw distortion arrays of every different GDC file. 

2. img2extract_roman_psflist.F (Used in 03.LOC_TRANS. Same fix as above). 

3. make_IN_files.src (03.LOC_TRANS): the cut-out box is centered on the target in each catalog, using RA, Dec, since the target is at different pixels on each detector.

4. The PSF of each exposure:
   - a new library_psfs.py writes IN.library_psf, the library PSF of each exposure's detector;
   - subtract_neighbors.py, uvp2psf_roman.F and uvp2tri_roman.F use PSF_m = PSF + s × (lib_m − lib_1) for each exposure. This was also mostly Sean, but I        changed a few things.
   
5. reduce_roman.py: keep_only_detector("all"), and move_other_pointings_to_trash.

"""
import contextlib
import csv
import io
import os
import shutil
import subprocess
import sys
import urllib.error
import urllib.request
import warnings
from concurrent.futures import ThreadPoolExecutor
from multiprocessing import Pool, current_process
from pathlib import Path

import asdf
import astropy.units as u
import emcee
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.utils.data import download_file as astropy_download_file
from astropy.visualization import AsinhStretch, ImageNormalize, PercentileInterval
from astropy.wcs import WCS
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.offsetbox import AnchoredOffsetbox, DrawingArea
from matplotlib.patches import FancyArrowPatch
from scipy.optimize import minimize, nnls
from scipy.spatial import cKDTree
from moria import roman_gdc

# synphot and stsynphot (Vega magnitudes) read the filter curves and the Vega spectrum
# from STScI and cache them, unless PYSYN_CDBS points to a local copy
os.environ.setdefault("PYSYN_CDBS", "https://ssb.stsci.edu/trds/")
###################################################
### Settings and small tools used by every step ###
###################################################
libr_url = "https://www.stsci.edu/~jayander/RST1PASS/LIB"    # Jay Anderson's library PSFs and GDCs
# Filters whose library PSF has another name. F146 has a strong color dependence and
# the library has no F146 PSF, only color slices in STDPSFs/F146/, B146 ("blue",
# instrumental F087-F213 = -2.0) and G146 ("green", F087-F213 = -0.5). We use G146.
psf_name_of_filter = {"F146": "G146"}
rst1pass_path = Path(__file__).parent / "fortran_compile" / "rst1pass.e"
# non-binary flag colours (as nb() in github.com/cgallinger/pride_palettes)
nb_cmap = LinearSegmentedColormap.from_list("nb", ["#000000", "#9C59D1", "#BFBFBF", "#FFF430"])

def run_script(folder, command, log_name):
    """
    Run one template script (or command) in folder with zsh, as in the .commands
    files. What it prints goes to folder/log_name and is printed here too.
    Returns True if it worked.

    Used in: extract_psf_1, extract_psf_2, loc_trans, plot_corners, plot_joint_corners, run_fit.
    """
    settings = dict(os.environ)
    settings["LC_ALL"] = "C"
    log_file = Path(folder) / log_name
    with open(log_file, "w") as log:
        result = subprocess.run(["zsh", "-c", command], cwd=folder, env=settings,
                                stdout=log, stderr=subprocess.STDOUT)
    output = log_file.read_text(errors="replace")
    for line in output.splitlines():
        print("  " + line)
    # run_xym2mat.src does not stop with an error, it prints PROBLEM
    return result.returncode == 0 and "PROBLEM" not in output


def download_file(url, file):
    """
    Download url into file, unless the file is already there.
    Returns False if the file is not on the website (HTTP 404), True otherwise.

    Used in: download_library_files.
    """
    if file.exists():
        return True
    file.parent.mkdir(parents=True, exist_ok=True)
    print("Downloading file:", file.name)
    # download into a temporary name first
    temporary_file = file.with_name(file.name + ".part")
    try:
        urllib.request.urlretrieve(url, temporary_file)
    except urllib.error.HTTPError as error:
        temporary_file.unlink(missing_ok=True)
        if error.code == 404:
            print("Not on the library website:", file.name)
            return False
        raise
    temporary_file.rename(file)
    return True


def move_file(file, destination_folder):
    """
    Move a file into destination_folder (replacing a file of the same name there).

    Used in: keep_only_detector, move_folder, move_images_without_psf, move_other_pointings_to_trash.
    """
    destination_folder.mkdir(parents=True, exist_ok=True)
    shutil.move(str(file), str(destination_folder / file.name))


def move_folder(folder, destination):
    """
    Move a whole folder to destination. If destination already exists (from an
    earlier run), the contents are moved into it, replacing files of the same name.

    Used in: move_images_without_psf, move_other_pointings_to_trash.
    """
    if not destination.exists():
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.move(str(folder), str(destination))
        return
    for item in folder.iterdir():
        if item.is_dir():
            move_folder(item, destination / item.name)
        else:
            move_file(item, destination)
    folder.rmdir()


def count_stars(star_list):
    """
    The number of stars in an rst1pass star list.

    Used in: copy_matchup_files, count_psf_stars, mcmc_burn_in, run_all_src, run_rst1pass.
    """
    n_stars = 0
    with open(star_list, errors="replace") as file:
        for line in file:
            if line.strip() and not line.startswith("#"):
                n_stars = n_stars + 1
    return n_stars


def is_number(word):
    """
    True if word (bytes) is a number.

    Used in: clean_star_list.
    """
    try:
        float(word)
        return True
    except ValueError:
        return False


def set_line(script, start, new_line):
    """
    Replace the line of a script that starts with start by new_line.
    The template scripts have F146 written in them as the master filter
    (MASTERLIST=../../02.CMD/MATCHUP.F146.XYM.02 in make_IN_files.src).

    Used in: extract_psf_1, loc_trans.
    """
    lines = Path(script).read_text().splitlines(keepends=True)
    for i, line in enumerate(lines):
        if line.startswith(start):
            lines[i] = new_line + "\n"
    Path(script).write_text("".join(lines))


def detector_of(file):
    """
    The detector of an image from its file name (..._wfi10_f213_cal.fits gives WFI10).

    Used in: find_target, keep_only_detector, move_other_pointings_to_trash, name_the_stack, run_rst1pass, write_rst1pass_script.
    """
    return Path(file).name.split("_")[2].upper()


def filter_of(image):
    """
    The filter of an image from its file name (..._wfi02_f213_cal.fits gives F213).

    Used in: move_other_pointings_to_trash.
    """
    return Path(image).name.split("_")[3].upper()


def filters_with_images(directory):
    """
    The filters with _cal.fits images in 00.DATA.

    Used in: 00.output_stacks.ipynb (STEP 4), choose_master_filter, copy_matchup_files, find_target, make_matchup_files, run_rst1pass, write_rst1pass_script.
    """
    filters = []
    for filter_folder in sorted((Path(directory) / "00.DATA").glob("F*")):
        if len(list(filter_folder.glob("*_cal.fits"))) > 0:
            filters.append(filter_folder.name)
    return filters


def choose_master_filter(directory, preferred="F213"):
    """
    The master filter is the filter with the most images. If several filters
    have the most images, the preferred one is chosen.

    Used in: 00.output_stacks.ipynb (STEP 2, STEP 2b, STEP 4), 01.cmd_diagram.ipynb (first cells), 02.creating_psf.ipynb (first cells), 03.fitting_psfs.ipynb (first cells).
    """
    n_images = {}
    for filter_name in filters_with_images(directory):
        images = list((Path(directory) / "00.DATA" / filter_name).glob("*_cal.fits"))
        n_images[filter_name] = len(images)
    most = max(n_images.values())
    filters_with_most = [f for f in n_images if n_images[f] == most]
    if preferred in filters_with_most:
        master_filter = preferred
    else:
        master_filter = filters_with_most[0]
    print("Images Per Filter:", n_images)
    print("The 'Master' filter:", master_filter)
    return master_filter


def filters_master_first(directory, master_filter):
    """
    The filters of 02.CMD/, the master first, then the others from blue to red.

    Used in: 02.creating_psf.ipynb (Step 3), 03.fitting_psfs.ipynb (Step 9, first cells), extract_psf_1, loc_trans, make_master_matchup.
    """
    others = [f for f in filters_in_cmd_folder(directory) if f != master_filter]
    return [master_filter] + sorted(others, key=lambda f: int(f[1:]))


def psf_file(library_folder, filter_name, detector):
    """
    The library PSF of one filter and detector (see download_library_files).

    Used in: download_library_files, write_rst1pass_script.
    """
    psf_name = f"STDPSF_RST_{psf_name_of_filter.get(filter_name, filter_name)}_{detector}_5x5_101x101.fits"
    return Path(library_folder).resolve() / "STDPSFs" / filter_name / psf_name


def gdc_file(library_folder, detector):
    """
    The library distortion file (GDC) of one detector.

    Used in: find_target, write_rst1pass_script.
    """
    gdc_name = f"STDGDC_ROMAN_{detector}_v2.fits"
    return Path(library_folder).resolve() / "STDGDCs" / gdc_name


def matchup_file(folder, filter_name):
    """
    The path of MATCHUP.<F>.XYM.02 in a folder.

    Used in: copy_matchup_files, make_master_matchup, put_target_first, read_all_filters, read_marks, run_all_src.
    """
    return Path(folder) / f"MATCHUP.{filter_name}.XYM.02"


def filters_in_cmd_folder(directory):
    """
    The filters with a MATCHUP file in 02.CMD/.

    Used in: cmd_diagram, filters_master_first, plot_cmds, put_target_first, read_all_filters.
    """
    filters = []
    for path in sorted((Path(directory) / "02.CMD").glob("MATCHUP.F*.XYM.02")):
        filters.append(path.name.split(".")[1])
    return filters


def make_filter_folder(step_folder, filter_name, scripts):
    """
    Make the folder step_folder/<F>/ of one filter, with the template scripts in it.
    The scripts come from scripts/<step>/ of the template. A script that is
    already in the folder is kept as it is.
    Returns the folder.

    Used in: extract_psf_1, loc_trans.
    """
    step_folder = Path(step_folder)
    script_folder = step_folder.parent / "scripts" / step_folder.name
    folder = step_folder / filter_name
    folder.mkdir(parents=True, exist_ok=True)
    for script in scripts:
        if (folder / script).exists():
            continue
        source = script_folder / script
        if not source.exists():
            raise FileNotFoundError(f"no {source} (copy scripts/ from LFA_TEMPLATE_noData)")
        shutil.copy2(source, folder / script)
    return folder


def stack_angle(directory, filter_name):
    """
    The angle of the y axis of the stack 01.XYM/<F>/outputq.fits on the sky,
    in degrees east of north (like PA_APER of an HST image), from the CD
    matrix of its header.

    Used in: HST_separation_conversion, joint_posterior.
    """
    header = fits.getheader(Path(directory) / "01.XYM" / filter_name / "outputq.fits")
    return np.degrees(np.arctan2(header["CD1_2"], header["CD2_2"])) % 360


def stack_pixel_scale(directory, filter_name):
    """
    The size of a pixel of the stack 01.XYM/<F>/outputq.fits in the master frame
    on the sky, in mas, from the CD matrix of its header.

    Used in: joint_posterior.
    """
    header = fits.getheader(Path(directory) / "01.XYM" / filter_name / "outputq.fits")
    return 3.6e6 * np.sqrt(abs(header["CD1_1"] * header["CD2_2"] - header["CD1_2"] * header["CD2_1"]))


#############################
### 00.output_stacks.ipynb###
#############################

def data_prep_early(directory, download_folder, library_folder):
    """
    1. copy the downloaded ASDF files into 00.DATA/<F>/ASDFs/
    2. copy the 01.XYM scripts into 01.XYM/<F>/
    3. copy rst1pass into 01.XYM/
    4. download the library PSF of every filter + detector, and the
       distortion file (GDC) of every detector.
    Used in: 00.output_stacks.ipynb (first cells).
    """
    
    directory = Path(directory)
    download_folder = Path(download_folder)
    library_folder = Path(library_folder)
    filters = copy_downloaded_data(download_folder, directory / "00.DATA")
    copy_xym_scripts(directory, filters)
    copy_rst1pass(directory / "01.XYM")
    download_library_files(directory / "00.DATA", library_folder)


def copy_downloaded_data(download_folder, data_folder):
    """
    Copy every <F>/ASDFs/*.asdf of download_folder into data_folder/<F>/ASDFs/.
    Returns the list of filters.
    Used in: data_prep_early.
    """
    filters = []
    for source_folder in sorted(download_folder.glob("F*/ASDFs")):
        filter_name = source_folder.parent.name
        filters.append(filter_name)
        destination_folder = data_folder / filter_name / "ASDFs"
        destination_folder.mkdir(parents=True, exist_ok=True)
        asdf_files = sorted(source_folder.glob("*.asdf"))
        n_copied = 0
        for asdf_file in asdf_files:
            new_file = destination_folder / asdf_file.name
            if not new_file.exists():
                shutil.copy2(asdf_file, new_file)
                n_copied = n_copied + 1
        print(f"00.DATA/{filter_name}: {len(asdf_files)} ASDF files.")

    if len(filters) == 0:
        print("There are no ASDF files in the following folders:", download_folder)

    return filters


def copy_xym_scripts(directory, filters):
    """
    Copy the scripts of scripts/01.XYM/
    into 01.XYM/<F>/ for every filter.
    Used in: data_prep_early.
    """
    script_folder = directory / "scripts" / "01.XYM"
    for filter_name in filters:
        destination_folder = directory / "01.XYM" / filter_name
        destination_folder.mkdir(parents=True, exist_ok=True)
        n_copied = 0
        for script in sorted(script_folder.iterdir()):
            new_file = destination_folder / script.name
            if script.is_file() and not new_file.exists():
                shutil.copy2(script, new_file)
                n_copied = n_copied + 1


def copy_rst1pass(xym_folder):
    """
    Copy rst1pass.e into 01.XYM/ (rst1pass finds the stars in every image).
    Used in: data_prep_early.
    """
    if not rst1pass_path.exists():
        raise FileNotFoundError(
            f"{rst1pass_path} does not exist. Run  pip install -e .  in the MORIA folder, "
            f"which compiles it (gfortran has to be installed).")
    shutil.copy2(rst1pass_path, xym_folder / "rst1pass.e")


def download_library_files(data_folder, library_folder):
    """
    Download the library PSF of every filter + detector that has data, and the
    distortion file (GDC) of every detector, into library_folder.
    Images whose filter + detector has no PSF on the library website
    are moved to trash/no_library_psf/ (see move_images_without_psf).
    Used in: data_prep_early.
    """
    detectors = []
    no_psf = []
    for asdf_file in sorted(data_folder.glob("F*/ASDFs/*_cal.asdf")):
        filter_name = asdf_file.parent.parent.name
        detector = asdf_file.name.split("_")[2].upper()
        psf_name = psf_file(library_folder, filter_name, detector).name
        psf_url = f"{libr_url}/STDPSFs/{filter_name}/{psf_name}"
        if not download_file(psf_url, library_folder / "STDPSFs" / filter_name / psf_name):
            no_psf.append(asdf_file)
            continue
        if detector not in detectors:
            detectors.append(detector)
    move_images_without_psf(data_folder.parent, no_psf)
    for detector in detectors:
        gdc_name = f"STDGDC_ROMAN_{detector}_v2.fits"
        gdc_url = f"{libr_url}/STDGDCs/V2/{gdc_name}"
        if not download_file(gdc_url, library_folder / "STDGDCs" / gdc_name):
            raise FileNotFoundError(f"{gdc_url} is not on the library website")


def move_images_without_psf(directory, cal_files):
    """
    Move the images in cal_files (..._cal.asdf, with their ..._wcs.asdf) to
    trash/no_library_psf/00.DATA/<F>/. A filter with no image left is moved there
    too, with its 01.XYM/<F> folder, so the later steps do not see it.
    Used in: download_library_files.
    """
    if len(cal_files) == 0:
        return
    trash = directory / "trash" / "no_library_psf"
    for cal_file in cal_files:
        filter_name = cal_file.parent.parent.name
        prefix = cal_file.name[:-len("cal.asdf")]       # example: r..._0001_wfi01_f146_
        for file in sorted(cal_file.parent.glob(prefix + "*")):
            move_file(file, trash / "00.DATA" / filter_name)
    print("No library PSF:", len(cal_files), "image(s) moved to", trash)
    for filter_folder in sorted((directory / "00.DATA").glob("F*")):
        if not any(filter_folder.glob("ASDFs/*_cal.asdf")):
            print("No library PSF for any image of", filter_folder.name, "- filter skipped")
            move_folder(filter_folder, trash / "00.DATA" / filter_folder.name)
            xym_folder = directory / "01.XYM" / filter_folder.name
            if xym_folder.exists():
                move_folder(xym_folder, trash / "01.XYM" / filter_folder.name)


#########################################################################
##############00.output_stacks.ipynb ASDF to FITS########################
### from 00.DATA/make_dumo_fits.py and scripts/01.XYM/asdf_wcs_hdr.py ###
#########################################################################

# Data quality (DQ) flags. The DQ value of a pixel is the sum of its flags,
# DQ = 6 means saturated (2) + jump (4)

saturated = 2    # This is similar to FALLBACK_DW from make_dumo_fits.py
jump = 4         # a sudden jump in the pixel
def has_dq_flag(dq, flag):
    """
    True for every pixel whose DQ value contains this flag.

    has_dq_flag(6, 2) is True, because 6 = 2 + 4.
    has_dq_flag(5, 2) is False, because 5 = 1 + 4.

    Used in: convert_one_roman_image.
    """
    return np.bitwise_and(dq, flag) != 0


def run_roman_conversion(directory, use_dumo=True):
    """
    This turns every Roman _cal.asdf into a _cal.fits that MORIA can read.
    It writes _cal.fits with 3 parts.
    1. SCI, the image in DN/s. Its header has FILTER, DETECTOR, EXPTIME,
       DATE-OBS and the WCS. SCI is the first ("primary") part, because
       rst1pass only reads the first part of a FITS file.
    2. DQ, the data quality flag.
    3. ERR, the 1 sigma errors of the pixels.
    use_dumo=True (default) makes SCI = data + dumo,
    but SCI = data in pixels that are saturated or have a jump,
    or where dumo is not a number.
    use_dumo=False makes SCI = data everywhere.
    Used in: 00.output_stacks.ipynb.
    """
    data_folder = Path(directory) / "00.DATA"
    asdf_folders = sorted(data_folder.glob("F*/ASDFs"))
    if len(asdf_folders) == 0:
        print("No 00.DATA/<F>/ASDFs folders in", data_folder)
        return
    else: 
        for asdf_folder in asdf_folders:
            filter_folder = asdf_folder.parent
            asdf_files = sorted(asdf_folder.glob("*_cal.asdf"))
            print(filter_folder.name, ":", len(asdf_files), "_cal.asdf files")
            for asdf_file in asdf_files:
                fits_name = asdf_file.name.replace(".asdf", ".fits")
                fits_file = filter_folder / fits_name
                convert_one_roman_image(asdf_file, fits_file, use_dumo)


def convert_one_roman_image(asdf_file, fits_file, use_dumo=True):
    """
    Write one _cal.fits from one _cal.asdf.
    Used in: run_roman_conversion.
    """
    # read everything we need from the ASDF file (this warns about ASDF versions)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with asdf.open(asdf_file) as asdf_contents:
            roman = asdf_contents["roman"]
            # the four images (all 4088 x 4088 pixels)
            data = np.array(roman["data"], dtype=np.float32)
            dumo = np.array(roman["dumo"], dtype=np.float32)
            dq = np.array(roman["dq"], dtype=np.uint32)
            err = np.array(roman["err"], dtype=np.float32)
            # information about the exposure
            detector = roman["meta"]["instrument"]["detector"]              
            filter_name = roman["meta"]["instrument"]["optical_element"]    
            exposure_time = roman["meta"]["exposure"]["exposure_time"]     
            start_time = roman["meta"]["exposure"]["start_time"].isot      
            # the WCS in FITS format
            wcs_header = make_fits_wcs_header(roman["meta"]["wcs"], data.shape)
    # the SCI image
    if use_dumo:
        # In some pixels data + dumo cannot be trusted.
        is_saturated = has_dq_flag(dq, saturated)
        has_jump = has_dq_flag(dq, jump)
        dumo_is_bad = np.isnan(dumo) | np.isinf(dumo)       
        use_plain_data = is_saturated | has_jump | dumo_is_bad
        sci = data + dumo
        sci[use_plain_data] = data[use_plain_data]
        what_sci_is = "data+dumo"
        n_plain_data_pixels = int(np.sum(use_plain_data))
    else:
        sci = data
        what_sci_is = "data"
        n_plain_data_pixels = sci.size                      # every pixel
    # the header of the SCI image. header["KEY"] = (value, comment) is written as KEY = value / comment
    sci_image_header = fits.Header()
    sci_image_header["EXTNAME"] = ("SCI", "the name of this part")
    sci_image_header["FILTER"] = (filter_name, "Roman WFI filter")
    sci_image_header["DETECTOR"] = (detector, "Roman WFI detector")
    sci_image_header["EXPTIME"] = (exposure_time, "exposure time (s)")
    sci_image_header["DATE-OBS"] = (start_time, "exposure start (UTC)")
    sci_image_header.update(wcs_header)
    sci_image_header["SCIARRAY"] = (what_sci_is, "what SCI is")
    sci_image_header["NDUMOFIX"] = (n_plain_data_pixels, "pixels where SCI = data")
    # SCI first, because rst1pass only reads the first part of a FITS file
    sci_part = fits.PrimaryHDU(sci, header=sci_image_header)
    dq_part = fits.ImageHDU(dq, name="DQ")
    err_part = fits.ImageHDU(err, name="ERR")
    fits_contents = fits.HDUList([sci_part, dq_part, err_part])
    fits_contents.writeto(fits_file, overwrite=True)
    percent = 100 * n_plain_data_pixels / sci.size
    print(f"  {fits_file.name}: {detector}, SCI = {what_sci_is}, "
          f"SCI = data in {n_plain_data_pixels} pixels ({percent:.1f}%)")


def make_fits_wcs_header(roman_wcs, image_shape):
    """
    The WCS of a Roman image as a FITS header. Roman stores its WCS as a model
    that FITS cannot hold, so to_fits_sip() fits it with a TAN-SIP WCS, good to
    0.01 pixel over the whole detector. From asdf_wcs_hdr.py in scripts/01.XYM.
    Used in: convert_one_roman_image.
    """
    n_rows, n_columns = image_shape

    # the whole detector (pixel centres run from 0 to n - 1)
    x_range = (-0.5, n_columns - 0.5)
    y_range = (-0.5, n_rows - 0.5)
    header = roman_wcs.to_fits_sip(bounding_box=(x_range, y_range),
                                   max_pix_error=0.01,
                                   max_inv_pix_error=0.01)
    # astropy writes the image size keywords itself when it saves the file
    image_size_keywords = ["SIMPLE", "XTENSION", "BITPIX", "NAXIS", "NAXIS1",
                           "NAXIS2", "EXTEND", "PCOUNT", "GCOUNT"]
    for keyword in image_size_keywords:
        if keyword in header:
            del header[keyword]

    return header


# a Roman detector is 4088 x 4088 pixels
npix = 4088
# 03.LOC_TRANS cuts out +-350 pixels around the target
edge_lim = 350

def find_target(directory, ra, dec, master_filter, library_folder):
    """
    The pixel position x, y of the target on every
    00.DATA/<F>/*_cal.fits (from the WCS of the SCI header, 1-indexed as in the
    rst1pass star lists) and its distance to the nearest edge of the chip (edge).
    Returns a table with one row per image.
    Used in: 00.output_stacks.ipynb.
    """
    rows = []
    for filter_name in filters_with_images(directory):
        for image in sorted((Path(directory) / "00.DATA" / filter_name).glob("*_cal.fits")):
            x, y = target_pixel_position(image, ra, dec)
            edge = min(x - 1, y - 1, npix - x, npix - y)
            with fits.open(image) as fits_contents:
                what_sci_is = fits_contents["SCI"].header.get("SCIARRAY", "data")
# edge is the distance in pixels from the target to the nearest edge of the detector 
# 03. is cutting +-350 pixels around the target.
#If edge is below 350, that cutout would run off the detecto
            rows.append({"filter": filter_name, "image": image.name,
                         "detector": detector_of(image),
                         "x": round(x, 2), "y": round(y, 2), "edge": round(edge, 1),
                         "SCI": what_sci_is})
    table = pd.DataFrame(rows)
    # the expected position in the master frame
    master_rows = table[table["filter"] == master_filter]
    first_master = master_rows.iloc[0]
    gdc = roman_gdc.load(str(gdc_file(library_folder, first_master["detector"])))
    x_master, y_master = gdc.forward(first_master["x"], first_master["y"])
    return table


def target_pixel_position(image, ra, dec):
    """
    The pixel position x, y (1-indexed) of RA, Dec on one image, from the
    WCS in the header of its SCI part.
    Used in: find_target, move_other_pointings_to_trash.
    """
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with fits.open(image) as fits_contents:
            wcs = WCS(fits_contents["SCI"].header)
    # far off the chip the SIP distortion terms are meaningless, so they are
    # only used when the linear WCS puts the target near the chip
    x, y = wcs.wcs_world2pix(ra, dec, 1)
    if -500 < x < npix + 500 and -500 < y < npix + 500:
        x, y = wcs.all_world2pix(ra, dec, 1)
    return float(x), float(y)


def detectors_in_every_filter(target_table):
    """
    The detectors that have an image with the target on it in every filter.
    Used in: keep_only_detector.
    """
    all_filters = set(target_table["filter"])
    detectors = []
    for detector in sorted(set(target_table["detector"])):
        rows = target_table[(target_table["detector"] == detector) & (target_table["edge"] >= 0)]
        if set(rows["filter"]) == all_filters:
            detectors.append(detector)
    return detectors


def keep_only_detector(directory, detector, target_table):
    """
    Keep only the images of one detector (like "WFI02"), so every later step
    uses one PSF and one distortion file (GDC) per filter.
    detector "all" keeps the images of every detector.
    Used in: 00.output_stacks.ipynb.
    """
    choices = detectors_in_every_filter(target_table)
    # "all" keeps every detector (each image then gets the PSF and distortion
    # file of its own detector). 
    if detector == "all":
        for filter_folder in sorted((Path(directory) / "00.DATA").glob("F*")):
            xym_folder = Path(directory) / "01.XYM" / filter_folder.name
            stores = [filter_folder / "other_detectors", xym_folder / "other_detectors"]
            n_back = 0
            for store in stores:
                for old_file in list(store.glob("*_cal.*")):
                    move_file(old_file, store.parent)
                    n_back = n_back + 1
            n_kept = len(list(filter_folder.glob("*_cal.fits")))
            if n_kept > 0:
                detectors = sorted(set(detector_of(image) for image in filter_folder.glob("*_cal.fits")))
                print(f"{filter_folder.name}: {n_kept} image(s) kept, on {', '.join(detectors)}"
                      + (f" ({n_back} file(s) moved back)" if n_back > 0 else ""))
        return
        
    # if no detector chosen, show the choices and stop
    
    if detector not in choices:
        print("Detectors with an image of the target in every filter, and the " + f"distance of the target to the edge of the chip (03.LOC_TRANS needs {edge_lim} pixels):")
        if detector == "" or detector is None:
            raise ValueError('Choose a detector and run this cell again.')
        raise ValueError(f'{detector} does not have an image in every filter')
        
    # move the files
    for filter_folder in sorted((Path(directory) / "00.DATA").glob("F*")):
        filter_name = filter_folder.name
        xym_folder = Path(directory) / "01.XYM" / filter_name
        data_store = filter_folder / "other_detectors"
        xym_store = xym_folder / "other_detectors"
        for old_file in list(data_store.glob("*_cal.fits")) + list(xym_store.glob("*_cal.*")):
            if detector_of(old_file) == detector:
                move_file(old_file, old_file.parent.parent)
        # move the other detectors' images, star lists and logs away
        n_moved = 0
        for image in sorted(filter_folder.glob("*_cal.fits")):
            if detector_of(image) == detector:
                continue
            move_file(image, data_store)
            for star_file in xym_folder.glob(image.name.replace(".fits", ".*")):
                move_file(star_file, xym_store)
            n_moved = n_moved + 1
        n_kept = len(list(filter_folder.glob("*_cal.fits")))
        if n_kept + n_moved > 0:
            print(f"{filter_name}: {n_kept} image(s) of {detector} kept, "
                  f"{n_moved} of other detectors moved away")


################################################################
############ 00.output_stacks.ipynb. Running rst1pass###########
################################################################

def run_rst1pass(directory, library_folder, n_at_once=5):
    """
    Find the stars in every image with rst1pass.
    Like the HST version (hst1pass in 01.XYM/reduce_wfc3.src), this writes a script,
    01.XYM/run_rst1pass.src, with one rst1pass line per image.
    
    Images that already have a finished star list are left out of the script
    (delete the .xympqrds file to run an image again).

    rst1pass is Jay Anderson's Roman star finder. It fits every star with the library PSF for that filter and detector. 
    It corrects positions with that detector's GDC and writes 01.XYM/<F>/<image>.xympqrds. 

    HMIN=3 and FMIN=15 are the detection limits (isolation radius in pixels, minimum flux). It looks for local maxima 
    that are the brightest pixel within HMIN pixels (we use 3, the isolation) and whose central flux is above FMIN (we use 15 DN/s).
   
    n_at_once=5 runs 5 images at a time: the lines end in &, with a wait after every 5.
   
    Images whose star list is already finished are left out, so a rerun only does the missing ones. 
   
    To redo an image, delete its .xympqrds file.

    The log of the whole script is 01.XYM/log_files/run_rst1pass.log.
    Used in: 00.output_stacks.ipynb.
    """
 
    xym_folder = Path(directory) / "01.XYM"
    script = write_rst1pass_script(directory, library_folder, n_at_once)
    log_folder = xym_folder / "log_files"
    log_folder.mkdir(exist_ok=True)
    log_file = log_folder / "run_rst1pass.log"
    print(f"running {script}")
    
    with open(log_file, "w") as log:
        subprocess.run(["zsh", script.name], cwd=xym_folder,
                       stdout=log, stderr=subprocess.STDOUT)

    # how many stars rst1pass found in every image
    for filter_name in filters_with_images(directory):
        for image in sorted((Path(directory) / "00.DATA" / filter_name).glob("*_cal.fits")):
            star_list = xym_folder / filter_name / image.name.replace(".fits", ".xympqrds")
            image_log = xym_folder / filter_name / image.name.replace(".fits", ".log")
            if rst1pass_finished(star_list, image_log):
                print(f"  {filter_name} {detector_of(image)} has"
                      f"{count_stars(star_list)} stars in {star_list.name}")
            else:
                print(f"  There is a problem with {image.name}. See {image_log}!")


def write_rst1pass_script(directory, library_folder, n_at_once=5):
    """
    Write 01.XYM/run_rst1pass.src.
    
    Used in: run_rst1pass.
    """
    xym_folder = Path(directory) / "01.XYM"
    script = xym_folder / "run_rst1pass.src"

    lines = ["# rst1pass on every image ",
             "# run it in 01.XYM/ with:  zsh run_rst1pass.src",
             ""]
    
    n_lines = 0

    for filter_name in filters_with_images(directory):
        for image in sorted((Path(directory) / "00.DATA" / filter_name).glob("*_cal.fits")):
            detector = detector_of(image)
            star_list = xym_folder / filter_name / image.name.replace(".fits", ".xympqrds")
            image_log = xym_folder / filter_name / image.name.replace(".fits", ".log")
            if rst1pass_finished(star_list, image_log):
                continue
            rst1pass_line = (f"../rst1pass.e HMIN=3 FMIN=15 "
                             f"PSF={psf_file(library_folder, filter_name, detector)} "
                             f"GDC={gdc_file(library_folder, detector)} "
                             f"OUT=xympqrds DOSATD- "
                             f"../../00.DATA/{filter_name}/{image.name}")
            lines.append(f"(cd {filter_name} && {rst1pass_line} > {image_log.name} 2>&1) &")
            n_lines = n_lines + 1

            if n_lines % n_at_once == 0:
                lines.append("wait")

    lines.append("wait")
    script.write_text("\n".join(lines) + "\n")
    return script


def rst1pass_finished(star_list, log_file):
    """
    True if rst1pass ran to the end (the star list exists and the log has
    the last line rst1pass prints, the one with NLISTs).
    Used in: run_rst1pass, write_rst1pass_script.
    """
    if not star_list.exists() or not log_file.exists():
        return False
    return "NLISTs" in log_file.read_text(errors="replace")


#########################################################################
### 00.output_stacks.ipynb. Create MATCHUP files and stacks (01.XYM) ####
#########################################################################

# arcsec per pixel of a Roman WFI detector (from the CD matrix of the headers)
roman_pixel_scale = 0.1094 #hardcoded here 
asdf_tools = Path(__file__).parent / "fortran_compile" / "rst1pass" / "02.ASDF_TOOLS"

def move_other_pointings_to_trash(directory, ra, dec, master_filter, max_shift_pixels=10):
    """
    Keep only the images taken within max_shift_pixels of the pointing of the
    master filter, and move everything else to trash/.
    
    run_all.src matches every filter's star list to the master star list. 
    
    move_other_pointings_to_trash makes sure that, on each detector, every filter kept was taken at 
    the same pointing as the master filter. That way the target sits at nearly the same pixels 
    in every filter there. Detectors are not compared with each other.

    For example, if I have  F213, F062 and F184 as my three filters and F213 is the master filter, 
    it is important that on WF102, the target is at almost the same pixel in all three.
    
    1. Find the target's pixel position in every image.
    2. On each detector, the first master-filter image is the reference.
    3. Target should be within 10 px of the reference position. 
    4. Otherwise, move the image to trash/.
    Used in: 00.output_stacks.ipynb.
    """
    directory = Path(directory)
    trash = directory / "trash"
    # where the target is on every image
    images = []
    for filter_folder in sorted((directory / "00.DATA").glob("F*")):
        images = images + sorted(filter_folder.glob("*_cal.fits"))
    positions = {}
    
    for image in images:
        positions[image] = target_pixel_position(image, ra, dec)
    # the reference of each detector is the first image of the master filter on it
    master_images = [image for image in images if filter_of(image) == master_filter]
    references = {}
    
    for image in sorted(master_images, key=lambda image: image.name):
        if detector_of(image) not in references:
            references[detector_of(image)] = image
            
    for detector, reference in references.items():
        x_ref, y_ref = positions[reference]
        print(f"reference for {detector}: {reference.name} (target at x {x_ref:.2f}, y {y_ref:.2f})")
    print(f"keeping images within {max_shift_pixels} pixels "
          f"({max_shift_pixels * roman_pixel_scale:.2f} arcsec) of the reference of their detector")

    # which images are kept
    kept_filters = []
    images_to_move = []
    for image in images:
        x, y = positions[image]
        if detector_of(image) in references:
            x_ref, y_ref = positions[references[detector_of(image)]]
            shift_pixels = np.hypot(x - x_ref, y - y_ref)
        else:
            shift_pixels = np.inf      # no master-filter image on this detector
        if shift_pixels <= max_shift_pixels:
            decision = "kept"
            if filter_of(image) not in kept_filters:
                kept_filters.append(filter_of(image))
        else:
            decision = "to trash"
            images_to_move.append(image)
        print(f"  {filter_of(image)} {detector_of(image)}: shift {shift_pixels:8.2f} pixels "
              f"= {shift_pixels * roman_pixel_scale:8.3f} arcsec   {decision}")

    for image in images_to_move:
        filter_name = filter_of(image)
        if filter_name in kept_filters:
            # the filter stays. Move only this image and its star list and log
            move_file(image, trash / "00.DATA" / filter_name)
            xym_folder = directory / "01.XYM" / filter_name
            for star_file in xym_folder.glob(image.name.replace(".fits", ".*")):
                move_file(star_file, trash / "01.XYM" / filter_name)
    moved_filters = sorted(set(filter_of(image) for image in images_to_move) - set(kept_filters))
    for filter_name in moved_filters:
        for step_folder in ["00.DATA", "01.XYM"]:
            folder = directory / step_folder / filter_name
            if folder.exists():
                move_folder(folder, trash / step_folder / filter_name)
                
    print(f"filters for the rest of the analysis: {', '.join(sorted(kept_filters))}")


def compile_xym_programs(folder, programs=("xym2mat", "xym2bar")):
    """
    Compile xym2mat and xym2bar in one folder from their Fortran sources
    (xym2mat.F and xym2bar.F, copied in from scripts/ of the LFA template).
    
    They are compiled on this computer every time the step runs, so they work on
    any computer with gfortran,

    03.LOC_TRANS/<F>/ only needs xym2mat, so it passes programs=("xym2mat",).
    Returns True if every program compiled, False otherwise.
    
    Used in: loc_trans, make_matchup_files.
    """
    folder = Path(folder)
    
    if shutil.which("gfortran") is None:
        print("gfortran is not installed, so xym2mat and xym2bar cannot be compiled. "
              "Install it, for example with  conda install -c conda-forge gfortran")
        return False
        
    for program in programs:
        source = folder / f"{program}.F"
        # a folder made before the sources were in the template has no .F yet,
        # so it is copied in from scripts/<step>/ of the target
        template_source = folder.parent.parent / "scripts" / folder.parent.name / source.name
        if not source.exists() and template_source.exists():
            shutil.copy2(template_source, source)
        if not source.exists():
            print(f"{folder.name}/{source.name} is not there "
                  f"(copy it from scripts/ of LFA_TEMPLATE_noData)")
            return False
        # remove the old program first, so a failed compile cannot leave it in use
        (folder / program).unlink(missing_ok=True)
        result = subprocess.run(["gfortran", "-O2", source.name, "-o", program],
                                cwd=folder, capture_output=True, text=True)
        if result.returncode != 0 or not (folder / program).exists():
            print(f"{folder.name}/{source.name} did not compile")
            print(result.stderr[-2000:])
            return False
    return True


def clean_star_list(star_list):
    """
    Clean an rst1pass star list so xym2mat and matchup_radec.py can read it.
    
    rst1pass writes a header line "# DATESTR" with raw bytes in it.Sometimes one of them is a line break, 
    and xym2mat reads the rest of the
    line as a star and stops ("Bad real number"). So every line that is not a
    header line, an empty line or a star is removed.
    matchup_radec.py stops at the raw bytes ("UnicodeDecodeError"), so only
    the normal text characters of the header lines are kept.

    Used in: make_matchup_files.
    """
    # read the file as bytes, because the broken lines are not text
    with open(star_list, "rb") as file:
        lines = file.readlines()
    clean_lines = []
    for line in lines:
        first_word = line.split()[0] if line.strip() else b""
        if line.startswith(b"#"):
            # keep only normal text characters (codes 32 to 126), then the line break
            text_only = bytes([byte for byte in line if 32 <= byte <= 126])
            clean_lines.append(text_only + b"\n")
        elif first_word == b"" or is_number(first_word):
            clean_lines.append(line)
    if clean_lines != lines:
        with open(star_list, "wb") as file:
            file.writelines(clean_lines)
        n_removed = len(lines) - len(clean_lines)


def make_matchup_files(directory, master_filter, n_at_once=5):
    """
    MATCHUP (
    
    atch the stars of all images of each filter
    and stack the images, with run_all.src of the LFA template, in 01.XYM/<F>/.
    
    The master filter runs first, because its star list MATCHUP.<master>.XYM.02
    is the reference for every other filter. The other filters then run
    n_at_once at a time. 
    
    run_all.src keeps the stars found in at least 80% of
    the images of a filter, and writes MATCHUP.<F>.XYM.02 (the star list, in the
    master frame), outputq.fits (the stack) and run_all.log.

    Used in: 00.output_stacks.ipynb.
    """
    xym_folder = Path(directory) / "01.XYM"
    master_list = xym_folder / master_filter / f"MATCHUP.{master_filter}.XYM.02"
    for filter_name in filters_with_images(directory):
        if not compile_xym_programs(xym_folder / filter_name):
            print(f"{filter_name}: there was a problem compiling xym2mat and xym2bar "
                  f"in {xym_folder / filter_name}")
            return
            
    # clean the header lines of the rst1pass star lists
    for star_list in sorted(xym_folder.glob("F*/*.xympqrds")):
        clean_star_list(star_list)
    ok, report = run_all_src(xym_folder / master_filter)
    print(report)
    if not ok:
        return
    other_folders = []
    
    for filter_name in filters_with_images(directory):
        if filter_name == master_filter:
            continue
        shutil.copy2(master_list, xym_folder / filter_name / master_list.name)
        other_folders.append(xym_folder / filter_name)
        
    names = [folder.name for folder in other_folders]
    with ThreadPoolExecutor(max_workers=n_at_once) as pool:
        for ok, report in pool.map(run_all_src, other_folders):
            print(report)


def name_the_stack(folder):
    """
    Give the stack outputq.fits of one 01.XYM/<F>/ folder a second name,
    outputq_<F>_<detector>.fits. It is a hard link (the same file under two
    names), so it takes no extra space. Returns the path of the new name.

    Used in: run_all_src.
    """
    detectors = sorted(set(detector_of(star_list) for star_list in folder.glob("*.xympqrds")))
    named_stack = folder / f"outputq_{folder.name}_{'_'.join(detectors)}.fits"
    # remove the old names (from an earlier run), then link the new one
    for old_name in folder.glob(f"outputq_{folder.name}_*.fits"):
        old_name.unlink()
    os.link(folder / "outputq.fits", named_stack)
    return named_stack


def run_all_src(folder):
    """
    Run run_all.src in one 01.XYM/<F>/ folder.
    Returns (ok, report), ok is True if it worked and report is the text to print.

    Used in: make_matchup_files.
    """
    filter_name = folder.name
    # run_all.src needs to know where Jay's ASDF reader is
    settings = dict(os.environ)
    settings["ASDFTOOLS"] = str(asdf_tools)
    settings["LC_ALL"] = "C"
    log_file = folder / "run_all.log"
    
    with open(log_file, "w") as log:
        result = subprocess.run(["zsh", "-c", "source run_all.src"], 
                                cwd=folder,
                                env=settings, stdout=log, 
                                stderr=subprocess.STDOUT)
    report = [f"\n{filter_name}:"]
    
    for line in log_file.read_text(errors="replace").splitlines():
        if line.startswith("run_all.src") or line.startswith("matchup_radec.py"):
            report.append("  " + line)

    matchup_file = folder / f"MATCHUP.{filter_name}.XYM.02"
    
    if result.returncode != 0 or not matchup_file.exists():
        report.append(f"  There is a problem. See {log_file} and the other .log files in {folder}")
        return False, "\n".join(report)
        
    report.append(f"  {matchup_file.name}: {count_stars(matchup_file)} stars")
    stack_file = folder / "outputq.fits"
    if stack_file.exists() and stack_file.stat().st_mtime >= matchup_file.stat().st_mtime:
        named_stack = name_the_stack(folder)
        report.append(f"  {named_stack.name} (= outputq.fits), which is the stack of the images")
    else:
        report.append(f"  There is no new outputq.fits. See {folder / 'run_img2sam.log'}")
    return True, "\n".join(report)


#################################################################
#####################01.cmd_diagram.ipynb########################
#################################################################

# from 02.CMD/plot_cmds.py (a CMD for every pair of filters)
marker_colors = ("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300")
marker_symbols = ("o", "s", "D", "^", "v", "P")

def copy_matchup_files(directory):
    """
    02.commands step 0. Copy the MATCHUP file of every filter,
    01.XYM/<F>/MATCHUP.<F>.XYM.02, into 02.CMD/.
    04.EXTRACT_PSF also reads them from 02.CMD/, so every filter is copied.
    Copying again replaces the copies (and their target line).

    Used in: 01.cmd_diagram.ipynb (Step 0).
    """
    cmd_folder = Path(directory) / "02.CMD"
    cmd_folder.mkdir(exist_ok=True)
    for filter_name in filters_with_images(directory):
        source = matchup_file(Path(directory) / "01.XYM" / filter_name, filter_name)
        if not source.exists():
            print(f"{filter_name}: no {source.name} in 01.XYM/{filter_name}/ "
                  f"(see make_matchup_files)")
            continue
        shutil.copy2(source, cmd_folder / source.name)
        print(f"02.CMD/{source.name}: {count_stars(source)} stars")


def read_matchup(path):
    """
    Read a MATCHUP file as text. Returns (header_lines, star_lines), exactly as
    they are in the file.

    Used in: make_master_matchup, put_target_first, read_all_filters, read_marks.
    """
    header_lines = []
    star_lines = []
    with open(path, encoding="latin-1") as file:
        for line in file:
            if line.startswith("#"):
                header_lines.append(line)
            elif line.strip() != "":
                star_lines.append(line)
    return header_lines, star_lines


def star_table(star_lines):
    """
    The columns we need from the star lines of a MATCHUP file, as a table
    (x, y, mag, n_id, ra, dec, and is_target for the line marked #target).

    Used in: read_all_filters.
    """
    x, y, mag, n_id, ra, dec, is_target = [], [], [], [], [], [], []
    for line in star_lines:
        columns = line.split()
        x.append(float(columns[0]))
        y.append(float(columns[1]))
        mag.append(float(columns[2]))
        n_id.append(columns[11])
        ra.append(float(columns[17]))
        dec.append(float(columns[18]))
        is_target.append("#target" in line)
    return pd.DataFrame({"x": x, "y": y, "mag": mag, "n_id": n_id,
                         "ra": ra, "dec": dec, "is_target": is_target})


def read_all_filters(directory, master_filter):
    """
    Read every MATCHUP file of 02.CMD/ into one table, one row per star in the
    order of the files, with x, y, n_id, ra, dec and is_target of the master
    filter and mag_<F> of every filter. Stops if the files do not have the same
    stars in the same order.

    Used in: cmd_diagram, find_target_line, plot_cmds.
    """
    cmd_folder = Path(directory) / "02.CMD"
    header_lines, star_lines = read_matchup(matchup_file(cmd_folder, master_filter))
    master = star_table(star_lines)
    stars = master[["x", "y", "n_id", "ra", "dec", "is_target"]].copy()
    stars[f"mag_{master_filter}"] = master["mag"]

    for filter_name in filters_in_cmd_folder(directory):
        if filter_name == master_filter:
            continue
        header_lines, star_lines = read_matchup(matchup_file(cmd_folder, filter_name))
        other = star_table(star_lines)
        same_stars = (len(other) == len(master)
                      and (other["n_id"].to_numpy() == master["n_id"].to_numpy()).all())
        if not same_stars:
            raise ValueError(f"02.CMD/MATCHUP.{filter_name}.XYM.02 does not have the same "
                             f"stars in the same order as MATCHUP.{master_filter}.XYM.02: "
                             f"run copy_matchup_files() and put_target_first() again")
        stars[f"mag_{filter_name}"] = other["mag"].to_numpy()
    return stars


def find_target_line(directory, master_filter, x=None, y=None, ra=None, dec=None,
                     max_distance=5):
    """
    The stars of the MATCHUP files within max_distance pixels of a position,
    to find the target's line. Give either (x, y) or (ra, dec). Returns a table
    of those stars, nearest first, with their line number, n_id, x, y, ra, dec,
    distance (pixels) and magnitude in every filter (0 = not measured).

    Used in: 01.cmd_diagram.ipynb (Step 1).
    """
    stars = read_all_filters(directory, master_filter)
    stars.insert(0, "line", np.arange(1, len(stars) + 1))

    if x is not None and y is not None:
        distance = np.hypot(stars["x"] - x, stars["y"] - y)
    elif ra is not None and dec is not None:
        arcsec_east = (stars["ra"] - ra) * np.cos(np.radians(dec)) * 3600
        arcsec_north = (stars["dec"] - dec) * 3600
        distance = np.hypot(arcsec_east, arcsec_north) / roman_pixel_scale
    else:
        raise ValueError("no target position: fill in target_x and target_y in "
                         "DS9 physical coordinates or target_ra and target_dec (degrees)")

    stars["distance"] = distance.round(2)
    near = stars[stars["distance"] < max_distance].sort_values("distance")
    return near.drop(columns="is_target")


def put_target_first(directory, master_filter, n_id):
    """
    Move the target's line (the star named n_id, column 12)
    to the first star line of every MATCHUP file in 02.CMD/, so the rows still
    line up, and add "#target" at the end of the master filter's line.

    Used in: 01.cmd_diagram.ipynb (Step 1).
    """
    cmd_folder = Path(directory) / "02.CMD"
    for filter_name in filters_in_cmd_folder(directory):
        path = matchup_file(cmd_folder, filter_name)
        header_lines, star_lines = read_matchup(path)

        # remove an old #target mark
        star_lines = [line.replace("  #target", "") for line in star_lines]

        # the target's line
        found = [i for i, line in enumerate(star_lines) if line.split()[11] == n_id]
        if len(found) != 1:
            raise ValueError(f"{n_id} is on {len(found)} lines of 02.CMD/{path.name} "
                             f"(it should be on exactly 1)")
        target_line = star_lines.pop(found[0])
        if filter_name == master_filter:
            target_line = target_line.rstrip("\n") + "  #target\n"
        star_lines.insert(0, target_line)

        with open(path, "w", encoding="latin-1") as file:
            file.writelines(header_lines + star_lines)
        print(f"02.CMD/{path.name}: {n_id} (was line {found[0] + 1}) is now the first star")


def color_index(filter_name, master_filter, stars):
    """
    The color of every star from filter_name and the master filter, blue minus
    red (the filter with the smaller number is the bluer one). Returns (colors, label).

    Used in: cmd_diagram.
    """
    m_filter = stars[f"mag_{filter_name}"].to_numpy()
    m_master = stars[f"mag_{master_filter}"].to_numpy()
    if int(filter_name[1:]) < int(master_filter[1:]):
        return m_filter - m_master, f"{filter_name} - {master_filter}"
    return m_master - m_filter, f"{master_filter} - {filter_name}"


def find_crowded(x, y, candidates, measured, isolation, n_id, mag, master_filter,
                 show_rejected=False):
    """
    The PSF candidates with another measured star within isolation pixels
    (the stars of the master list with a magnitude). Returns a True/False
    array, True = rejected. With show_rejected=True it also prints each
    rejected star and its nearest neighbor.

    Used in: cmd_diagram.
    """
    crowded = np.zeros(len(x), dtype=bool)
    if isolation <= 0:
        return crowded

    measured_rows = np.flatnonzero(measured)
    tree = cKDTree(np.column_stack([x[measured_rows], y[measured_rows]]))
    for k in np.flatnonzero(candidates):
        neighbors = [measured_rows[j]
                     for j in tree.query_ball_point([x[k], y[k]], isolation)
                     if measured_rows[j] != k]
        if len(neighbors) > 0:
            crowded[k] = True
            distances = np.hypot(x[neighbors] - x[k], y[neighbors] - y[k])
            nearest = neighbors[int(np.argmin(distances))]
            if show_rejected:
                print(f"  rejected PSF star {n_id[k]} ({x[k]:.1f}, {y[k]:.1f}) "
                      f"{master_filter} {mag[k]:.2f}: {len(neighbors)} star(s) within "
                      f"{isolation:g} pix, nearest {n_id[nearest]} at {distances.min():.2f} pix, "
                      f"{master_filter} {mag[nearest]:.2f}")
    return crowded


def cmd_diagram(directory, master_filter, color_filter,
                dmag=1.5, dcol=0.5, radius=300, isolation=10,
                dmag_bright=None, dmag_faint=None, mag_limit=None,
                ref_dmag=2.0, cal_mag=-10.0, cal_dmag=1.5, cal_dcol=1.2, cal_radius=300,
                show_rejected=False):
    """
    The CMD is the master filter's magnitude against the color (blue minus red)
    of color_filter and the master. The color filter's magnitude goes in the "V"
    column of the lists. A third filter is only plotted (upper right panel).
    
    Selections (all relative to the target)
      PSF stars         master mag from target - dmag_bright to target +
                        dmag_faint (both default dmag), not brighter than
                        mag_limit (saturation, by default the brightest measured
                        star + 0.3), |color - target color| < dcol, within
                        radius pixels, and no other measured star within
                        isolation pixels (0 = no isolation cut). The
                        number rejected is printed, and each one with
                        show_rejected=True
      reference stars   |color - target color| < dcol, master and color mag
                        within ref_dmag of the target, within radius
      calibration stars |master mag - cal_mag| < cal_dmag and
                        |color - target color| < cal_dcol, within cal_radius
    Writes in 02.CMD/
      NEARBY_SIM_STARS.XYIVB_targ   x y m_master m_color upsf (target first, upsf=0)
      NEARBY_REF_STARS.XYIVB_targ   x y m_master m_color      (target not included)
      NOTFAR_CAL_STARS.XYIVB_targ   x y m_master m_color upsf iM (iM = MATCHUP line)
      NEARBY_SIM_STARS.reg          DS9 regions (physical) for
                                    01.XYM/<master>/outputq.fits
      show_cmd_targ.pdf, show_cmd_Cal.pdf   the plots (and .png copies)
    MORIA wants 20 to 40 PSF stars.

    Used in: 01.cmd_diagram.ipynb (Step 1).
    """
    cmd_folder = Path(directory) / "02.CMD"

    # the filters and the stars
    stars = read_all_filters(directory, master_filter)
    if f"mag_{color_filter}" not in stars:
        raise ValueError(f"no 02.CMD/MATCHUP.{color_filter}.XYM.02 "
                         f"(the filters here: {filters_in_cmd_folder(directory)})")
    other_filters = [f for f in filters_in_cmd_folder(directory)
                     if f != master_filter and f != color_filter]
    plot_filter = other_filters[0] if len(other_filters) > 0 else None
    print(f"filters: {master_filter} (master), {color_filter} (color)"
          + (f", {plot_filter} (only plotted)" if plot_filter else ""))

    if not stars["is_target"][0]:
        print(f"WARNING: the first star of MATCHUP.{master_filter}.XYM.02 is not marked "
              f"#target (see put_target_first); it is taken as the target anyway")

    x = stars["x"].to_numpy()
    y = stars["y"].to_numpy()
    n_id = stars["n_id"].to_numpy()
    m_master = stars[f"mag_{master_filter}"].to_numpy()
    m_color = stars[f"mag_{color_filter}"].to_numpy()
    color, color_label = color_index(color_filter, master_filter, stars)
    has_color = (m_master != 0) & (m_color != 0)
    is_target = np.arange(len(x)) == 0                  # row 0 is the target
    distance = np.hypot(x - x[0], y - y[0])             # pixels from the target

    if plot_filter:
        color3, color3_label = color_index(plot_filter, master_filter, stars)
        has_color3 = (m_master != 0) & (stars[f"mag_{plot_filter}"].to_numpy() != 0)

    if not has_color[0]:
        raise ValueError(f"the target has no {master_filter} or {color_filter} magnitude")
    target_mag = m_master[0]
    target_color = color[0]
    text = (f"target {n_id[0]}: x {x[0]:.3f} y {y[0]:.3f}  {master_filter} {target_mag:.4f}  "
            f"{color_filter} {m_color[0]:.4f}  {color_label} {target_color:.4f}")
    if plot_filter:
        text += (f"  {color3_label} {color3[0]:.4f}" if has_color3[0]
                 else f"  (no {plot_filter})")
    print(text)
    print(f"stars: {len(x)} in the master list, {has_color.sum()} with {color_label}"
          + (f", {has_color3.sum()} with {color3_label}" if plot_filter else ""))

    # the PSF stars. The magnitude window stops short of the saturated stars
    if dmag_bright is None:
        dmag_bright = dmag
    if dmag_faint is None:
        dmag_faint = dmag
    if mag_limit is None:
        mag_limit = m_master[m_master != 0].min() + 0.3
    brightest = max(target_mag - dmag_bright, mag_limit)
    faintest = target_mag + dmag_faint

    similar_color = has_color & (np.abs(color - target_color) < dcol)
    psf = similar_color & (m_master > brightest) & (m_master < faintest) & (distance < radius)
    psf[0] = True                                       # the target heads the list
    crowded = find_crowded(x, y, psf & ~is_target, m_master != 0, isolation,
                           n_id, m_master, master_filter, show_rejected)
    psf = psf & ~crowded
    n_psf = psf.sum() - 1                               # without the target

    # the reference and calibration stars
    reference = (similar_color & (distance < radius) & ~is_target
                 & (np.abs(m_master - target_mag) < ref_dmag)
                 & (np.abs(m_color - m_color[0]) < ref_dmag))
    calibration = (has_color & (np.abs(color - target_color) < cal_dcol)
                   & (np.abs(m_master - cal_mag) < cal_dmag) & (distance < cal_radius))

    print(f"PSF stars ({master_filter} {brightest:.2f} to {faintest:.2f} = target "
          f"-{target_mag - brightest:.2f}/+{dmag_faint}"
          f"{' (saturation limit)' if brightest == mag_limit else ''}, |dcol|<{dcol}, "
          f"d<{radius:g}, no neighbor within {isolation:g} pix): {n_psf}"
          f" ({crowded.sum()} rejected for a neighbor)"
          f"   reference stars: {reference.sum()}   calibration stars: {calibration.sum()}")
    if not 20 <= n_psf <= 40:
        print(f"WARNING: {n_psf} PSF stars; MORIA wants 20-40 "
              f"(change dmag_bright / dmag_faint / dcol / radius)")

    # the star lists
    write_star_lists(cmd_folder, master_filter, color_filter, x, y, n_id,
                     m_master, m_color, psf, reference, calibration)

    # the plots
    selection = {"psf": psf & ~is_target, "crowded": crowded, "reference": reference,
                 "calibration": calibration, "n_psf": n_psf, "isolation": isolation}
    window = {"brightest": brightest, "faintest": faintest, "dcol": dcol,
              "radius": radius, "cal_mag": cal_mag, "cal_dmag": cal_dmag,
              "cal_dcol": cal_dcol, "cal_radius": cal_radius}
    stack = Path(directory) / "01.XYM" / master_filter / "outputq.fits"
    third = None
    if plot_filter:
        third = {"color": color3, "label": color3_label, "has_color": has_color3}
    plot_cmd_targ(cmd_folder, stack, master_filter, x, y, n_id, m_master, color,
                  color_label, has_color, third, selection, window)
    plot_cmd_cal(cmd_folder, master_filter, x, y, m_master, color, color_label,
                 has_color, selection, window)
    print("wrote show_cmd_targ.pdf and show_cmd_Cal.pdf (and .png) in 02.CMD/")


def write_star_lists(cmd_folder, master_filter, color_filter, x, y, n_id,
                     m_master, m_color, psf, reference, calibration):
    """
    Write NEARBY_SIM_STARS.XYIVB_targ, NEARBY_REF_STARS.XYIVB_targ,
    NOTFAR_CAL_STARS.XYIVB_targ and NEARBY_SIM_STARS.reg (see cmd_diagram).

    Used in: cmd_diagram.
    """
    psf_rows = np.flatnonzero(psf)
    upsf = np.ones(len(psf_rows), dtype=int)
    upsf[0] = 0                                         # the target is not a PSF star
    np.savetxt(cmd_folder / "NEARBY_SIM_STARS.XYIVB_targ",
               np.column_stack([x[psf_rows], y[psf_rows], m_master[psf_rows],
                                m_color[psf_rows], upsf]),
               fmt="%10.3f %10.3f %8.4f %8.4f %1d",
               header="xu         yu      miu      mvu   upsf \n"
                      f"miu = {master_filter}, mvu = {color_filter} (instrumental); "
                      "first line = target")

    np.savetxt(cmd_folder / "NEARBY_REF_STARS.XYIVB_targ",
               np.column_stack([x[reference], y[reference], m_master[reference],
                                m_color[reference]]),
               fmt="%10.3f %10.3f %8.4f %8.4f",
               header="xuref      yuref   miuref      mvuref \n"
                      f"miuref = {master_filter}, mvuref = {color_filter} (instrumental)")

    cal_rows = np.flatnonzero(calibration)
    np.savetxt(cmd_folder / "NOTFAR_CAL_STARS.XYIVB_targ",
               np.column_stack([x[cal_rows], y[cal_rows], m_master[cal_rows],
                                m_color[cal_rows], np.ones(len(cal_rows), dtype=int),
                                cal_rows + 1]),
               fmt="%10.3f %10.3f %8.4f %8.4f %1d %6d",
               header=" #  xuref      yuref    miuref   mvuref  upsf iMuref  \n"
                      f"miuref = {master_filter}, mvuref = {color_filter} (instrumental); "
                      "iMuref = line in the MATCHUP files")

    with open(cmd_folder / "NEARBY_SIM_STARS.reg", "w") as file:
        file.write("# Region file format: DS9 version 4.1\nphysical\n")
        file.write(f"point({x[0]:.3f},{y[0]:.3f}) # point=x 12 color=red text={{target}}\n")
        for k in psf_rows[1:]:
            file.write(f"circle({x[k]:.3f},{y[k]:.3f},3) # color=magenta text={{{n_id[k]}}}\n")

    print("wrote NEARBY_SIM_STARS.XYIVB_targ, NEARBY_REF_STARS.XYIVB_targ, "
          "NOTFAR_CAL_STARS.XYIVB_targ and NEARBY_SIM_STARS.reg in 02.CMD/")


def plot_cmd_targ(cmd_folder, stack, master_filter, x, y, n_id, m_master, color,
                  color_label, has_color, third, selection, window):
    """
    show_cmd_targ.pdf, the CMD with the PSF stars (upper left), the CMD of
    the third filter (upper right), the positions of the PSF stars (lower
    left) and the PSF stars in green on the master stack (lower right).
    The CMDs have every star of the chip, and the position panels only the
    region around the target.

    Used in: cmd_diagram.
    """
    psf = selection["psf"]
    crowded = selection["crowded"]
    isolation = selection["isolation"]
    measured = m_master != 0
    mag_range = (np.max(m_master[has_color]) + 0.3, np.min(m_master[has_color]) - 0.3)

    with plt.rc_context({"text.usetex": False, "font.size": 11}):
        fig, ax = plt.subplots(2, 2, figsize=(10, 10))

        # upper left, the CMD and the PSF-star window
        a1 = ax[0, 0]
        draw_stars(a1, color[has_color], m_master[has_color])
        draw_selected(a1, color[psf], m_master[psf], f"PSF Stars ({selection['n_psf']})")
        draw_rejected(a1, color[crowded], m_master[crowded], isolation)
        draw_target(a1, color[0], m_master[0])
        a1.set_ylim(*mag_range)
        a1.set_xlabel(color_label)
        a1.set_ylabel(f"{master_filter} (instrumental)")
        a1.set_title("CMD")
        a1.legend(loc="lower right", fontsize=9, frameon=True, framealpha=0.9)

        # upper right, the CMD of the third filter (not used in the selection)
        a2 = ax[0, 1]
        if third is not None:
            has3 = third["has_color"]
            draw_stars(a2, third["color"][has3], m_master[has3])
            both = psf & has3 & has_color
            draw_selected(a2, third["color"][both], m_master[both], "PSF Stars")
            if has3[0]:
                draw_target(a2, third["color"][0], m_master[0])
            a2.set_ylim(*mag_range)
            a2.set_xlabel(third["label"])
            a2.set_ylabel(f"{master_filter} (instrumental)")
            a2.set_title("CMD (not used in the selection)")
            a2.legend(loc="lower right", fontsize=9, frameon=True, framealpha=0.9)
        else:
            a2.text(0.5, 0.5, "no third filter", ha="center", va="center",
                    transform=a2.transAxes)
            a2.set_axis_off()

        # lower left, positions of the PSF stars
        a3 = ax[1, 0]
        near = near_target(x, y, measured, window["radius"])
        draw_stars(a3, x[near], y[near])
        draw_selected(a3, x[psf], y[psf], "PSF Stars")
        draw_rejected(a3, x[crowded], y[crowded], isolation)
        draw_target(a3, x[0], y[0])
        draw_radius(a3, x[0], y[0], window["radius"])
        zoom_to_target(a3, x, y, measured, window["radius"])
        a3.set_aspect("equal")
        a3.set_xlabel("x coord")
        a3.set_ylabel("y coord")
        a3.set_title("XY Coord")
        a3.legend(loc="lower right", fontsize=8, frameon=True, framealpha=0.9)

        # lower right, the PSF stars on the master stack
        a4 = ax[1, 1]
        if stack.is_file():
            image = fits.getdata(stack)
            header = fits.getheader(stack)
            # stack pixel (1-indexed) = master-frame coordinate + LTV,
            # only the region around the target is drawn
            ltv1 = header.get("LTV1", 0.0)
            ltv2 = header.get("LTV2", 0.0)
            half = 1.2 * window["radius"]
            ny, nx = image.shape
            i0 = int(max(np.floor(x[0] + ltv1 - half), 1))
            i1 = int(min(np.ceil(x[0] + ltv1 + half), nx))
            j0 = int(max(np.floor(y[0] + ltv2 - half), 1))
            j1 = int(min(np.ceil(y[0] + ltv2 + half), ny))
            image = image[j0 - 1:j1, i0 - 1:i1]
            extent = (i0 - 0.5 - ltv1, i1 + 0.5 - ltv1, j0 - 0.5 - ltv2, j1 + 0.5 - ltv2)
            norm = ImageNormalize(image[np.isfinite(image)], interval=PercentileInterval(99.5),
                                  stretch=AsinhStretch(0.05))
            a4.imshow(image, origin="lower", extent=extent, cmap=nb_cmap, norm=norm)
            a4.scatter(x[psf], y[psf], s=30, c="green", label="PSF Stars", zorder=4)
            draw_target(a4, x[0], y[0])
            zoom_to_target(a4, x, y, measured, window["radius"])
            a4.set_title(f"XY Coord on 01.XYM/{master_filter}/{stack.name}", fontsize=10)
            a4.set_xlabel("x coord")
            a4.set_ylabel("y coord")
        else:
            a4.text(0.5, 0.5, f"{stack} not found", ha="center", transform=a4.transAxes)
            a4.set_axis_off()

        fig.suptitle(f"target: {n_id[0]}")
        fig.tight_layout()
        fig.savefig(cmd_folder / "show_cmd_targ.pdf")
        fig.savefig(cmd_folder / "show_cmd_targ.png", dpi=150)   # for the notebook
        plt.close(fig)


def plot_cmd_cal(cmd_folder, master_filter, x, y, m_master, color, color_label,
                 has_color, selection, window):
    """
    show_cmd_Cal.pdf, the CMD and the positions of the calibration stars.

    Used in: cmd_diagram.
    """
    calibration = selection["calibration"]
    measured = m_master != 0
    mag_range = (np.max(m_master[has_color]) + 0.3, np.min(m_master[has_color]) - 0.3)

    with plt.rc_context({"text.usetex": False, "font.size": 11}):
        fig, ax = plt.subplots(1, 2, figsize=(10, 5))

        draw_stars(ax[0], color[has_color], m_master[has_color])
        draw_selected(ax[0], color[calibration], m_master[calibration],
                   f"Selected Stars ({calibration.sum()})")
        draw_target(ax[0], color[0], m_master[0])
        ax[0].set_ylim(*mag_range)
        ax[0].set_xlabel(color_label)
        ax[0].set_ylabel(f"{master_filter} (instrumental)")
        ax[0].set_title("CMD")
        ax[0].legend(loc="lower right", fontsize=9, frameon=True, framealpha=0.9)

        near = near_target(x, y, measured, window["cal_radius"])
        draw_stars(ax[1], x[near], y[near])
        draw_selected(ax[1], x[calibration], y[calibration], "Selected Stars")
        draw_target(ax[1], x[0], y[0])
        draw_radius(ax[1], x[0], y[0], window["cal_radius"])
        zoom_to_target(ax[1], x, y, measured, window["cal_radius"])
        ax[1].set_aspect("equal")
        ax[1].set_xlabel("x coord")
        ax[1].set_ylabel("y coord")
        ax[1].set_title("Calibration Stars")
        ax[1].legend(loc="lower right", fontsize=8, frameon=True, framealpha=0.9)

        fig.tight_layout()
        fig.savefig(cmd_folder / "show_cmd_Cal.pdf")
        fig.savefig(cmd_folder / "show_cmd_Cal.png", dpi=150)    # for the notebook
        plt.close(fig)


def draw_stars(ax, xs, ys):
    """
    Used in: plot_cmd_cal, plot_cmd_targ.
    """
    ax.scatter(xs, ys, s=5, c="k", label="All Stars", zorder=2, rasterized=True)


def draw_selected(ax, xs, ys, label):
    """
    Used in: plot_cmd_cal, plot_cmd_targ.
    """
    ax.scatter(xs, ys, s=30, c="purple", label=label, zorder=4)


def draw_rejected(ax, xs, ys, isolation):
    """
    Used in: plot_cmd_targ.
    """
    if len(xs) > 0:
        ax.scatter(xs, ys, s=15, c="red", zorder=3,
                   label=f"Rejected: neighbor < {isolation:g} pix ({len(xs)})")


def draw_target(ax, xt, yt):
    """
    Used in: plot_cmd_cal, plot_cmd_targ, plot_cmds, plot_radec.
    """
    ax.scatter(xt, yt, marker="x", lw=5, s=100, c="grey", label="Target", zorder=5)


def draw_radius(ax, x0, y0, radius):
    """
    Used in: plot_cmd_cal, plot_cmd_targ.
    """
    ax.add_patch(plt.Circle((x0, y0), radius, color="hotpink", fill=False, lw=2, zorder=4))


def zoom_to_target(ax, x, y, measured, radius):
    """
    Show the circle of this radius around the target (x[0], y[0]), and a
    bit more, but no more than the stars of the field.

    Used in: plot_cmd_cal, plot_cmd_targ.
    """
    half = 1.15 * radius
    ax.set_xlim(max(x[0] - half, x[measured].min() - 5), min(x[0] + half, x[measured].max() + 5))
    ax.set_ylim(max(y[0] - half, y[measured].min() - 5), min(y[0] + half, y[measured].max() + 5))


def near_target(x, y, measured, radius):
    """
    The measured stars in a square of 1.2 x radius around the target.

    Used in: plot_cmd_cal, plot_cmd_targ.
    """
    return measured & (np.abs(x - x[0]) < 1.2 * radius) & (np.abs(y - y[0]) < 1.2 * radius)


def plot_cmds(directory, master_filter, xlim=None, ylim=None, limits=None,
              mark=None, mark_id=None, mark_label="label", mark_ids=False):
    """
    One CMD for every pair of filters with a MATCHUP file in 02.CMD/, and the
    sky positions of the stars measured in every filter (plot_cmds.py of the
    LFA template).

    The star lists are made once, by cmd_diagram().This does not modify that.

    Each CMD is blue minus red against the magnitude of the master filter, or of
    the red filter if the master is not one of the two. A star is plotted only if
    both filters measured it. The target is the grey x.

    xlim, ylim  (lo, hi) of the color and magnitude axes of every CMD
                (by default all the stars, and bright is always up)
    limits      the limits of single CMDs, like {"F062-F213": {"xlim": (-1, 2)}}
    mark        a match_candidates() output (02.CMD/<stem>_matched.csv). Its
                matched stars are marked on every plot, a color and symbol
                per value of the mark_label column. A marked star not measured
                in both filters of a CMD is left out of that CMD (and listed).
    mark_id     a list of IDs (star_id column) to mark only these. The file
                names then end in _<ID>, so the plots of the full list stay
    mark_ids    True writes each marked star's ID next to it

    Writes in 02.CMD/ cmd_<blue>-<red>_<mag>.pdf for each CMD, and
    radec_all_filters.pdf.

    Used in: 01.cmd_diagram.ipynb (Step 2).
    """
    cmd_folder = Path(directory) / "02.CMD"
    stars = read_all_filters(directory, master_filter)
    filters = filters_in_cmd_folder(directory)
    if limits is None:
        limits = {}
    if not stars["is_target"][0]:
        print(f"WARNING: the first star of MATCHUP.{master_filter}.XYM.02 is not marked "
              f"#target (see put_target_first); the grey x is that star anyway")
    marks = None
    suffix = ""
    if mark is not None:
        marks = read_marks(directory, master_filter, mark, mark_label, "star_id", mark_id)
        print(f"{len(marks[0])} matched star(s) of {Path(mark).name} marked "
              f"({', '.join(marks[3])})")
        if mark_id:
            suffix = "_" + "_".join(mark_id)

    # every pair of filters, blue first (sorted by the number in the name)
    filters_blue_to_red = sorted(filters, key=lambda f: int(f[1:]))
    for i, blue in enumerate(filters_blue_to_red):
        for red in filters_blue_to_red[i + 1:]:
            magnitude_filter = master_filter if master_filter in (blue, red) else red
            m_blue = stars[f"mag_{blue}"].to_numpy()
            m_red = stars[f"mag_{red}"].to_numpy()
            mag = stars[f"mag_{magnitude_filter}"].to_numpy()
            measured = (m_blue != 0) & (m_red != 0)
            color = m_blue - m_red
            name = f"{blue}-{red}"

            with plt.rc_context({"text.usetex": False, "font.size": 11}):
                fig, ax = plt.subplots(figsize=(6, 7))
                ax.scatter(color[measured], mag[measured], s=1, c="k", lw=0,
                           label="All Stars", rasterized=True)
                if measured[0]:
                    draw_target(ax, color[0], mag[0])
                if marks is not None:
                    rows = marks[0]
                    ok = (m_blue[rows] != 0) & (m_red[rows] != 0)
                    if (~ok).any():
                        not_measured = [i for i, good in zip(marks[2], ok) if not good]
                        print(f"{blue} - {red}: not measured in both, not marked: "
                              + " ".join(not_measured))
                    draw_marks(ax, color[rows], mag[rows], ok, marks, mark_ids)
                ax.legend(loc="lower right")
                this_xlim = limits.get(name, {}).get("xlim", xlim)
                this_ylim = limits.get(name, {}).get("ylim", ylim)
                if this_xlim:
                    ax.set_xlim(*this_xlim)
                if this_ylim:
                    ax.set_ylim(max(this_ylim), min(this_ylim))   # bright (more negative) up
                else:
                    ax.invert_yaxis()
                ax.set_xlabel(f"{blue} - {red}")
                ax.set_ylabel(f"{magnitude_filter} (instrumental)")
                ax.set_title(f"CMD: {measured.sum()} stars")
                out = cmd_folder / f"cmd_{name}_{magnitude_filter}{suffix}.pdf"
                fig.savefig(out, dpi=600, bbox_inches="tight")
                plt.show()
            print(f"02.CMD/{out.name}: {measured.sum()} stars")

    plot_radec(cmd_folder, stars, filters, marks, mark_ids, suffix)


def read_marks(directory, master_filter, mark, label_col="label", id_col="star_id",
               only=None):
    """
    The matched stars of a match_candidates() output (<stem>_matched.csv),
    (rows, labels, ids, the different labels).
    Checks that each star is still on that line of the master MATCHUP file.

    Used in: plot_cmds.
    """
    with open(mark, newline="") as file:
        all_rows = list(csv.DictReader(file))
    if only:
        by_id = {row.get(id_col, ""): row for row in all_rows}
        for star_id in only:
            if star_id not in by_id:
                raise ValueError(f"no {id_col} {star_id} in {mark}")
            if by_id[star_id].get("match") != "1":
                raise ValueError(f"{id_col} {star_id} has no MATCHUP star "
                                 f"({by_id[star_id].get('flag', 'no match')}, nearest "
                                 f"{by_id[star_id].get('nid')} at "
                                 f"{by_id[star_id].get('sep_mas')} mas)")
        all_rows = [by_id[star_id] for star_id in only]
    matched = [row for row in all_rows if row.get("match") == "1"]

    header_lines, star_lines = read_matchup(matchup_file(Path(directory) / "02.CMD",
                                                         master_filter))
    for row in matched:
        if star_lines[int(row["row"])].split()[11] != row["nid"]:
            raise ValueError(f"{mark}: {row['nid']} is not on star line {row['row']} of "
                             f"MATCHUP.{master_filter}.XYM.02 (run match_candidates "
                             f"again on these MATCHUP files)")
    rows = np.array([int(row["row"]) for row in matched], dtype=int)
    labels = [row.get(label_col, "") for row in matched]
    ids = [row.get(id_col, "") for row in matched]
    return rows, labels, ids, list(dict.fromkeys(labels))


def draw_marks(ax, xs, ys, ok, marks, show_ids, size=55, edge="white"):
    """
    The marked stars (where ok) at xs, ys, color and symbol by label. The
    legend gives the number per label, or the ID for a single star.

    Used in: plot_cmds, plot_radec.
    """
    rows, labels, ids, different_labels = marks
    for k, label in enumerate(different_labels):
        this_label = ok & np.array([lab == label for lab in labels])
        text = ids[0] if len(rows) == 1 else f"{label} ({this_label.sum()})"
        ax.scatter(xs[this_label], ys[this_label], s=size,
                   marker=marker_symbols[k % len(marker_symbols)],
                   color=marker_colors[k % len(marker_colors)],
                   edgecolors=edge, linewidths=0.8, zorder=3, label=text)
    if show_ids:
        for x_star, y_star, star_id, good in zip(xs, ys, ids, ok):
            if good:
                ax.annotate(star_id, (x_star, y_star), xytext=(7, 5),
                            textcoords="offset points", fontsize=7, zorder=4)


def compass(ax, loc="upper right", length=19):
    """
    N and E arrows (length in points), for axes with RA increasing to the
    left and Dec up.

    Used in: plot_radec.
    """
    gap = 3                                    # space between arrow and label
    drawing = DrawingArea(length + 18, length + 18)
    x0, y0 = length + 14, 4                    # the corner of the two arrows
    arrows = [((0, length), (0, gap), "N", "center", "bottom"),
              ((-length, 0), (-gap, 0), "E", "right", "center")]
    for (dx, dy), (gx, gy), label, ha, va in arrows:
        drawing.add_artist(FancyArrowPatch((x0, y0), (x0 + dx, y0 + dy), arrowstyle="-|>",
                                           mutation_scale=10, lw=1.3, color="black",
                                           shrinkA=0, shrinkB=0))
        drawing.add_artist(plt.Text(x0 + dx + gx, y0 + dy + gy, label, ha=ha, va=va,
                                    fontsize=10))
    box = AnchoredOffsetbox(loc=loc, child=drawing, pad=0.3, borderpad=0.6, frameon=False)
    ax.add_artist(box)


def plot_radec(cmd_folder, stars, filters, marks=None, mark_ids=False, suffix=""):
    """
    radec_all_filters.pdf, the RA, Dec of the stars measured in every filter
    (columns 18-19 of the master MATCHUP file), east to the left.

    Used in: plot_cmds.
    """
    measured = np.ones(len(stars), dtype=bool)
    for filter_name in filters:
        measured = measured & (stars[f"mag_{filter_name}"].to_numpy() != 0)
    ra = stars["ra"].to_numpy()
    dec = stars["dec"].to_numpy()

    with plt.rc_context({"text.usetex": False, "font.size": 11}):
        fig, ax = plt.subplots(figsize=(7, 7))
        ax.scatter(ra[measured], dec[measured], s=1, c="k", lw=0, label="All Stars",
                   rasterized=True)
        draw_target(ax, ra[0], dec[0])
        if marks is not None:
            rows = marks[0]
            draw_marks(ax, ra[rows], dec[rows], np.ones(len(rows), dtype=bool), marks,
                       mark_ids, size=90, edge="black")
        ax.legend(loc="lower right")
        # east to the left, and 1 deg of RA as wide as cos(Dec) deg of Dec
        ax.invert_xaxis()
        ax.set_aspect(1 / np.cos(np.radians(np.median(dec[measured]))))
        ax.ticklabel_format(useOffset=False, style="plain")
        ax.xaxis.set_major_locator(plt.MaxNLocator(5))
        ax.set_xlabel("RA (deg)")
        ax.set_ylabel("Dec (deg)")
        ax.set_title(f"measured in {', '.join(filters)}: {measured.sum()} stars")
        compass(ax)
        out = cmd_folder / f"radec_all_filters{suffix}.pdf"
        fig.savefig(out, dpi=600, bbox_inches="tight")
        plt.show()
    print(f"02.CMD/{out.name}: {measured.sum()} stars")


def make_master_matchup(directory, master_filter):
    """
    Join the photometry of the MATCHUP files of 02.CMD/ into one catalog,
    02.CMD/MATCHUP.MASTER.XYM, with one line per star of the master list, in the
    same order, with the columns
        xbar xsig ybar ysig        position (master MATCHUP file)
        m<F> s<F>                  mbar, msig of every filter, the master
                                   first
        RA Dec                     degrees (master MATCHUP file, columns 18-19)
    mbar = 0 and msig = 9.999 are kept as they are (not measured in enough of
    that filter's images). A comment at the end of a master line (#target)
    is kept. Only for looking at the photometry, no later step reads it.

    Used in: 01.cmd_diagram.ipynb (Step 3).
    """
    cmd_folder = Path(directory) / "02.CMD"
    filters = filters_master_first(directory, master_filter)

    # the split star lines of every file, and the comments of the master's
    columns = {}
    comments = []
    for filter_name in filters:
        header_lines, star_lines = read_matchup(matchup_file(cmd_folder, filter_name))
        columns[filter_name] = []
        for line in star_lines:
            data, mark, comment = line.rstrip("\n").partition("#")
            columns[filter_name].append(data.split())
            if filter_name == master_filter:
                comments.append(mark + comment)

    # the files must have the same stars in the same order
    master = columns[master_filter]
    for filter_name in filters[1:]:
        other = columns[filter_name]
        if len(other) != len(master):
            raise ValueError(f"MATCHUP.{filter_name}.XYM.02 has {len(other)} stars, "
                             f"MATCHUP.{master_filter}.XYM.02 {len(master)}")
        for k in range(len(master)):
            if master[k][11] != other[k][11]:
                raise ValueError(f"star line {k + 1} is {master[k][11]} in "
                                 f"MATCHUP.{master_filter}.XYM.02 but {other[k][11]} "
                                 f"in MATCHUP.{filter_name}.XYM.02")

    out = cmd_folder / "MATCHUP.MASTER.XYM"
    with open(out, "w", encoding="latin-1") as file:
        header = "#   xbar        xsig        ybar        ysig"
        for filter_name in filters:
            number = filter_name[1:]
            header += f"        m{number}        s{number}"
        file.write(header + "            RA           Dec\n")
        for k in range(len(master)):
            a = master[k]
            values = [a[0], a[3], a[1], a[4]]                    # xbar xsig ybar ysig
            for filter_name in filters:
                values += [columns[filter_name][k][2], columns[filter_name][k][5]]
            line = f"{float(values[0]):11.4f}"
            for value in values[1:]:
                line += f"{float(value):12.4f}"
            line += f" {float(a[17]):13.8f} {float(a[18]):13.8f}"
            if comments[k]:
                line += " " + comments[k]
            file.write(line + "\n")

    n_all = 0
    for k in range(len(master)):
        if all(float(columns[f][k][2]) != 0 for f in filters):
            n_all = n_all + 1
    print(f"02.CMD/{out.name}: {len(master)} stars, {n_all} measured in all of "
          f"{', '.join(filters)}")


##############################################################
##################02.creating_psf.ipynb#######################
##############################################################

loc_trans_scripts = ["make_IN_files.src", "run_xym2mat.src",
                     "run_img2extract_roman_psflist_simst.src",
                     "run_img2extract_roman_psflist_Cal.src",
                     "img2extract_roman_psflist.F", "xym2mat.F"]
extract_psf_scripts = ["run_uvp2psf_simst_1.src", "run_uvp2psf_simst_2.src",
                       "subtract_neighbors.py", "uvp2psf_roman.F", "library_psfs.py"]


def loc_trans(directory, master_filter):
    """
    0. copy in the three star lists of 02.CMD/ and the star lists (*.xympqrds) of 01.XYM/<F>/
    1. make_IN_files.src writes IN.xym2mat and IN.img2sam_roman
    2. run_xym2mat.src matches every image to the reference stars (MAT.nnn)
    3. run_img2extract_roman_psflist_simst.src cuts out the pixels around the PSF stars
    4. run_img2extract_roman_psflist_Cal.src cuts out the pixels around the calibration stars
    A filter stops at the first step that does not work. The others still run.

    Used in: 02.creating_psf.ipynb.
    """
    
    directory = Path(directory)
    
    steps = [("source make_IN_files.src", "make_IN_files.log"),
             ("source run_xym2mat.src", "run_xym2mat_src.log"),
             ("source run_img2extract_roman_psflist_simst.src", "run_img2extract_simst_src.log"),
             ("source run_img2extract_roman_psflist_Cal.src", "run_img2extract_Cal_src.log")]
    
    for filter_name in filters_master_first(directory, master_filter):
        folder = make_filter_folder(directory / "03.LOC_TRANS", filter_name, loc_trans_scripts)
        if not compile_xym_programs(folder, programs=("xym2mat",)):
            print(f"{filter_name}: there was a problem compiling xym2mat in {folder}")
            continue
        set_line(folder / "make_IN_files.src", "MASTERLIST=",
                 f"MASTERLIST=../../02.CMD/MATCHUP.{master_filter}.XYM.02")
        
        # copy in the star lists
        
        for star_list in sorted((directory / "02.CMD").glob("*.XYIVB_targ")):
            shutil.copy2(star_list, folder / star_list.name)
        for old_star_list in folder.glob("*.xympqrds"):
            old_star_list.unlink()
        for star_list in sorted((directory / "01.XYM" / filter_name).glob("*.xympqrds")):
            shutil.copy2(star_list, folder / star_list.name)
        for command, log_name in steps:
            if not run_script(folder, command, log_name):
                print(f"  There was a problem with this step. See {folder / log_name}")
                break


def extract_psf_1(directory, master_filter, subtract_neighbors=True):
    """
    0. copy in the pixels of 03.LOC_TRANS/<F>/ and the three star lists
    2. subtract_neighbors.py takes the light of the neighboring stars out of the pixels
        (subtract_neighbors=False skips it, and the PSF is made from the pixels as they are)
    2. IN.good_psf_list.1, the target = 0, every other star = 1
    3. run_uvp2psf_simst_1.src writes psfout_simst1.fits (the PSF),
       show_psf_simst1.fits and show_str_simst1.fits (the residual panels of Step 3)

    Used in: 02.creating_psf.ipynb.
    """
    directory = Path(directory)
    n_stars = count_psf_stars(directory)
    for filter_name in filters_master_first(directory, master_filter):
        folder = make_filter_folder(directory / "04.EXTRACT_PSF", filter_name, extract_psf_scripts)
        set_line(folder / "subtract_neighbors.py", "MASTER = ", f'MASTER = "{master_filter}"')
        # copy in the pixels and the star lists
        loc_trans_folder = directory / "03.LOC_TRANS" / filter_name
        pixel_files = [loc_trans_folder / "img2extract_roman_psflist_simst.uvp.gz",
                       loc_trans_folder / "img2extract_roman_psflist_Cal.uvp.gz"]
        missing = [file.name for file in pixel_files if not file.exists()]
        if len(missing) > 0:
            print(f"  No {', '.join(missing)} in 03.LOC_TRANS/{filter_name}/ (run Step 1 again)")
            continue
        for file in pixel_files + sorted(loc_trans_folder.glob("*.XYIVB_targ")):
            shutil.copy2(file, folder / file.name)
       
        # the library PSF of the detector of every image (IN.library_psf).
        if not run_script(folder, f"'{sys.executable}' library_psfs.py", "library_psfs.log"):
            print(f"See {folder / 'library_psfs.log'}")
            continue

        # take out the light of the neighbours
        neighbor_file = folder / "img2extract_roman_psflist_simst_nbsub.uvp.gz"
        if subtract_neighbors:
            if not run_script(folder, f"'{sys.executable}' subtract_neighbors.py",
                              "subtract_neighbors.log"):
                print(f"See {folder / 'subtract_neighbors.log'}")
                continue
        elif neighbor_file.exists():
            neighbor_file.unlink()
            
        # the first PSF, from every PSF star (the target is star 0)
        good_psf = [0] + [1] * (n_stars - 1)
        write_good_psf_list(folder, good_psf, 1)
        if not run_script(folder, "source run_uvp2psf_simst_1.src", "run_uvp2psf_simst_1_src.log"):
            print(f"See {folder / 'run_uvp2psf_simst_1.log'}")


def extract_psf_2(good_psf, directory):
    """
    good_psf has one list per filter, like {"F213": [0, 1, 0, 1, 1]}, with
    1 = use the star and 0 = do not, in the order of NEARBY_SIM_STARS.XYIVB_targ.
    Writes IN.good_psf_list.2 and runs run_uvp2psf_simst_2.src, which writes
    psfout_simst2.fits (the PSF used in 06.FIT).

    Used in: 02.creating_psf.ipynb.
    """
    directory = Path(directory)
    n_stars = count_psf_stars(directory)
    for filter_name, good in good_psf.items():
        folder = directory / "04.EXTRACT_PSF" / filter_name
        if len(good) != n_stars:
            print(f"  There is a problem. {len(good)} values for {n_stars} PSF stars "
                  f"(02.CMD/NEARBY_SIM_STARS.XYIVB_targ)")
            continue
        if good[0] == 1:
            print("  WARNING: panel 0 (the target) is used for the PSF")
        write_good_psf_list(folder, [int(value) for value in good], 2)
        if not run_script(folder, "source run_uvp2psf_simst_2.src", "run_uvp2psf_simst_2_src.log"):
            print(f"  PROBLEM in {filter_name} .See {folder / 'run_uvp2psf_simst_2.log'}")


def count_psf_stars(directory):
    """
    The number of star lines in 02.CMD/NEARBY_SIM_STARS.XYIVB_targ (the target is the first).

    Used in: extract_psf_1, extract_psf_2.
    """
    return count_stars(Path(directory) / "02.CMD" / "NEARBY_SIM_STARS.XYIVB_targ")


def write_good_psf_list(folder, good_psf, iteration):
    """
    Write IN.good_psf_list.<iteration> in an 04.EXTRACT_PSF/<F>/ folder, one line per
    PSF star (star number, then 1 = use it for the PSF or 0 = do not use it).

    Used in: extract_psf_1, extract_psf_2.
    """
    with open(Path(folder) / f"IN.good_psf_list.{iteration}", "w") as file:
        for i in range(1, len(good_psf) + 1):
            file.write(f"{i:2d}   {good_psf[i - 1]}\n")


#########################################################################
########################## 03.fitting_psfs.ipynb ########################
#########################################################################

fit_scripts = ["run_uvp2tri_NOscon_fs_asym_mcmc.src", "run_mcmc_expand_average.src",
               "uvp2tri_roman.F", "mcmc_expand_average.F"]


def make_fit_folder(directory, filter_name, fit_folder):
    """
    Make the folder 06.FIT/<F>/<fit_folder>/ with the scripts of scripts/06.FIT/
    in it (the same scripts for 1, 2 and 3 stars). A script that is already in
    the folder is kept as it is.
    Returns the folder.

    Used in: fit_dataprep.
    """
    fit_folder_path = Path(directory) / "06.FIT" / filter_name / fit_folder
    fit_folder_path.mkdir(parents=True, exist_ok=True)
    for script in fit_scripts:
        if (fit_folder_path / script).exists():
            continue
        source = Path(directory) / "scripts" / "06.FIT" / script
        if not source.exists():
            raise FileNotFoundError(f"no {source} (copy scripts/ from LFA_TEMPLATE_noData)")
        shutil.copy2(source, fit_folder_path / script)
        print(f"06.FIT/{filter_name}/{fit_folder}/{script}: copied from scripts/06.FIT/")
    return fit_folder_path


def fit_dataprep(directory, filter_name, fit_folder, positions, fluxes, steps,
                 nmcmc, box, chi2cut, separation_sigma=None):
    """
    Copy in the PSF (04.EXTRACT_PSF/<F>/psfout_simst2.fits) and write IN.uvp2tri_NOscon_fs_asym_mcmc,
    the input file of the fit.
        positions   x1 y1 x2 y2 x3 y3, starting positions (pixels from the target)
        fluxes      f1 f2, starting flux fractions (star 3 gets 1 - f1 - f2)
        steps       dr1 dr2 dr3 df1 df2, the MCMC step sizes
        nmcmc       the number of MCMC steps
        box         the fit uses the pixels within box pixels of the target in x and y
        chi2cut     pixels with a chi2 above this are removed
        separation_sigma
                    None, or the width (pixels) of uvp2tri_roman's constraint on the
                    offset of star 2 from star 1, a Gaussian centred on 0 in x and in y

    Used in: fit_dataprep_onestar, fit_dataprep_threestar, fit_dataprep_twostar.
    """
    folder = make_fit_folder(directory, filter_name, fit_folder)
    psf = Path(directory) / "04.EXTRACT_PSF" / filter_name / "psfout_simst2.fits"
    if not psf.exists():
        print(f"There is no PSF yet.")
        return
    shutil.copy2(psf, folder / psf.name)

    for old_file in list(folder.glob("libpsf_*.fits")) + [folder / "IN.library_psf"]:
        old_file.unlink(missing_ok=True)
    for library_file in list(psf.parent.glob("libpsf_*.fits")) + [psf.parent / "IN.library_psf"]:
        if library_file.exists():
            shutil.copy2(library_file, folder / library_file.name)
    lines = ["psfout_simst2.fits",
             "simst",
             filter_name,
             "0.0  99999.  0.0  99999." if separation_sigma is None
             else f"0.0  {separation_sigma}  0.0  {separation_sigma}",
             " ".join(str(value) for value in list(positions) + list(fluxes)),
             " ".join(str(value) for value in steps),
             "1.0",
             str(int(nmcmc)),
             f"{-box} {box} {-box} {box} {chi2cut}"]
    with open(folder / "IN.uvp2tri_NOscon_fs_asym_mcmc", "w") as file:
        for line in lines:
            file.write(line + "\n")


def fit_dataprep_onestar(directory, filter_name, x1=0.0, y1=0.0, step1=0.01,
                         nmcmc=150000, box=3.5, chi2cut=45):
    """
    The input file of the 1-star fit, 06.FIT/<F>/1star-fit/. One star at (x1, y1)
    pixels from the target. step1 is the MCMC step of its position. Aim for an
    acceptance rate of 0.2 to 0.5 (a larger step gives a smaller rate).

    Used in: 03.fitting_psfs.ipynb.
    """
    fit_dataprep(directory, filter_name, "1star-fit",
                 positions=[x1, y1, 0.0, 0.0, 0.0, 0.0], fluxes=[1.0, 0.0],
                 steps=[step1, 0.0, 0.0, 0.0, 0.0],
                 nmcmc=nmcmc, box=box, chi2cut=chi2cut)


def fit_dataprep_twostar(directory, filter_name, x1=-0.5, y1=0.25, x2=0.5, y2=-0.17,
                         f1=0.55, f2=0.45, step1=0.01, step2=0.01,
                         flux_step1=0.01, flux_step2=0.01,
                         nmcmc=150000, box=3.5, chi2cut=45):
    """
    The input file of the 2-star fit, 06.FIT/<F>/2star-fit/. Two stars at (x1, y1)
    and (x2, y2) pixels from the target, with flux fractions f1 and f2
    (f1 + f2 = 1). The defaults are the example of the template, from an earlier target.

    Used in: 03.fitting_psfs.ipynb.
    """
    fit_dataprep(directory, filter_name, "2star-fit",
                 positions=[x1, y1, x2, y2, 0.0, 0.0], fluxes=[f1, f2],
                 steps=[step1, step2, 0.0, flux_step1, flux_step2],
                 nmcmc=nmcmc, box=box, chi2cut=chi2cut)


def fit_dataprep_threestar(directory, filter_name, x1=-0.5, y1=0.01, x2=0.4, y2=-0.01,
                           x3=-0.001, y3=0.004, f1=0.2, f2=0.4,
                           step1=0.01, step2=0.01, step3=0.01,
                           flux_step1=0.01, flux_step2=0.01,
                           nmcmc=150000, box=3.5, chi2cut=45, separation_sigma=None):
    """
    The input file of the 3-star fit, 06.FIT/<F>/3star-fit/. Three stars at
    (x1, y1), (x2, y2), (x3, y3) pixels from the target, with flux fractions f1,
    f2 and 1 - f1 - f2. The default values are the examples of the HST notebook.
    separation_sigma (pixels) turns on uvp2tri_roman's constraint that keeps
    stars 1 and 2 together (see fit_dataprep).

    Used in: 03.fitting_psfs.ipynb.
    """
    fit_dataprep(directory, filter_name, "3star-fit",
                 positions=[x1, y1, x2, y2, x3, y3], fluxes=[f1, f2],
                 steps=[step1, step2, step3, flux_step1, flux_step2],
                 nmcmc=nmcmc, box=box, chi2cut=chi2cut, separation_sigma=separation_sigma)


def run_fit(directory, filter_name, fit_folder):
    """
    2. run_uvp2tri_NOscon_fs_asym_mcmc.src fits the target's pixels by MCMC
    3. run_mcmc_expand_average.src writes expanded_mcmc.txt and the mean of each
       value in the last MCMC run, after its first 50000 steps (the burn-in)
    4. plot_corners.py makes the corner plot, expanded_mcmc_corner.pdf/.png
    5. plot_position_contours.py makes <F>_position_contours.pdf/.png
    Returns the acceptance rate as text.

    Used in: fit_final, tri_fit_opt.
    """
    folder = Path(directory) / "06.FIT" / filter_name / fit_folder
    print(f"\n06.FIT/{filter_name}/{fit_folder}")
    if not (folder / "IN.uvp2tri_NOscon_fs_asym_mcmc").exists():
        print(f"Run the fit_dataprep cell first)")
        return f"{filter_name}/{fit_folder}: not run"

    if not run_script(folder, "source run_uvp2tri_NOscon_fs_asym_mcmc.src",
                      "run_uvp2tri_NOscon_fs_asym_mcmc_src.log"):
        print(f"See {folder / 'run_uvp2tri_NOscon_fs_asym_mcmc.log'}")
        return f"{filter_name}/{fit_folder}: failed"

    run_script(folder, "source run_mcmc_expand_average.src", "run_mcmc_expand_average_src.log")
    # Plot corners and contours
    plot_corners(directory, filter_name, fit_folder)
    contours_script = Path(directory).resolve() / "scripts" / "06.FIT" / "plot_position_contours.py"
    run_script(folder, f"'{sys.executable}' '{contours_script}' --burn {mcmc_burn_in(folder)}",
               "plot_position_contours.log")

    rate, accepted, rejected = acceptance_rate(folder)
    return (f"{filter_name}/{fit_folder}: MCMC acceptance rate = {rate:.4f} "
            f"({accepted} accepted, {rejected} rejected)")


def fit_final(directory, filter_name):
    """
    Run the 1-star and the 2-star fit of one filter (run_fit).
    Returns the two acceptance rates as text.

    Used in: 03.fitting_psfs.ipynb (Step 1, Step 5).
    """
    string_1star = run_fit(directory, filter_name, "1star-fit")
    string_2star = run_fit(directory, filter_name, "2star-fit")
    return string_1star, string_2star


def tri_fit_opt(directory, filter_name):
    """
    Run the (optional) 3-star fit of one filter (run_fit). Returns the acceptance rate as text.

    Used in: 03.fitting_psfs.ipynb.
    """
    return run_fit(directory, filter_name, "3star-fit")


def acceptance_rate(folder):
    """
    The acceptance rate of the last MCMC run of one fit (the fit is run again after
    each removed pixel). Returns (rate, accepted, rejected).

    Used in: fit_summary, run_fit.
    """
    accepted, rejected = 0, 0
    log_text = (Path(folder) / "run_uvp2tri_NOscon_fs_asym_mcmc.log").read_text(errors="replace")
    for line in log_text.splitlines():
        if "accepted, rejected" in line:
            accepted, rejected = int(line.split()[-2]), int(line.split()[-1])
    rate = accepted / (accepted + rejected) if accepted + rejected > 0 else 0.0
    return rate, accepted, rejected


def read_chain(chain_file):
    """
    Read expanded_mcmc.txt, one row per MCMC step. A line with two numbers run
    together (a value too large for its column) becomes a row of NaN, so the row
    numbers stay the step numbers.

    Used in: two_star_chain.
    """
    rows = []
    n_columns = None
    with open(chain_file) as file:
        for line in file:
            if line.startswith("#") or not line.strip():
                continue
            words = line.split()
            if n_columns is None:
                n_columns = len(words)
            try:
                values = [float(word) for word in words]
            except ValueError:
                values = []
            rows.append(values if len(values) == n_columns else [np.nan] * n_columns)
    return np.array(rows)


def mcmc_burn_in(folder, burn=50000):
    """
    The number of steps of expanded_mcmc.txt to leave out. uvp2tri_roman runs
    the MCMC more than once (the errors are rescaled after the first run) and only
    the last run is the posterior. This leaves out every earlier run, then burn
    steps of the last run, as run_mcmc_expand_average.src does.

    Used in: plot_corners, run_fit, two_star_chain.
    """
    folder = Path(folder)
    nmcmc = int(float((folder / "IN.uvp2tri_NOscon_fs_asym_mcmc").read_text().splitlines()[7].split()[0]))
    n_lines = count_stars(folder / "expanded_mcmc.txt")        # the lines that are not "#"
    n_runs = max(1, round(n_lines / (nmcmc + 1)))
    return (n_runs - 1) * (nmcmc + 1) + burn


def fit_best_values(folder):
    """
    The best fit of a uvp2tri_roman fit, from uvp2tri_scon_fsky_<F>.05.final_fit
    (X1MIN ... F2MIN, A1_min), with the names of the columns of expanded_mcmc.txt.
    An empty dictionary if the file is not there.

    Used in: plot_corners.
    """
    final_fit = sorted(Path(folder).glob("uvp2tri_scon_fsky_*.05.final_fit"))
    if len(final_fit) == 0:
        return {}
    best = {}
    for line in final_fit[0].read_text(errors="replace").splitlines():
        words = line.replace("#", " ").replace("=", " ").split()
        if len(words) == 2 and words[0] in ("X1MIN", "Y1MIN", "X2MIN", "Y2MIN", "X3MIN", "Y3MIN",
                                            "F1MIN", "F2MIN", "A1_min"):
            best[words[0]] = float(words[1])
    names = {"X1MIN": "x1", "Y1MIN": "y1", "X2MIN": "x2", "Y2MIN": "y2", "X3MIN": "x3", "Y3MIN": "y3",
             "F1MIN": "f1", "F2MIN": "f2", "A1_min": "A0"}
    values = {names[key]: value for key, value in best.items()}
    if {"f1", "f2", "A0"} <= set(values):
        values["flux1"] = values["f1"] * values["A0"]
        values["flux2"] = values["f2"] * values["A0"]
        values["flux3"] = (1 - values["f1"] - values["f2"]) * values["A0"]
    return values


def plot_corners(directory, filter_name, fit_folder, burn=None, exclude=None, style="default"):
    """
    expanded_mcmc_corner.pdf/.png, made by scripts/06.FIT/plot_corners.py.
        burn      the steps left out (None uses mcmc_burn_in)
        exclude   the columns to leave out. By default flux1 in a 1-star fit
                  (it is the same as A0). Columns that do not change and chi2
                  are always left out by plot_corners.py.
        style     "default" (corner) or "nonbinary" (dark gray, purple, yellow, white)
    The best fit of the fit (fit_best_values) is drawn as green lines.
    Returns the path of the .png (None if the plot was not made).

    Used in: 03.fitting_psfs.ipynb, run_fit.
    """
    folder = Path(directory) / "06.FIT" / filter_name / fit_folder
    if not (folder / "expanded_mcmc.txt").exists():
        print(f"06.FIT/{filter_name}/{fit_folder}: no expanded_mcmc.txt (run the fit first)")
        return None
    if exclude is None:
        exclude = ["flux1"] if fit_folder == "1star-fit" else []
    if burn is None:
        burn = mcmc_burn_in(folder)

    corners_script = Path(directory).resolve() / "scripts" / "06.FIT" / "plot_corners.py"
    command = f"'{sys.executable}' '{corners_script}' expanded_mcmc.txt --burn {burn} --style {style}"
    if len(exclude) > 0:
        command += " --exclude " + " ".join(exclude)
    best = fit_best_values(folder)
    if len(best) > 0:
        command += " --best " + " ".join(f"{name}={value}" for name, value in best.items())
    run_script(folder, command, "plot_corners.log")
    png = folder / "expanded_mcmc_corner.png"
    return png if png.exists() else None


def read_fit_average(log_file):
    """
    The averages that run_mcmc_expand_average.src writes at the end of its log, as
    a dictionary name: (mean, RMS). The names are x1, y1, x2, y2, x3, y3, f1, f2, A0,
    flux1, flux2, x2-x1, y2-y1, and x, y (the weighted average position of stars 1 and 2).

    Used in: fit_summary.
    """
    lines = Path(log_file).read_text(errors="replace").splitlines()
    first = [i for i, line in enumerate(lines) if line.split()[:1] == ["x1"]][-1]
    averages = {}
    # two blocks, each a line of names, a line of means and a line of RMS
    for start in [first, first + 3]:
        names = lines[start].split()
        means = lines[start + 1].split()
        rms = lines[start + 2].split()[1:]
        for name, mean, error in zip(names, means, rms):
            averages[name] = (float(mean), float(error))
    # the weighted average position, "x +- dx   y +- dy"
    x, _, dx, y, _, dy = lines[first + 8].split()
    averages["x"] = (float(x), float(dx))
    averages["y"] = (float(y), float(dy))
    return averages


def fit_summary(directory, filters):
    """
    The final values of the 1-, 2- and 3-star fits of every filter in filters, from
    run_mcmc_expand_average.log in 06.FIT/<F>/<n>star-fit/. One row per fit, each
    value as mean ± RMS of the last MCMC run after the burn-in. x, y is the weighted average
    position of stars 1 and 2. Positions are in pixels from the target.

    Used in: 03.fitting_psfs.ipynb.
    """
    rows = []
    for filter_name in filters:
        for fit_folder in ["1star-fit", "2star-fit", "3star-fit"]:
            folder = Path(directory) / "06.FIT" / filter_name / fit_folder
            log_file = folder / "run_mcmc_expand_average.log"
            if not log_file.exists():
                continue
            row = {"filter": filter_name, "fit": fit_folder,
                   "acceptance": round(acceptance_rate(folder)[0], 3)}
            for name, (mean, error) in read_fit_average(log_file).items():
                if mean == 0 and error == 0:
                    row[name] = ""
                else:
                    row[name] = f"{mean:.3f} ± {error:.3f}"
            rows.append(row)
    return pd.DataFrame(rows)


def two_star_chain(directory, filter_name, fit_folder="2star-fit", burn=None):
    """
    The MCMC chain of a fit (expanded_mcmc.txt) after the burn-in, as a table
    with the columns x1 y1 x2 y2 x3 y3 f1 f2 A0 flux1 flux2 flux3 chi2.

    Used in: HST_separation_conversion.
    """
    folder = Path(directory) / "06.FIT" / filter_name / fit_folder
    if burn is None:
        burn = mcmc_burn_in(folder)
    names = ["x1", "y1", "x2", "y2", "x3", "y3", "f1", "f2", "A0", "flux1", "flux2", "flux3", "chi2"]
    chain = pd.DataFrame(read_chain(folder / "expanded_mcmc.txt"), columns=names)
    return chain.iloc[burn:].dropna().reset_index(drop=True)


def HST_separation_conversion(directory, filters, fit_folder="2star-fit", pixel_scale_mas=110.0, burn=None):
    """
    The East and North separation of star 1 from star 2, and the magnitudes of
    stars 1 and 2, for one fit (fit_folder, like "2star-fit" or "3star-fit")
    of every filter in filters. One row per filter.

    It works like the HST conversion script. The positions (pixels of the
    master frame) are turned by the angle of the stack on the sky (stack_angle,
    like PA_APER), then multiplied by pixel_scale_mas (110 mas per pixel for
    the Roman WFI). For these images x' points west, so the east separation is
    x2' - x1' and the north separation is y1' - y2'.

    This is done for every step of the MCMC chain after the burn-in, and each
    value is the median and the rms of the steps. mag1 and mag2 are
    instrumental, -2.5 log10(flux), with flux in the units of the empirical PSF.
    mag1_AB and mag2_AB are calibrated with equation 1 of Terry et al. (2026),
    roman_ab_calibration. zp_AB_spread is the spread of the zero point between
    the detectors and zp_AB_err the uncertainty of the calibration. mag1_Vega and
    mag2_Vega are mag_AB - roman_vega_ab (not for F146).

    Used in: 03.fitting_psfs.ipynb.
    """
    if fit_folder == "1star-fit":
        print("A 1star-fit has only one star, so there is no separation. Use 2star-fit or 3star-fit.")
        return pd.DataFrame()
    rows = []
    for filter_name in filters:
        folder = Path(directory) / "06.FIT" / filter_name / fit_folder
        if not (folder / "expanded_mcmc.txt").exists():
            print(f"{filter_name}: no {fit_folder} (no expanded_mcmc.txt in {folder})")
            continue
        chain = two_star_chain(directory, filter_name, fit_folder, burn)
        angle = stack_angle(directory, filter_name)
        theta = np.radians(angle)
        # the HST script. Turn both stars by theta
        x1_turned = chain["x1"] * np.cos(theta) - chain["y1"] * np.sin(theta)
        y1_turned = chain["x1"] * np.sin(theta) + chain["y1"] * np.cos(theta)
        x2_turned = chain["x2"] * np.cos(theta) - chain["y2"] * np.sin(theta)
        y2_turned = chain["x2"] * np.sin(theta) + chain["y2"] * np.cos(theta)
        calibration = roman_ab_calibration(directory, filter_name, pixel_scale_mas)
        steps = pd.DataFrame({
            "x1": chain["x1"], "y1": chain["y1"], "x2": chain["x2"], "y2": chain["y2"],
            "east_mas": (x2_turned - x1_turned) * pixel_scale_mas,
            "north_mas": (y1_turned - y2_turned) * pixel_scale_mas,
            "flux1": chain["flux1"], "flux2": chain["flux2"],
            "mag1": -2.5 * np.log10(chain["flux1"]),
            "mag2": -2.5 * np.log10(chain["flux2"]),
        })
        steps["separation_mas"] = np.hypot(steps["east_mas"], steps["north_mas"])
        steps["mag1_AB"] = steps["mag1"] + calibration["offset"]
        steps["mag2_AB"] = steps["mag2"] + calibration["offset"]
        names = ["x1", "y1", "x2", "y2", "east_mas", "north_mas", "separation_mas",
                 "flux1", "flux2", "mag1", "mag2", "mag1_AB", "mag2_AB"]
        if filter_name != "F146":
            vega_ab = roman_vega_ab(filter_name)
            steps["mag1_Vega"] = steps["mag1_AB"] - vega_ab
            steps["mag2_Vega"] = steps["mag2_AB"] - vega_ab
            names = names + ["mag1_Vega", "mag2_Vega"]
        row = {"filter": filter_name, "fit": fit_folder, "angle_deg": round(angle, 3),
               "steps": len(chain)}
        for name in names:
            row[name] = steps[name].median()
            row[name + "_err"] = steps[name].std()
        for name in ["zp_AB", "zp_AB_spread", "zp_AB_err", "psf_light", "EE"]:
            row[name] = calibration[name]
        rows.append(row)
    return pd.DataFrame(rows)


#############################################
### AB and Vega magnitudes    ###
#############################################
# AB mag = m_inst + ZP_AB + EE term, equation 1 of Terry et al. (2026, arXiv:2612.19240).
# Vega magnitudes with synphot + stsynphot, as on(roman-docs.stsci.edu).

# radius [pixels] within which the library PSF of Terry et al. (2026) has unit flux (Table 4)
roman_r_norm = {"F062": 5.5, "F087": 5.5, "F106": 5.5, "F129": 5.5, "F146": 12.0,
                "F158": 5.5, "F184": 5.5, "F213": 5.5}
roman_crds_url = "https://roman-crds.stsci.edu/unchecked_get/references/roman/"

def roman_ab_zero_point(directory, filter_name):
    """
    The AB zero point of a filter, from the flux calibration that every Roman
    _cal image carries (meta.photometry). conversion_megajanskys turns DN/s into
    MJy/sr and pixel_area is the size of a pixel in sr, so a flux of 1 DN/s is
    conversion * 1e6 * pixel_area Jy, and AB = -2.5 log10(flux in Jy / 3631).
        zero point = -2.5 log10(conversion * 1e6 * pixel_area / 3631)
    The images of 00.DATA/<F>/ are on different detectors, each with its own
    calibration, and the fit gives one flux from all of them, so this returns
    the mean zero point of the images, the spread (rms) between them, and the
    uncertainty of the calibration itself (from conversion_megajanskys_uncertainty).

    Used in: roman_ab_calibration.
    """
    zero_points = []
    uncertainties = []
    for image in sorted((Path(directory) / "00.DATA" / filter_name).glob("*_cal.fits")):
        asdf_file = image.parent / "ASDFs" / image.name.replace(".fits", ".asdf")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            with asdf.open(asdf_file, lazy_load=True) as asdf_contents:
                photometry = asdf_contents["roman"]["meta"]["photometry"]
                conversion = photometry["conversion_megajanskys"]               # [MJy/sr per DN/s]
                conversion_error = photometry["conversion_megajanskys_uncertainty"]
                pixel_area = photometry["pixel_area"]                           # [sr]
        zero_points.append(-2.5 * np.log10(conversion * 1e6 * pixel_area / 3631))
        uncertainties.append(2.5 / np.log(10) * conversion_error / conversion)
    return np.mean(zero_points), np.std(zero_points), np.mean(uncertainties)


def psf_light_within(directory, filter_name, radius):
    """
    The light within radius master pixels of a star of flux 1 in the fits of this
    notebook. The fits (uvp2tri_roman and the joint fit) give the flux in units of
    the PSF 04.EXTRACT_PSF/<F>/psfout_simst2.fits, which is not normalized to 1.
    The PSF is 4 times finer than the pixels, so the sum of its values within
    radius is divided by 16. flux * psf_light_within is the light in DN/s.

    Used in: roman_ab_calibration.
    """
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        psf = fits.getdata(Path(directory) / "04.EXTRACT_PSF" / filter_name / "psfout_simst2.fits").astype(float)
    offsets = (np.arange(psf.shape[0]) - psf.shape[0] // 2) * 0.25     # distance of the grid points from the centre [pixels]
    distance = np.hypot(*np.meshgrid(offsets, offsets))
    return psf[distance < radius].sum() / 16


def roman_encircled_energy(directory, filter_name, radius_arcsec):
    """
    EE, the fraction of the light of a star within radius_arcsec, from the romancal
    aperture-correction reference file (roman_wfi_apcorr_*.asdf)
    that the images of 00.DATA/<F>/ name in meta.ref_file.apcorr. 
    
    A file is downloaded once from CRDS and
    cached by astropy.

    Used in: roman_ab_calibration.
    """
    # the names of the reference files of the images, like roman_wfi_apcorr_0026.asdf
    names = set()
    for image in sorted((Path(directory) / "00.DATA" / filter_name).glob("*_cal.fits")):
        asdf_file = image.parent / "ASDFs" / image.name.replace(".fits", ".asdf")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            with asdf.open(asdf_file, lazy_load=True) as contents:
                names.add(str(contents["roman"]["meta"]["ref_file"]["apcorr"]).replace("crds://", ""))
    # EE at radius_arcsec in each file (the files give EE at radii in arcsec)
    values = []
    for name in sorted(names):
        local_file = astropy_download_file(roman_crds_url + name, cache=True)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            with asdf.open(local_file) as contents:
                table = contents["roman"]["data"][filter_name]
                values.append(np.interp(radius_arcsec, np.array(table["ee_radii"]), np.array(table["ee_fractions"])))
    return float(np.mean(values))


def roman_ab_calibration(directory, filter_name, pixel_scale_mas):
    """
    equation 1 of Terry et al. (2026, arXiv:2612.19240),
        AB = m_inst + ZP_AB + EE term,
        
    for the fluxes of the fits of this notebook. pixel_scale_mas is the scale of
    the master pixels. Returns a dictionary with zp_AB, zp_AB_spread, zp_AB_err
    (roman_ab_zero_point), r_norm, psf_light (psf_light_within at r_norm), EE
    (roman_encircled_energy at r_norm) and offset, with AB = -2.5 log10(flux) + offset.

    m_inst = -2.5 log10(flux * psf_light) is the magnitude of the light within r_norm
        
    Used in: HST_separation_conversion, joint_posterior.
    """
    zero_point, zero_point_spread, zero_point_error = roman_ab_zero_point(directory, filter_name)
    r_norm = roman_r_norm[filter_name]
    psf_light = psf_light_within(directory, filter_name, r_norm)
    encircled_energy = roman_encircled_energy(directory, filter_name, r_norm * pixel_scale_mas / 1000)
    m_inst_offset = -2.5 * np.log10(psf_light)          # m_inst = -2.5 log10(flux) + m_inst_offset
    return {"zp_AB": zero_point, "zp_AB_spread": zero_point_spread, "zp_AB_err": zero_point_error,
            "r_norm": r_norm, "psf_light": psf_light, "EE": encircled_energy,
            "offset": m_inst_offset + zero_point + 2.5 * np.log10(encircled_energy)}


def roman_vega_ab(filter_name):
    """
    The AB magnitude of Vega in a WFI filter.
    m_Vega = m_AB - roman_vega_ab(filter).
    
    Made as on the "Synphot for Roman" page: the WFI throughput of stsynphot
    ("roman, wfi, <filter>") and the Vega spectrum of synphot. 
    
    Does not work for F146.

    Used in: HST_separation_conversion, vega_magnitudes.
    """
    if filter_name.upper() == "F146":
        raise ValueError("Vega magnitudes are made for F062, F087, F106, F129, F158, F184 and F213, not F146")
    import synphot
    import stsynphot
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        vega = synphot.SourceSpectrum.from_vega()
        band = stsynphot.band(f"roman, wfi, {filter_name.lower()}")
        return float(synphot.Observation(vega, band).effstim(u.ABmag).value)


#################################################################################
### Joint fit of several filters (06.FIT/joint_<n>star)##########################
### 03.fitting_psfs.ipynb########################################################
###############################################################################
# In the joint fit every star has one position (x, y), the same in every filter.
# The flux of every star in every filter is a free parameter.
# The joint fit uses the pixels put on the common grid in 03.LOC_TRANS.
# The common grid is the reference of the master filter.
# The value of a pixel in image e of filter F is
#     model = sky of image e
#           + flux of star 1 in F * PSF of image e at (du - x1, dv - y1)
#           + flux of star 2 in F * PSF of image e at (du - x2, dv - y2)
#           + flux of star 3 in F * PSF of image e at (du - x3, dv - y3) (optional)


def joint_fit_data(directory, filters, box=2.0):
    """
    Read the pixels of the target in every filter.

    For every filter it opens 03.LOC_TRANS/<F>/img2extract_roman_psflist_simst.uvp.gz
    It keeps the pixels of the target that
    are less than box pixels from the target in x and in y.
    
    The pixels are kept in a dictionary "data". Most entries are arrays with one
    value per pixel, so data["value"][i] and data["du"][i] belong to the same pixel i.

    From uvp2tri_roman.F (LFA_TEMPLATE_noData/scripts/06.FIT), lines 356-357.

    Used in: joint_fit, joint_fit_images.
    """
    columns = {"du": [], "dv": [], "value": [], "error": [], "image": [], "filter": [], "row": []}
    psfs = []
    for k, filter_name in enumerate(filters):
        uvp_file = Path(directory) / "03.LOC_TRANS" / filter_name / "img2extract_roman_psflist_simst.uvp.gz"
        # value, image number, du, dv, star number, error
        value, image, du, dv, star, error = np.loadtxt(uvp_file, usecols=(2, 3, 8, 9, 11, 13), unpack=True)
        n_images = int(image.max())
        keep = (star == 1) & (np.abs(du) < box) & (np.abs(dv) < box)    # pixels of the target inside the box
        columns["du"].append(du[keep])                                   # distance of pixel from target [master pixels]
        columns["dv"].append(dv[keep])
        columns["value"].append(value[keep])                             # pixel value [DN/s]
        # pixel error: sqrt(err^2 + (0.01 * value)^2), as uvp2tri_roman.F lines 356-357
        columns["error"].append(np.sqrt(error[keep] ** 2 + (0.01 * np.maximum(value[keep], 0.0)) ** 2))
        columns["image"].append(len(psfs) + image[keep].astype(int) - 1)  # images numbered over all filters, from 0
        columns["filter"].append(np.full(keep.sum(), k))                  # 0 = filters[0], 1 = filters[1], ...
        columns["row"].append(np.flatnonzero(keep))                       # line of the pixel in the .uvp.gz file
        psfs = psfs + joint_psfs(directory, filter_name, n_images)
        
        print(f"{filter_name}: {keep.sum()} pixels within {box} pixels of the target, {n_images} images")
    
    data = {name: np.concatenate(values) for name, values in columns.items()}
    data["use"] = np.ones(len(data["value"]), dtype=bool)    # True if the pixel is used in the fit
    data["psfs"] = np.array(psfs)                            # the PSF of every image, psfs[e] is image e
    data["filters"] = list(filters)
    data["box"] = box
    data["error_scale"] = np.ones(len(filters))              # set by joint_clean_filter
    return data


def joint_psfs(directory, filter_name, n_images):
    """
    The PSF of every image of one filter, made as uvp2tri_roman makes it.
    
    The PSF of 02.creating_psf (04.EXTRACT_PSF/<F>/psfout_simst2.fits) is the
    average PSF of the filter. PSF of image m is
    PSF_m = psfout_simst2.fits + s × (libPSF_m − libPSF_1).
    A PSF is an array of 101 x 101 values.

    Fom uvp2tri_roman.F (LFA_TEMPLATE_noData/scripts/06.FIT),
    subroutine psf_per_image, lines 1393-1434.

    Used in: joint_fit_data.
    """
    
    folder = Path(directory) / "04.EXTRACT_PSF" / filter_name
    psf = fits.getdata(folder / "psfout_simst2.fits").astype(float).T    # .T so that psf[i, j] is x = i, y = j, as in the Fortran
    if not (folder / "IN.library_psf").exists():
        return [psf] * n_images                                          # no library PSFs: every image uses psfout
    # the library PSFs, from the lines "image_number file_name" of IN.library_psf
    library = {}
    for line in (folder / "IN.library_psf").read_text().splitlines():
        words = line.split()
        if len(words) >= 2 and not line.startswith("#"):
            library[int(words[0])] = fits.getdata(folder / words[1]).astype(float).T
    offsets = (np.arange(101) - 50) * 0.25                              
    radius = np.hypot(*np.meshgrid(offsets, offsets, indexing="ij"))     # distance from the centre [pixels]
    s = psf[radius < 2.5].sum() / library[1][radius < 2.5].sum()        # scale of the library PSFs, within r < 2.5 pixels
    psfs = []
    for m in range(1, n_images + 1):
        difference = s * (library[m] - library[1])
        difference[radius > 12.0] = 0.0                                  # only within 12 pixels (_RPSFMAX_)
        psfs.append(psf + difference)
    return psfs


def psf_value(psfs, image, x, y):
    """
    The value of the PSF at x, y pixels from the centre of a star, for many
    pixels at once (image, x and y are arrays, one value per pixel).
    Within 4 pixels: an average of 4 small quadratic surfaces around the 4 nearest
    grid points. From 4 to 12 pixels: an average of the 4 nearest grid points.
    Beyond 12 pixels: 0.

    From uvp2tri_roman.F (LFA_TEMPLATE_noData/scripts/06.FIT),
    function rpsf_phot, lines 1437-1542, so the joint fit gives the same PSF
    values as the Fortran fits.

    Used in: joint_star_images.
    """
    psfs = np.asarray(psfs)
    inside = np.sqrt(x ** 2 + y ** 2) <= 12.0
    # the grid point just below and left of (x, y), and how far past it (x, y) is
    grid_x = np.where(inside, 51 + 4 * x, 51)          # the centre is grid point 51 in the Fortran counting
    grid_y = np.where(inside, 51 + 4 * y, 51)
    ix = np.clip(np.floor(grid_x).astype(int), 2, 99)
    iy = np.clip(np.floor(grid_y).astype(int), 2, 99)
    fx = np.where(inside, grid_x - ix, 0.0)
    fy = np.where(inside, grid_y - iy, 0.0)

    def p(a, b):
        # the PSF value a grid points to the right of and b grid points above (ix, iy)
        return psfs[image, ix - 1 + a, iy - 1 + b]

    def surface(a, b, dx, dy, e):
        # quadratic surface around grid point (ix + a, iy + b), evaluated dx, dy grid points away from it
        centre = p(a, b)
        slope_x = (p(a + 1, b) - p(a - 1, b)) / 2
        slope_y = (p(a, b + 1) - p(a, b - 1)) / 2
        curve_x = (p(a + 1, b) + p(a - 1, b) - 2 * centre) / 2
        curve_y = (p(a, b + 1) + p(a, b - 1) - 2 * centre) / 2
        return centre + slope_x * dx + slope_y * dy + curve_x * dx ** 2 + e * dx * dy + curve_y * dy ** 2

    # the cross terms of the 4 surfaces, as in rpsf_phot
    v1 = surface(0, 0, fx, fy, p(1, 1) - p(0, 0))
    v2 = surface(1, 0, fx - 1, fy, -(p(0, 1) - p(1, 0)))
    v3 = surface(0, 1, fx, fy - 1, -(p(1, 0) - p(0, 1)))
    v4 = surface(1, 1, fx - 1, fy - 1, p(0, 0) - p(1, 1))
    # weights of the 4 nearest grid points
    w1, w2, w3, w4 = (1 - fx) * (1 - fy), fx * (1 - fy), (1 - fx) * fy, fx * fy
    quadratic = w1 * v1 + w2 * v2 + w3 * v3 + w4 * v4
    linear = w1 * p(0, 0) + w2 * p(1, 0) + w3 * p(0, 1) + w4 * p(1, 1)
    result = np.where(np.sqrt(x ** 2 + y ** 2) > 4.0, linear, quadratic)
    result[~inside] = 0.0
    return result


def joint_star_images(data, positions):
    """
    The PSF of every star at every pixel.
    positions is a list [x1, y1, x2, y2, ...], the position of every star in
    master pixels from the target.

    Used in: joint_star_light, joint_best_fluxes.
    """
    images = []
    for s in range(len(positions) // 2):
        x_star, y_star = positions[2 * s], positions[2 * s + 1]
        images.append(psf_value(data["psfs"], data["image"], data["du"] - x_star, data["dv"] - y_star))
    return images


def joint_star_light(data, positions, fluxes):
    """
    The light of all stars at every pixel (DN/s), without the sky.
    fluxes[k][s] is the flux of star s in filter k. A pixel of filter k gets
    from star s the flux of star s in filter k times the PSF of star s at the pixel.

    Used in: joint_chi2, joint_fit_images.
    """
    fluxes = np.asarray(fluxes)
    light = np.zeros(len(data["value"]))
    for s, image in enumerate(joint_star_images(data, positions)):
        light = light + fluxes[data["filter"], s] * image     # flux of star s in the filter of every pixel
    return light


def joint_skies(data, star_light):
    """
    The sky of every image (DN/s).
    The sky with the smallest chi2 for given stars: the average of what the stars
    leave (value - star_light) over the used pixels of the image, weighted by
    1 / error^2.

    Copied from uvp2tri_roman.F (LFA_TEMPLATE_noData/scripts/06.FIT),
    the sky part of subroutine lsq_flux_sky, line 2924.

    Used in: joint_chi2, joint_fit_images.
    """
    errors = data["error"] * data["error_scale"][data["filter"]]
    skies = np.zeros(len(data["psfs"]))
    for e in range(len(data["psfs"])):
        pixels = (data["image"] == e) & data["use"]
        if pixels.any():
            weights = 1.0 / errors[pixels] ** 2
            skies[e] = np.sum(weights * (data["value"][pixels] - star_light[pixels])) / np.sum(weights)
    return skies


def joint_chi2(data, positions, fluxes):
    """
    How well the model fits the pixels.
    For every used pixel, (value - model)^2 / error^2, where the model is the
    light of the stars plus the sky of the image.
    The errors are multiplied by the error scale of the filter.
    Returns (chi2 of every filter as an array,
    the model of every pixel).

    Used in: joint_best_fit, joint_clean_filter, joint_fit, joint_compare.
    """
    star_light = joint_star_light(data, positions, fluxes)
    model = star_light + joint_skies(data, star_light)[data["image"]]
    errors = data["error"] * data["error_scale"][data["filter"]]
    chi2_of_pixel = np.where(data["use"], (data["value"] - model) ** 2 / errors ** 2, 0.0)
    chi2 = np.array([chi2_of_pixel[data["filter"] == k].sum() for k in range(len(data["filters"]))])
    return chi2, model


def joint_best_fluxes(data, positions):
    """
    The best fluxes of the stars when the positions are fixed.
    Returns fluxes, fluxes[k][s] = flux of star s in filter k.
    With fixed positions the model is linear in the fluxes and the skies, so they
    are found by weighted least squares, filter by filter. nnls keeps every number >= 0,
    so a sky (which may be < 0) is written as (positive part) - (another positive part).

    Copied from uvp2tri_roman.F (LFA_TEMPLATE_noData/scripts/06.FIT),
    subroutine lsq_flux_sky, line 2924, which does this for one filter.

    Used in: joint_best_fit, joint_compare.
    """
    star_images = joint_star_images(data, positions)
    fluxes = np.zeros((len(data["filters"]), len(star_images)))
    for k in range(len(data["filters"])):
        pixels = (data["filter"] == k) & data["use"]
        errors = data["error"][pixels] * data["error_scale"][k]
        # one column per unknown number (the flux of every star, the sky of every image)
        star_columns = [image[pixels] / errors for image in star_images]
        sky_columns = [(data["image"][pixels] == e) / errors for e in np.unique(data["image"][pixels])]
        matrix = np.array(star_columns + sky_columns + [-column for column in sky_columns]).T
        numbers, _ = nnls(matrix, data["value"][pixels] / errors, maxiter=5000)
        fluxes[k] = numbers[:len(star_images)]            # the first numbers are the fluxes
    return fluxes


def joint_separation_chi2(positions, separation_prior):
    """
    The chi2 of the prior on the separation of stars 1 and 2 (the lens and the
    source), ((separation - mean) / sigma)^2, with separation_prior = (mean,
    sigma) in master pixels. 0 if there is no prior or fewer than 2 stars.

    Used in: joint_best_fit, joint_clean_filter, joint_fit.
    """
    if separation_prior is None or len(positions) < 4:
        return 0.0
    separation = np.hypot(positions[0] - positions[2], positions[1] - positions[3])
    return ((separation - separation_prior[0]) / separation_prior[1]) ** 2


def joint_best_fit(data, n_stars, starts, separation_prior=None):
    """
    The star positions with the smallest chi2.
    For every try of positions the best fluxes are found (joint_best_fluxes) and
    the chi2 is computed. The Nelder-Mead method of scipy.optimize.minimize
    changes the positions step by step towards a smaller chi2, starting from
    every start in starts (each a list [x1, y1, x2, y2, ...]). The best result is kept.

    Every star must stay within box pixels of the target in x and y.
    Returns (positions, fluxes, chi2).

    Used in: joint_clean_filter, joint_fit.
    """
    def chi2_for_positions(positions):
        if np.any(np.abs(positions) > data["box"]):
            return 1e30                                   # a star outside the box is not allowed
        chi2, _ = joint_chi2(data, positions, joint_best_fluxes(data, positions))
        return chi2.sum() + joint_separation_chi2(positions, separation_prior)

    best = None
    for start in starts:
        result = minimize(chi2_for_positions, np.array(start[:2 * n_stars], dtype=float), method="Nelder-Mead",
                          options={"xatol": 1e-4, "fatol": 1e-4, "maxiter": 8000, "maxfev": 16000})
        if best is None or result.fun < best.fun:
            best = result
    return best.x, joint_best_fluxes(data, best.x), best.fun


def filter_data(data, k):
    """
    A copy of data with only the pixels of filter k, with its images numbered
    0, 1, 2, ... so that it can be fitted on its own.

    Used in: joint_clean_filter.
    """
    pixels = data["filter"] == k
    images_of_filter = np.unique(data["image"][pixels])
    one = {name: data[name][pixels] for name in ["du", "dv", "value", "error", "row"]}
    one["image"] = np.searchsorted(images_of_filter, data["image"][pixels])   # 0, 1, 2, ...
    one["filter"] = np.zeros(pixels.sum(), dtype=int)
    one["use"] = np.ones(pixels.sum(), dtype=bool)
    one["psfs"] = data["psfs"][images_of_filter]
    one["filters"] = [data["filters"][k]]
    one["box"] = data["box"]
    one["error_scale"] = np.ones(1)
    return one


def joint_clean_filter(data, k, n_stars, starts, chi2cut, separation_prior=None):
    """
    Find the bad pixels and the error scale of filter k, as the fit of filter k
    alone (uvp2tri_roman) finds them.
    1. Fit filter k alone (its own positions).
    2. While the worst pixel has a chi2 above chi2cut, mark it as not used.
    3. Fit filter k alone again without those pixels.
    4. The error scale makes chi2 / (degrees of freedom) = 1, so that the errors
       match how well the PSF really fits the data. It is never below 1.
    Changes data["use"] and data["error_scale"][k].

    Copied from uvp2tri_roman.F (LFA_TEMPLATE_noData/scripts/06.FIT), lines 601-642:
    steps 2 and 4 (remove the worst pixel while chi2 >= chi2cut;
    chi2norm = chi2min / idof). Differences: uvp2tri_roman removes one pixel per
    MCMC run and uses idof = pixels - 9 - images; here the pixels are removed at
    the best fit, dof = pixels - 3 per star - 1 per image, and the scale is never below 1.

    Used in: joint_fit.
    """
    one = filter_data(data, k)
    positions, fluxes, _ = joint_best_fit(one, n_stars, starts, separation_prior)      # 1
    while True:                                                                        # 2
        _, model = joint_chi2(one, positions, fluxes)
        chi2_of_pixel = np.where(one["use"], (one["value"] - model) ** 2 / one["error"] ** 2, 0.0)
        worst = np.argmax(chi2_of_pixel)
        if chi2_of_pixel[worst] < chi2cut:
            break
        one["use"][worst] = False
    positions, fluxes, chi2 = joint_best_fit(one, n_stars, [positions], separation_prior)   # 3
    chi2 = chi2 - joint_separation_chi2(positions, separation_prior)        # the chi2 of the pixels only
    degrees_of_freedom = one["use"].sum() - 3 * n_stars - len(one["psfs"])                  # 4
    data["error_scale"][k] = np.sqrt(max(chi2 / degrees_of_freedom, 1.0))
    data["use"][data["filter"] == k] = one["use"]


def joint_mcmc_state(data, n_stars, separation_prior):
    """
    The numbers joint_log_probability needs, computed once before the MCMC:
    the weight 1 / error^2 of every used pixel (0 for a pixel that is not used),
    and which image every pixel belongs to (onehot[i, e] = 1 if pixel i is in image e).

    Used in: joint_fit.
    """
    errors = data["error"] * data["error_scale"][data["filter"]]
    weights = np.where(data["use"], 1.0 / errors ** 2, 0.0)
    onehot = np.zeros((len(data["value"]), len(data["psfs"])))
    onehot[np.arange(len(data["value"])), data["image"]] = 1.0
    return {"data": data, "n_stars": n_stars, "n_filters": len(data["filters"]),
            "separation_prior": separation_prior, "weights": weights, "onehot": onehot,
            "weight_sum": weights @ onehot}


def joint_log_probability(values, state):
    """
    log probability = -chi2 / 2 of many walkers at once (values has one row per
    walker: x1, y1, ..., then the flux of every star in every filter).
    The same numbers as joint_chi2 and joint_separation_chi2 for one walker at a
    time, computed with numpy for all walkers together, which is much faster:
        star light   flux of star s in the filter of the pixel * PSF of star s at the pixel
        sky          the weighted mean of what the stars leave, for every image (joint_skies)
        chi2         the sum over the used pixels of (value - model)^2 / error^2
    A walker with a flux below 0, or a star more than box pixels from the target,
    gets -inf (not allowed).

    Used in: joint_fit.
    """
    data = state["data"]
    n_stars = state["n_stars"]
    values = np.atleast_2d(values)
    positions = values[:, :2 * n_stars]
    fluxes = values[:, 2 * n_stars:].reshape(len(values), state["n_filters"], n_stars)
    allowed = np.all(fluxes >= 0, axis=(1, 2)) & np.all(np.abs(positions) <= data["box"], axis=1)

    light = np.zeros((len(values), len(data["value"])))                 # one row per walker
    for s in range(n_stars):
        star_image = psf_value(data["psfs"], data["image"], data["du"] - positions[:, [2 * s]],
                               data["dv"] - positions[:, [2 * s + 1]])
        light = light + fluxes[:, data["filter"], s] * star_image
    left = data["value"] - light                                          # what the stars leave
    skies = np.divide((left * state["weights"]) @ state["onehot"], state["weight_sum"],
                      out=np.zeros((len(values), len(data["psfs"]))), where=state["weight_sum"] > 0)
    chi2 = np.sum(state["weights"] * (left - skies[:, data["image"]]) ** 2, axis=1)

    if state["separation_prior"] is not None and n_stars >= 2:
        separation = np.hypot(positions[:, 0] - positions[:, 2], positions[:, 1] - positions[:, 3])
        chi2 = chi2 + ((separation - state["separation_prior"][0]) / state["separation_prior"][1]) ** 2
    return np.where(allowed, -0.5 * chi2, -np.inf)


def set_joint_worker_state(state):
    """
    Keep the state of the joint fit in a worker process, once, when the process starts.
    It is kept on the process itself (not in a global of this module), so that it is
    found however the process was started (fork on Linux, spawn on macOS) and also
    after %autoreload has loaded this module again.

    Used in: joint_fit (when n_processes > 1).
    """
    current_process().joint_state = state


def joint_log_probability_in_worker(values):
    """
    joint_log_probability for a part of the walkers, in a worker process.

    Used in: joint_fit (when n_processes > 1).
    """
    return joint_log_probability(values, current_process().joint_state)


def joint_fit(directory, filters, n_stars, starts, box=2.0, chi2cut=45.0,
              n_walkers=64, n_steps=6000, burn=2000, separation_prior=None, n_processes=4):
    """
    The joint fit of all filters with n_stars stars.
    1. Read the pixels within box pixels of the target (joint_fit_data).
    2. For every filter alone, find the bad pixels and the error scale
       (joint_clean_filter).
    3. Find the best shared positions (joint_best_fit), from every start.
    4. MCMC. emcee moves n_walkers walkers through the values (positions and
       fluxes) for n_steps steps. A walker goes more often where the model fits
       better, with probability exp(-chi2 / 2), so the steps after the first
       burn steps show how well every value is known (the posterior).
       At every step the skies are found again (joint_skies). Fluxes below 0
       are not allowed, and every star must be within box pixels of the target
       in x and y.
       separation_prior = (mean, sigma) in master pixels adds a Gaussian prior on
       the separation of stars 1 and 2 (the lens and the source), the constraint
       on their separation from the light curve. Their fluxes stay free.
       The walkers are computed all at once (joint_log_probability, emcee's
       vectorize=True), and split over n_processes processes (4, the fastest in a test on
       MB23169; 1 = no extra processes).
    5. Write 06.FIT/joint_<n>star/chain.txt (one line per MCMC step after the
       burn-in, the positions, the flux of every star in every filter and the
       chi2) and best_fit.txt (the best values of step 3).
    Returns a dictionary with the data, the best values, the chain and the folder.

    Used in: 03.fitting_psfs.ipynb, Step 10.
    """
    data = joint_fit_data(directory, filters, box)                                    # 1
    for k in range(len(filters)):                                                     # 2
        joint_clean_filter(data, k, n_stars, starts, chi2cut, separation_prior)
    positions, fluxes, _ = joint_best_fit(data, n_stars, starts, separation_prior)    # 3
    chi2_of_filter, _ = joint_chi2(data, positions, fluxes)
    chi2 = chi2_of_filter.sum()          # the chi2 of the pixels (without the prior)
    print(f"joint best fit, {n_stars} star(s): positions {np.round(positions, 3)}, chi2 {chi2:.2f} "
          f"(per filter {np.round(chi2_of_filter, 2)}) from {data['use'].sum()} pixels")

    # 4. the MCMC. Every walker holds one list of values [x1, y1, ..., flux of every star in every filter]
    n_positions = 2 * n_stars
    state = joint_mcmc_state(data, n_stars, separation_prior)
    best_values = np.concatenate([positions, fluxes.flatten()])
    spread = np.concatenate([np.full(n_positions, 0.01), 0.01 * np.maximum(fluxes.flatten(), 1.0)])
    walkers = best_values + spread * np.random.default_rng().standard_normal((n_walkers, len(best_values)))
    walkers[:, n_positions:] = np.abs(walkers[:, n_positions:])
    # a walker that starts at a place that is not allowed is moved halfway to the best values, until it is allowed
    not_allowed = ~np.isfinite(joint_log_probability(walkers, state))
    while np.any(not_allowed):
        walkers[not_allowed] = best_values + 0.5 * (walkers[not_allowed] - best_values)
        not_allowed = ~np.isfinite(joint_log_probability(walkers, state))

    if n_processes > 1:
        with Pool(n_processes, initializer=set_joint_worker_state, initargs=(state,)) as pool:
            def log_probability(values):
                parts = pool.map(joint_log_probability_in_worker, np.array_split(values, n_processes))
                return np.concatenate(parts)
            sampler = emcee.EnsembleSampler(n_walkers, len(best_values), log_probability, vectorize=True)
            sampler.run_mcmc(walkers, n_steps, progress=False)
    else:
        sampler = emcee.EnsembleSampler(n_walkers, len(best_values), joint_log_probability,
                                        kwargs={"state": state}, vectorize=True)
        sampler.run_mcmc(walkers, n_steps, progress=False)

    # 5. write the results
    names = [f"{axis}{s}" for s in range(1, n_stars + 1) for axis in ("x", "y")]
    names = names + [f"flux{s}_{f}" for f in filters for s in range(1, n_stars + 1)]
    chain = pd.DataFrame(sampler.get_chain(discard=burn, flat=True), columns=names)
    chain["chi2"] = -2 * sampler.get_log_prob(discard=burn, flat=True)
    folder = Path(directory) / "06.FIT" / f"joint_{n_stars}star"
    folder.mkdir(parents=True, exist_ok=True)
    chain.to_csv(folder / "chain.txt", sep=" ", index=False, float_format="%.6f")
    with open(folder / "best_fit.txt", "w") as file:
        file.write(f"# joint fit of {', '.join(filters)} with {n_stars} star(s), box {box}, chi2cut {chi2cut}\n")
        file.write(f"# chi2 {chi2:.3f}, pixels {data['use'].sum()}, error scales "
                   f"{' '.join(f'{v:.4f}' for v in data['error_scale'])}\n")
        for name, value in zip(names, best_values):
            file.write(f"{name} {value:.6f}\n")
    acceptance = np.mean(sampler.acceptance_fraction)
    print(f"MCMC: {n_walkers} walkers x {n_steps} steps, acceptance {acceptance:.3f}, written to {folder}")
    return {"directory": directory, "data": data, "positions": positions, "fluxes": fluxes, "chi2": chi2,
            "chain": chain, "acceptance": acceptance, "folder": folder}


###############################################################################
### Joint fit results: how many stars, posterior, Vega magnitudes, plots#######
###############################################################################

def joint_compare(results):
    """
    Compare the chi2 of joint fits with different
    numbers of stars.
    All fits are measured on the same pixels (those used by every fit) and with the
    error scales of the fit with the most stars, because each fit scales its own errors.

    Used in: 03.fitting_psfs.ipynb, Step 10.
    """
    def used_pixels(data):
        # a pixel is known by its filter, its image and its line in the .uvp.gz file
        return {key for key, use in zip(zip(data["filter"], data["image"], data["row"]), data["use"]) if use}

    common = set.intersection(*[used_pixels(result["data"]) for result in results])
    largest = max(results, key=lambda result: len(result["positions"]))      # the fit with the most stars
    data = dict(largest["data"])
    data["use"] = np.array([key in common for key in zip(data["filter"], data["image"], data["row"])])

    rows = []
    for result in results:
        n_stars = len(result["positions"]) // 2
        chi2, _ = joint_chi2(data, result["positions"], joint_best_fluxes(data, result["positions"]))
        row = {"stars": n_stars, "box": result["data"]["box"], "chi2": chi2.sum()}
        for k, filter_name in enumerate(data["filters"]):
            row["chi2 " + filter_name] = chi2[k]
        row["fitted numbers"] = 2 * n_stars + n_stars * len(data["filters"]) + len(data["psfs"])
        row["pixels"] = data["use"].sum()
        rows.append(row)
    return pd.DataFrame(rows)


def posterior_summary(table):
    """
    The median and the 16% and 84% values (the middle 68%) of every column.

    Used in: joint_posterior, vega_magnitudes.
    """
    return pd.DataFrame({"quantity": table.columns, "median": table.median().values,
                         "16%": table.quantile(0.16).values, "84%": table.quantile(0.84).values})


def joint_posterior(result, master_filter, star_a=1, star_b=2):
    """
    The separation and the magnitudes at every MCMC step, what the light curve
    modeling needs.
    Writes 06.FIT/joint_<n>star/posterior_star<a>_star<b>.txt and returns the
    median and the 16% and 84% values of every quantity.

    Used in: 03.fitting_psfs.ipynb, Step 11.
    """
    directory = result["directory"]
    chain = result["chain"]
    angle = np.radians(stack_angle(directory, master_filter))
    scale = stack_pixel_scale(directory, master_filter)        # [mas per master pixel]

    # star_b minus star_a in master pixels, turned by the angle of the stack to East and North [mas]
    dx = chain[f"x{star_b}"] - chain[f"x{star_a}"]
    dy = chain[f"y{star_b}"] - chain[f"y{star_a}"]
    posterior = pd.DataFrame()
    posterior["east_mas"] = (dx * np.cos(angle) - dy * np.sin(angle)) * scale
    posterior["north_mas"] = -(dx * np.sin(angle) + dy * np.cos(angle)) * scale
    posterior["separation_mas"] = np.hypot(posterior["east_mas"], posterior["north_mas"])
    # AB magnitude of every star in every filter (roman_ab_calibration)
    for filter_name in result["data"]["filters"]:
        offset = roman_ab_calibration(directory, filter_name, scale)["offset"]
        for s in range(1, len(result["positions"]) // 2 + 1):
            flux = np.maximum(chain[f"flux{s}_{filter_name}"], 1e-6)
            posterior[f"mag{s}_AB_{filter_name}"] = -2.5 * np.log10(flux) + offset
    posterior.to_csv(Path(result["folder"]) / f"posterior_star{star_a}_star{star_b}.txt",
                     sep=" ", index=False, float_format="%.6f")
    return posterior_summary(posterior)


def vega_magnitudes(result, star_a=1, star_b=2):
    """
    Add the Vega magnitudes to 06.FIT/joint_<n>star/posterior_star<a>_star<b>.txt
    (made by joint_posterior).
    Every column mag<s>_AB_<F> gets a column mag<s>_Vega_<F> = mag<s>_AB_<F> - roman_vega_ab(F).

    Used in: 03.fitting_psfs.ipynb, Step 13.
    """
    posterior_file = Path(result["folder"]) / f"posterior_star{star_a}_star{star_b}.txt"
    posterior = pd.read_csv(posterior_file, sep=" ")
    posterior = posterior[[name for name in posterior.columns if "_Vega_" not in name]]   # drop the Vega columns of an earlier run
    vega_ab = {f: roman_vega_ab(f) for f in result["data"]["filters"]}
    vega_names = []
    for name in [name for name in posterior.columns if "_AB_" in name]:
        filter_name = name.split("_AB_")[1]
        vega_name = name.replace("_AB_", "_Vega_")
        posterior[vega_name] = posterior[name] - vega_ab[filter_name]
        vega_names.append(vega_name)
    posterior.to_csv(posterior_file, sep=" ", index=False, float_format="%.6f")
    print("AB magnitude of Vega: " + ", ".join(f"{f} {v:.3f}" for f, v in vega_ab.items()))
    return posterior_summary(posterior[vega_names])


def plot_joint_corners(result, file_name="chain.txt", style="default"):
    """
    Corner plot of a joint fit, made by scripts/06.FIT/plot_corners.py, the same
    script as the corner plots of the single-filter fits.
    file_name is a file in the folder of the fit,
        chain.txt                     the fitted values (positions and fluxes)
        posterior_star<a>_star<b>.txt the separation and magnitudes (joint_posterior)
    The chain is already without the burn-in.
    style is "default" (corner) or "nonbinary" (dark gray, purple, yellow, white).
    For chain.txt the best fit of joint_fit is drawn as green lines.

    Used in: 03.fitting_psfs.ipynb, Step 12.
    """
    folder = Path(result["folder"]).resolve()
    if not (folder / file_name).exists():
        print(f"{folder.name}: no {file_name}")
        return None
    corners_script = Path(result["directory"]).resolve() / "scripts" / "06.FIT" / "plot_corners.py"
    command = f"'{sys.executable}' '{corners_script}' {file_name} --style {style}"
    if file_name == "chain.txt":
        n_stars = len(result["positions"]) // 2
        best = {}
        for s in range(n_stars):
            best[f"x{s + 1}"] = result["positions"][2 * s]
            best[f"y{s + 1}"] = result["positions"][2 * s + 1]
        for k, filter_name in enumerate(result["data"]["filters"]):
            for s in range(n_stars):
                best[f"flux{s + 1}_{filter_name}"] = result["fluxes"][k][s]
        command += " --best " + " ".join(f"{name}={value}" for name, value in best.items())
    run_script(folder, command, "plot_corners.log")
    png = folder / (Path(file_name).stem + "_corner.png")
    return png if png.exists() else None


def joint_fit_images(result, k, zoom=4.0, step=0.01):
    """
    The pixels of filter k as two images, for plot_joint_fit.
    The pixels within zoom + 0.5 master pixels of the target are read again (so
    the images show more than the fitted box). From every pixel the fitted sky
    of its image is taken away (data minus sky) and then the fitted stars too
    (residual).
    Every pixel covers the 1 x 1 master-pixel square around (du, dv) on a fine
    grid of step pixels; where the pixels of several images overlap, their values
    are averaged. Returns (extent, data minus sky, residual, fitted), where fitted
    is True on the grid cells of pixels that were used in the fit.

    Used in: plot_joint_fit.
    """
    data = result["data"]
    skies = joint_skies(data, joint_star_light(data, result["positions"], result["fluxes"]))   # fitted sky of every image
    with contextlib.redirect_stdout(io.StringIO()):                                           # read quietly
        shown = joint_fit_data(result["directory"], data["filters"], box=zoom + 0.5)
    star_light = joint_star_light(shown, result["positions"], result["fluxes"])
    used_rows = set(data["row"][(data["filter"] == k) & data["use"]])     # pixels of filter k used in the fit

    edges = np.arange(-zoom - 0.5, zoom + 0.5 + step / 2, step)
    n = len(edges) - 1
    cells = int(round(1 / step))                                          # grid cells per pixel
    sum_data, sum_residual, count = np.zeros((n, n)), np.zeros((n, n)), np.zeros((n, n))
    fitted = np.zeros((n, n), dtype=bool)
    for i in np.flatnonzero(shown["filter"] == k):
        data_minus_sky = shown["value"][i] - skies[shown["image"][i]]
        column = int(round((shown["du"][i] - 0.5 - edges[0]) / step))     # first grid cell of this pixel
        row = int(round((shown["dv"][i] - 0.5 - edges[0]) / step))
        square = (slice(max(row, 0), min(row + cells, n)), slice(max(column, 0), min(column + cells, n)))
        sum_data[square] += data_minus_sky
        sum_residual[square] += data_minus_sky - star_light[i]
        count[square] += 1
        if shown["row"][i] in used_rows:
            fitted[square] = True
    count[count == 0] = np.nan
    return (edges[0], edges[-1], edges[0], edges[-1]), sum_data / count, sum_residual / count, fitted


# the dark non-binary colour map of the joint-fit images (cmap="nonbinary" in plot_joint_fit)
nonbinary_image_cmap = LinearSegmentedColormap.from_list(
    "nonbinary_dark", ["#141414", "#3d1f5c", "#9c59d1", "#e9ce18", "#ffffff"])


def plot_joint_fit(result, zoom=4.0, n_chain=100, cmap="magma"):
    """
    Plot a joint fit as the single-filter fits are plotted in
    03.fitting_psfs.ipynb.
    One figure per filter. Left: data minus the fitted sky, with the last n_chain
    MCMC steps of every star. Right: the residual. One colour scale [DN/s].

    cmap is any matplotlib colour map (default "magma"); "nonbinary" is the dark
    non-binary map (nonbinary_image_cmap), with the stars in cyan, red and hot pink.

    Used in: 03.fitting_psfs.ipynb.
    """
    colors = ["cyan", "lime", "hotpink"]                 # the colours of stars 1, 2, 3
    if cmap == "nonbinary":
        cmap = nonbinary_image_cmap
        colors = ["cyan", "red", "hotpink"]              # lime is hard to see on the yellow
    filters = result["data"]["filters"]
    n_stars = len(result["positions"]) // 2
    chain = result["chain"].tail(n_chain)
    for k in range(len(filters)):
        extent, data_minus_sky, residual, fitted = joint_fit_images(result, k, zoom)
        vmax = PercentileInterval(90).get_limits(data_minus_sky[np.isfinite(data_minus_sky)])[1]
        vmin = np.nanmin(residual[fitted])
        fig, ax = plt.subplots(1, 2, figsize=(15, 8.5), constrained_layout=True)
        fig.suptitle(f"Joint {n_stars}-star fit of {', '.join(filters)}, shown in {filters[k]}")
        ax[0].imshow(data_minus_sky, origin="lower", extent=extent, cmap=cmap, vmin=vmin, vmax=vmax)
        for s in range(n_stars):
            ax[0].scatter(chain[f"x{s + 1}"], chain[f"y{s + 1}"], s=12, color=colors[s], label=f"Star {s + 1}")
        ax[0].legend(loc="lower right", markerscale=3)
        ax[0].set_title(f"{filters[k]} data minus sky")
        ax[0].set_xlabel("X (scaled pixels)")
        ax[0].set_ylabel("Y (scaled pixels)")
        shown = ax[1].imshow(residual, origin="lower", extent=extent, cmap=cmap, vmin=vmin, vmax=vmax)
        fig.colorbar(shown, ax=ax[1], extend="both").set_label("DN/s above the fitted sky")
        ax[1].set_title(f"{filters[k]} residual")
        ax[1].set_xticklabels([])
        ax[1].set_yticklabels([])
        for axis in ax:
            axis.set_xlim(-zoom, zoom)
            axis.set_ylim(-zoom, zoom)
        plt.show()
