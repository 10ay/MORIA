"""
MORIA for Roman
"""
import os
import shutil
import subprocess
import sys
import urllib.request
import warnings
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import asdf
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS

from moria import roman_gdc


# Data-quality (DQ) flags
# Every pixel has a DQ value. It is the sum of the flags of that pixel,
# e.g. DQ = 6 means saturated (2) + jump (4)

saturated = 2    # This is similar to FALLBACK_DW from make_dumo_fits.py
jump = 4         # a sudden jump in the pixel


def has_dq_flag(dq, flag):
    """
    True for every pixel whose DQ value contains this flag.

    has_dq_flag(6, 2) is True, because 6 = 2 + 4.
    has_dq_flag(5, 2) is False, because 5 = 1 + 4.
    """
    return np.bitwise_and(dq, flag) != 0


# Data preparation: everything before STEP 1

# where Jay Anderson keeps the library PSFs and distortion (GDC) files
LIBRARY_URL = "https://www.stsci.edu/~jayander/RST1PASS/LIB"

# rst1pass, compiled by the Makefile (pip install -e .) in src/moria/fortran_compile/
RST1PASS = Path(__file__).parent / "fortran_compile" / "rst1pass.e"


def data_prep_early(directory, download_folder, library_folder):
    """
    Get everything ready before STEP 1:

    1. copy the downloaded ASDF files into   00.DATA/<F>/ASDFs/
    2. copy the 01.XYM scripts into          01.XYM/<F>/
    3. copy rst1pass into                    01.XYM/
    4. download the library PSF of every filter + detector, and the
       distortion file (GDC) of every detector, into library_folder

    directory       : the analysis folder, e.g. MOA-2011-BLG-293_LFA
    download_folder : where -1.preprocessing.ipynb downloaded the data
                      (one <F>/ASDFs/ folder per filter)
    library_folder  : where the PSF and GDC files are kept, e.g. MORIA/roman_lib
                      (shared by all targets)

    Files that are already there are not copied or downloaded again.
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
    Returns the list of filters, e.g. ['F062', 'F106', ..., 'F213'].
    """
    filters = []

    for source_folder in sorted(download_folder.glob("F*/ASDFs")):
        filter_name = source_folder.parent.name           # e.g. 'F213'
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

        print(f"00.DATA/{filter_name}: {len(asdf_files)} ASDF files, {n_copied} newly copied")

    if len(filters) == 0:
        print("No <F>/ASDFs folders in", download_folder)

    return filters


def copy_xym_scripts(directory, filters):
    """
    Copy the scripts of xym_source_files/ (run_all.src, xym2mat, xym2bar, ...)
    into 01.XYM/<F>/ for every filter.
    A script that is already in 01.XYM/<F>/ is kept as it is.
    """
    script_folder = directory / "xym_source_files"

    for filter_name in filters:
        destination_folder = directory / "01.XYM" / filter_name
        destination_folder.mkdir(parents=True, exist_ok=True)

        n_copied = 0
        for script in sorted(script_folder.iterdir()):
            new_file = destination_folder / script.name
            if script.is_file() and not new_file.exists():
                shutil.copy2(script, new_file)
                n_copied = n_copied + 1

        print(f"01.XYM/{filter_name}: {n_copied} scripts newly copied")


def copy_rst1pass(xym_folder):
    """
    Copy rst1pass.e into 01.XYM/ (rst1pass finds the stars in every image).
    """
    if not RST1PASS.exists():
        raise FileNotFoundError(
            f"{RST1PASS} does not exist: compile it with `pip install -e .` "
            "in MORIA (or `make -f Makefile.txt rst1pass.e` in fortran_compile)")

    shutil.copy2(RST1PASS, xym_folder / "rst1pass.e")
    print("01.XYM: rst1pass.e copied")


def download_library_files(data_folder, library_folder):
    """
    Download the library PSF of every filter + detector that has data, and the
    distortion file (GDC) of every detector, into library_folder:

        library_folder/STDPSFs/<F>/STDPSF_RST_<F>_<DET>_5x5_101x101.fits   (~1 MB each)
        library_folder/STDGDCs/STDGDC_ROMAN_<DET>_v2.fits                  (~290 MB each)

    The detector of each image is read from its file name, e.g.
    r0105403009001001001_0001_wfi10_f213_cal.asdf  ->  WFI10
    """
    detectors = []

    print("Library PSFs:")
    for asdf_file in sorted(data_folder.glob("F*/ASDFs/*_cal.asdf")):
        filter_name = asdf_file.parent.parent.name                  # e.g. 'F213'
        detector = asdf_file.name.split("_")[2].upper()             # 'wfi10' -> 'WFI10'

        psf_name = f"STDPSF_RST_{filter_name}_{detector}_5x5_101x101.fits"
        psf_url = f"{LIBRARY_URL}/STDPSFs/{filter_name}/{psf_name}"
        download_file(psf_url, library_folder / "STDPSFs" / filter_name / psf_name)

        if detector not in detectors:
            detectors.append(detector)

    print("Library distortion files (GDCs):")
    for detector in detectors:
        gdc_name = f"STDGDC_ROMAN_{detector}_v2.fits"
        gdc_url = f"{LIBRARY_URL}/STDGDCs/V2/{gdc_name}"
        download_file(gdc_url, library_folder / "STDGDCs" / gdc_name)


def download_file(url, file):
    """
    Download url into file, unless the file is already there.
    """
    if file.exists():
        print("  already there:", file.name)
        return

    file.parent.mkdir(parents=True, exist_ok=True)
    print("  downloading:", file.name)

    # Download into a temporary name first, so that a stopped download
    # never leaves a broken file with the right name behind.
    temporary_file = file.with_name(file.name + ".part")
    urllib.request.urlretrieve(url, temporary_file)
    temporary_file.rename(file)


# _cal.asdf -> _cal.fits

def run_roman_conversion(directory, use_dumo=True):
    """
    This turns every Roman _cal.asdf into a _cal.fits that MORIA can read.
    It writes _cal.fits with 3 parts:
    1. SCI: the image in DN/s. Its header has FILTER, DETECTOR, EXPTIME,
       DATE-OBS and the WCS. SCI is the first ("primary") part, because
       rst1pass only reads the first part of a FITS file.
    2. DQ: the data quality flag.
    3. ERR: 1 sigma errors of the pixel.

    use_dumo=True  (default): SCI = data + dumo,
    but SCI = data in pixels that are saturated or have a jump,
    or where dumo is not a number.
    
    use_dumo=False: SCI = data everywhere.
    
    Running it again simply overwrites the _cal.fits files.
    """
    data_folder = Path(directory) / "00.DATA"
    # one ASDFs folder per filter, e.g. 00.DATA/F213/ASDFs
    asdf_folders = sorted(data_folder.glob("F*/ASDFs"))

    if len(asdf_folders) == 0:
        print("No 00.DATA/<F>/ASDFs folders in", data_folder)
        return
    else: 
        for asdf_folder in asdf_folders:
            filter_folder = asdf_folder.parent          # e.g. 00.DATA/F213
            asdf_files = sorted(asdf_folder.glob("*_cal.asdf"))
            print(filter_folder.name, ":", len(asdf_files), "_cal.asdf files")
    
            for asdf_file in asdf_files:
                # NAME_cal.asdf in ASDFs/  ->  NAME_cal.fits in the filter folder
                fits_name = asdf_file.name.replace(".asdf", ".fits")
                fits_file = filter_folder / fits_name
                convert_one_roman_image(asdf_file, fits_file, use_dumo)


def convert_one_roman_image(asdf_file, fits_file, use_dumo=True):
    """
    Write one _cal.fits from one _cal.asdf 
    """
    # 1. Read everything we need from the ASDF file.
    #    Reading it prints warnings about ASDF versions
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
            # the WCS (pixel -> RA, Dec) in FITS format
            wcs_header = make_fits_wcs_header(roman["meta"]["wcs"], data.shape)

    # 2. Make the SCI image.
    if use_dumo:
        # In some pixels data + dumo cannot be trusted:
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

    # 3. The header of the SCI image: which exposure this is, the WCS,
    #    and two labels saying what SCI is.
    #    header["KEY"] = (value, comment) is written in the file as
    #    KEY = value / comment
    sci_image_header = fits.Header()
    sci_image_header["EXTNAME"] = ("SCI", "the name of this part")
    sci_image_header["FILTER"] = (filter_name, "Roman WFI filter")
    sci_image_header["DETECTOR"] = (detector, "Roman WFI detector")
    sci_image_header["EXPTIME"] = (exposure_time, "exposure time (s)")
    sci_image_header["DATE-OBS"] = (start_time, "exposure start (UTC)")
    sci_image_header.update(wcs_header)          # add all the WCS keywords
    sci_image_header["SCIARRAY"] = (what_sci_is, "what SCI is")
    sci_image_header["NDUMOFIX"] = (n_plain_data_pixels, "pixels where SCI = data")

    # 4. Write the FITS file: SCI first (as the "primary" part), then DQ and ERR.
    #    rst1pass only reads the first part of a FITS file, so SCI has to be first.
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
    The WCS of a Roman image as a FITS header.

    Roman stores its WCS (pixel -> RA, Dec) as a model that FITS cannot hold.
    to_fits_sip() fits that model with the standard FITS "TAN-SIP" WCS,
    to 0.01 pixel or better over the whole detector.
    This code is from asdf_wcr_hdr.py in xym_source_files that Sean shared,
    """
    n_rows, n_columns = image_shape

    # the whole detector: pixel centres run from 0 to n - 1
    x_range = (-0.5, n_columns - 0.5)
    y_range = (-0.5, n_rows - 0.5)
    header = roman_wcs.to_fits_sip(bounding_box=(x_range, y_range),
                                   max_pix_error=0.01,
                                   max_inv_pix_error=0.01)

    # to_fits_sip() also writes keywords about the image size (NAXIS, ...).
    # astropy writes those itself when it saves the file, so remove them here.
    image_size_keywords = ["SIMPLE", "XTENSION", "BITPIX", "NAXIS", "NAXIS1",
                           "NAXIS2", "EXTEND", "PCOUNT", "GCOUNT"]
    for keyword in image_size_keywords:
        if keyword in header:
            del header[keyword]

    return header


# Small helpers used by the steps below

def detector_of(file):
    """
    The detector of an image, read from its file name, e.g.
    r0105403009001001001_0001_wfi10_f213_cal.fits  ->  'WFI10'
    """
    return Path(file).name.split("_")[2].upper()


def psf_file(library_folder, filter_name, detector):
    """The library PSF of one filter and detector (see download_library_files)."""
    psf_name = f"STDPSF_RST_{filter_name}_{detector}_5x5_101x101.fits"
    return Path(library_folder).resolve() / "STDPSFs" / filter_name / psf_name


def gdc_file(library_folder, detector):
    """The library distortion file (GDC) of one detector."""
    gdc_name = f"STDGDC_ROMAN_{detector}_v2.fits"
    return Path(library_folder).resolve() / "STDGDCs" / gdc_name


def filters_with_images(directory):
    """The filters with _cal.fits images in 00.DATA, e.g. ['F062', ..., 'F213']."""
    filters = []
    for filter_folder in sorted((Path(directory) / "00.DATA").glob("F*")):
        if len(list(filter_folder.glob("*_cal.fits"))) > 0:
            filters.append(filter_folder.name)
    return filters


def choose_master_filter(directory, preferred="F213"):
    """
    The master filter: the filter with the most images.
    If several filters have the most images, the preferred one is chosen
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

    print("images per filter:", n_images)
    print("master filter:", master_filter)
    return master_filter


# STEP 2: 00.commands step 3, target_info.py

npix = 4088 # a Roman detector is 4088 x 4088 pixels
edge = 350 # pixels. 03.LOC_TRANS cuts out +-350 pixels around the target


def find_target(directory, ra, dec, master_filter, library_folder):
    """
    STEP 2 (00.commands step 3)
    For every 00.DATA/<F>/*_cal.fits it finds, from the WCS of the SCI header get the x, y the pixel position of the target (1-indexed, as in the rst1pass star lists), edge  (the distance to the nearest edge of the chip in pixels)
    Returns a table with one row per image.
    """
    rows = []

    for filter_name in filters_with_images(directory):
        for image in sorted((Path(directory) / "00.DATA" / filter_name).glob("*_cal.fits")):
            x, y = target_pixel_position(image, ra, dec)
            edge = min(x - 1, y - 1, npix - x, npix - y)
            with fits.open(image) as fits_contents:
                what_sci_is = fits_contents["SCI"].header.get("SCIARRAY", "data")

            rows.append({"filter": filter_name, "image": image.name,
                         "detector": detector_of(image),
                         "x": round(x, 2), "y": round(y, 2), "edge": round(edge, 1),
                         "SCI": what_sci_is})

    table = pd.DataFrame(rows)

    # warnings
    for index, row in table.iterrows():
        if row["edge"] < 0:
            print(f"NOT ON THE IMAGE: {row['image']} (move it out of 00.DATA/{row['filter']}/)")
        elif row["edge"] < edge:
            print(f"near the edge ({row['edge']:.0f} pixels): {row['image']}")

    # the expected position in the master frame
    master_rows = table[table["filter"] == master_filter]
    first_master = master_rows.iloc[0]
    gdc = roman_gdc.load(str(gdc_file(library_folder, first_master["detector"])))
    x_master, y_master = gdc.forward(first_master["x"], first_master["y"])
    print(f"expected position of the target in the master frame "
          f"(02.commands): x {float(x_master):.1f}, y {float(y_master):.1f}")
    print(f"  (the distortion-corrected frame of {first_master['image']})")

    return table


def target_pixel_position(image, ra, dec):
    """
    The pixel position x, y (1-indexed) of RA, Dec on one image, from the
    WCS in the header of its SCI part.
    """
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")              # harmless WCS warnings
        with fits.open(image) as fits_contents:
            wcs = WCS(fits_contents["SCI"].header)

    # The WCS has a linear part and distortion terms (SIP). Far off the chip
    # the distortion terms are meaningless, so we first use only the linear
    # part, and add the distortion terms only when the target is near the chip.
    x, y = wcs.wcs_world2pix(ra, dec, 1)
    if -500 < x < npix + 500 and -500 < y < npix + 500:
        x, y = wcs.all_world2pix(ra, dec, 1)

    return float(x), float(y)


# STEP 2b: choose one detector

# 03.LOC_TRANS cuts out +-350 pixels around the target
EDGE_LIMIT = 350


def detectors_in_every_filter(target_table):
    """
    The detectors that have an image with the target on it in every filter,
    e.g. ['WFI02', 'WFI11'].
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
    keep only the images of one detector (e.g. "WFI02"), so that every
    later step uses one PSF and one distortion file (GDC) per filter, as the
    LFA template expects.
    """
    choices = detectors_in_every_filter(target_table)

    # 1. no detector chosen (or one that is not in every filter): show the choices and stop
    if detector not in choices:
        print("Detectors with an image of the target in every filter, and the" + f"distance of the target to the edge of the chip (03.LOC_TRANS needs {EDGE_LIMIT} pixels):")
        for choice in choices:
            rows = target_table[target_table["detector"] == choice]
            distances = ", ".join(f"{row['filter']} {row['edge']:.0f}" for index, row in rows.iterrows())
            print(f"  {choice}:  {distances}")
        if detector == "" or detector is None:
            raise ValueError('Choose a detector and run this cell again.')
        raise ValueError(f'{detector} does not have an image in every filter')

    # 2. move the files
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
                  f"{n_moved} of other detectors moved away/")


def move_file(file, destination_folder):
    """Move a file into destination_folder (replacing a file of the same name there)."""
    destination_folder.mkdir(parents=True, exist_ok=True)
    shutil.move(str(file), str(destination_folder / file.name))


def filter_of(image):
    """The filter of an image, read from its file name, e.g. ..._wfi02_f213_cal.fits -> 'F213'."""
    return Path(image).name.split("_")[3].upper()



def run_rst1pass(directory, library_folder, n_at_once=5):
    """
    find the stars in every image with rst1pass.

    Like the HST version (hst1pass in 01.XYM/reduce_wfc3.src), this writes a script, 01.XYM/run_rst1pass.src, with one rst1pass line per image:
    
    Images that already have a finished star list are left out of the script  delete the .xympqrds file to run an image again).
    The log of the whole script is 01.XYM/log_files/run_rst1pass.log.
    """
    xym_folder = Path(directory) / "01.XYM"
    script = write_rst1pass_script(directory, library_folder, n_at_once)

    log_folder = xym_folder / "log_files"
    log_folder.mkdir(exist_ok=True)
    log_file = log_folder / "run_rst1pass.log"

    print(f"running {script}")
    with open(log_file, "w") as log:
        subprocess.run(["bash", script.name], cwd=xym_folder,
                       stdout=log, stderr=subprocess.STDOUT)

    # how many stars rst1pass found in every image
    for filter_name in filters_with_images(directory):
        for image in sorted((Path(directory) / "00.DATA" / filter_name).glob("*_cal.fits")):
            star_list = xym_folder / filter_name / image.name.replace(".fits", ".xympqrds")
            image_log = xym_folder / filter_name / image.name.replace(".fits", ".log")
            if rst1pass_finished(star_list, image_log):
                print(f"  {filter_name} {detector_of(image)}: "
                      f"{count_stars(star_list)} stars in {star_list.name}")
            else:
                print(f"  PROBLEM with {image.name}: see {image_log}")


def write_rst1pass_script(directory, library_folder, n_at_once=5):
    """
    Write 01.XYM/run_rst1pass.src 
    """
    xym_folder = Path(directory) / "01.XYM"
    script = xym_folder / "run_rst1pass.src"

    lines = ["# rst1pass on every image ",
             "# run it in 01.XYM/ with:  bash run_rst1pass.src",
             ""]
    n_lines = 0

    for filter_name in filters_with_images(directory):
        for image in sorted((Path(directory) / "00.DATA" / filter_name).glob("*_cal.fits")):
            detector = detector_of(image)
            star_list = xym_folder / filter_name / image.name.replace(".fits", ".xympqrds")
            image_log = xym_folder / filter_name / image.name.replace(".fits", ".log")
            if rst1pass_finished(star_list, image_log):
                continue          # already done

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
    print(f"{script}: {n_lines} images to run")
    return script


def rst1pass_finished(star_list, log_file):
    """True if rst1pass ran to the end: the star list exists and the log
    has rst1pass's last message ("NLISTs" something something)."""
    if not star_list.exists() or not log_file.exists():
        return False
    return "NLISTs" in log_file.read_text(errors="replace")


def count_stars(star_list):
    """The number of stars in an rst1pass star list"""
    n_stars = 0
    with open(star_list, errors="replace") as file:
        for line in file:
            if line.strip() and not line.startswith("#"):
                n_stars = n_stars + 1
    return n_stars



roman_pixel_scale = 0.1094     # arcsec per pixel of a Roman WFI detector (CD matrix of the headers
def move_other_pointings_to_trash(directory, ra, dec, master_filter, max_shift_pixels=10):
    """
    keep only the images taken at (nearly) within max_shift_pixels as the master filter, and move everything else to trash/.
    run_all.src matches every filter's star list to the master star list. When
    a filter was taken at another pointing (e.g. 1322 pixels = 145 arcsec away),
    xym2mat finds a false match, so those filters are left out.
    """
    directory = Path(directory)
    trash = directory / "trash"
    # 1. where the target is on every image
    images = []
    for filter_folder in sorted((directory / "00.DATA").glob("F*")):
        images = images + sorted(filter_folder.glob("*_cal.fits"))
    positions = {}
    for image in images:
        positions[image] = target_pixel_position(image, ra, dec)

    # 2. the reference: the first image of the master filter
    master_images = [image for image in images if filter_of(image) == master_filter]
    reference = sorted(master_images, key=lambda image: image.name)[0]
    x_ref, y_ref = positions[reference]
    print(f"reference: {reference.name} (target at x {x_ref:.2f}, y {y_ref:.2f})")
    print(f"keeping images within {max_shift_pixels} pixels "
          f"({max_shift_pixels * roman_pixel_scale:.2f} arcsec)")

    # 3. which images are kept
    kept_filters = []
    images_to_move = []
    for image in images:
        x, y = positions[image]
        shift_pixels = np.hypot(x - x_ref, y - y_ref)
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
            # the filter stays: move only this image and its star list and log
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
        print(f"{filter_name}: moved to trash/ (00.DATA/{filter_name} and 01.XYM/{filter_name})")

    print(f"filters for the rest of the analysis: {', '.join(sorted(kept_filters))}")


def move_folder(folder, destination):
    """
    Move a whole folder to destination. If destination already exists (from an
    earlier run), the contents are moved into it, replacing files of the same name.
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


# MATCHUP: match the stars of all images and stack them. 
# Jay Anderson's ASDF reader, which run_img2sam.src needs to compile img2sam_roman
asdf_tools = Path(__file__).parent / "fortran_compile" / "rst1pass" / "02.ASDF_TOOLS"
def make_xym_programs_runnable(folder):
    """
    Make xym2mat and xym2bar in one 01.XYM/<F>/ folder run on this computer.

    They come already compiled with the LFA template. A compiled Fortran
    program needs the gfortran libraries (libgfortran, libquadmath, ...) and
    remembers where they were on the computer it was compiled on. Any library
    that is not there on this computer is pointed at the same library in the
    lib folder of this Python environment, where conda keeps the gfortran libraries.
    """
    this_computers_libraries = Path(sys.prefix) / "lib"

    for program in [folder / "xym2mat", folder / "xym2bar"]:
        # otool -L lists the libraries a program needs, one per line
        # (the first line is the program's own name)
        otool_output = subprocess.run(["otool", "-L", program],
                                      capture_output=True, text=True).stdout
        needed_libraries = [line.split()[0] for line in otool_output.splitlines()[1:]]
        changes = []
        for library in needed_libraries:
            # system libraries (/usr/lib, /System) are always there
            if library.startswith("/usr/lib") or library.startswith("/System"):
                continue
            if Path(library).exists():
                continue
            replacement = this_computers_libraries / Path(library).name
            if replacement.exists():
                changes = changes + ["-change", library, str(replacement)]
            else:
                print(f"{folder.name}/{program.name} needs {Path(library).name}, which is "
                      f"not in {this_computers_libraries}: install gfortran with conda")

        if len(changes) > 0:
            subprocess.run(["install_name_tool"] + changes + [str(program)], capture_output=True)
            subprocess.run(["codesign", "--force", "--sign", "-", program], capture_output=True)
            print(f"{folder.name}/{program.name}: now uses the gfortran libraries "
                  f"in {this_computers_libraries}")


def clean_star_list(star_list):
    """
    Clean an rst1pass star list so that xym2mat and matchup_radec.py can read it.

    rst1pass writes a header line "# DATESTR: ..." with raw bytes in it
    (bytes that are not letters, numbers or punctuation). This causes two problems:
    1. Sometimes one of those bytes is a line break, and the rest of the bytes
       end up on a line of their own, without a "#" in front. xym2mat then
       reads that line as a star and stops ("Bad real number").
       -> Every line that is not a header line ("#"), an empty line or a star
          (starts with a number) is removed.
    2. matchup_radec.py reads the file as text and stops at the raw bytes
       ("UnicodeDecodeError").
       -> In the header lines, only the normal text characters are kept.
    """
    # read the file as bytes: the broken lines are not text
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
        # anything else is a broken line: left out

    if clean_lines != lines:
        with open(star_list, "wb") as file:
            file.writelines(clean_lines)
        n_removed = len(lines) - len(clean_lines)
        print(f"{star_list.parent.name}/{star_list.name}: cleaned "
              f"({n_removed} broken line(s) removed)")


def is_number(word):
    """True if word (bytes) is a number, e.g. b'37.9268' or b'-5.999'."""
    try:
        float(word)
        return True
    except ValueError:
        return False


def make_matchup_files(directory, master_filter, n_at_once=5):
    """
    MATCHUP (01.commands step 2): match the stars of all images of each filter  and stack the images, with run_all.src of the LFA template, in 01.XYM/<F>/:

    1. the master filter first. Its star list MATCHUP.<master>.XYM.02 is the
       reference for every other filter.
    2. every other filter: copy MATCHUP.<master>.XYM.02 in, then run run_all.src.
       n_at_once filters run at the same time (on different processors).
    run_all.src keeps the stars found in at least 80% of the images of a filter.
    It writes, in 01.XYM/<F>/:
        MATCHUP.<F>.XYM.02   the star list (positions in the master frame)
        outputq.fits the stack of the images
        run_all.log everything run_all.src printed
    """
    xym_folder = Path(directory) / "01.XYM"
    master_list = xym_folder / master_filter / f"MATCHUP.{master_filter}.XYM.02"

    # 0. xym2mat and xym2bar of the template were compiled on another Mac:
    #    point them at this Mac's gfortran library first
    for filter_name in filters_with_images(directory):
        make_xym_programs_runnable(xym_folder / filter_name)

    #    and clean the header lines of the rst1pass star lists
    for star_list in sorted(xym_folder.glob("F*/*.xympqrds")):
        clean_star_list(star_list)

    # 1. the master filter (alone: the other filters need its star list)
    print(f"{master_filter} (master filter): run_all.src ...")
    ok, report = run_all_src(xym_folder / master_filter)
    print(report)
    if not ok:
        return

    # 2. every other filter: copy the master star list in ...
    other_folders = []
    for filter_name in filters_with_images(directory):
        if filter_name == master_filter:
            continue
        shutil.copy2(master_list, xym_folder / filter_name / master_list.name)
        other_folders.append(xym_folder / filter_name)

    # ... then run run_all.src in n_at_once of the folders at the same time.
    # pool.map runs run_all_src on every folder, n_at_once at a time, and gives
    # back the results in the same order as other_folders.
    names = [folder.name for folder in other_folders]
    print(f"\n{', '.join(names)}: run_all.src, {n_at_once} at a time ...")
    with ThreadPoolExecutor(max_workers=n_at_once) as pool:
        for ok, report in pool.map(run_all_src, other_folders):
            print(report)


def name_the_stack(folder):
    """
    Give the stack outputq.fits of one 01.XYM/<F>/ folder a second name that
    says what it is: outputq_<F>_<detector>.fits, e.g. outputq_F213_WFI02.fits.

    It is a "hard link": the same file under two names, so it takes no extra
    disk space. 02.CMD still finds it as outputq.fits.
    Returns the path of the new name.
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
    Returns (ok, report): ok is True if it worked; report is the text to print
    (the lines run_all.src prints about itself, and the number of stars in the
    MATCHUP file).
    """
    filter_name = folder.name

    # run_all.src is written for zsh; it also needs to know where Jay's ASDF
    # reader is (ASDFTOOLS)
    settings = dict(os.environ)
    settings["ASDFTOOLS"] = str(asdf_tools)
    # rst1pass writes a header line with raw bytes in it (# DATESTR:);
    # LC_ALL=C makes awk in run_all.src read the star lists byte by byte
    # instead of stopping at that line
    settings["LC_ALL"] = "C"

    log_file = folder / "run_all.log"
    with open(log_file, "w") as log:
        result = subprocess.run(["zsh", "-c", "source run_all.src"], cwd=folder,
                                env=settings, stdout=log, stderr=subprocess.STDOUT)

    # the lines run_all.src prints about itself
    report = [f"\n{filter_name}:"]
    for line in log_file.read_text(errors="replace").splitlines():
        if line.startswith("run_all.src") or line.startswith("matchup_radec.py"):
            report.append("  " + line)

    matchup_file = folder / f"MATCHUP.{filter_name}.XYM.02"
    if result.returncode != 0 or not matchup_file.exists():
        report.append(f"  PROBLEM: see {log_file} and the other .log files in {folder}")
        return False, "\n".join(report)

    report.append(f"  {matchup_file.name}: {count_stars(matchup_file)} stars")

    # the stack is the last step of run_all.src; it does not stop with an error
    # when the stack fails, so check for the file
    stack_file = folder / "outputq.fits"
    if stack_file.exists() and stack_file.stat().st_mtime >= matchup_file.stat().st_mtime:
        named_stack = name_the_stack(folder)
        report.append(f"  {named_stack.name} (= outputq.fits): the stack of the images")
    else:
        report.append(f"  PROBLEM: no new outputq.fits; see {folder / 'run_img2sam.log'}")
    return True, "\n".join(report)
