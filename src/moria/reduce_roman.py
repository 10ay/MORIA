"""
MORIA for Roman
"""
import csv
import os
import shutil
import subprocess
import sys
import urllib.error
import urllib.request
import warnings
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import asdf
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.visualization import AsinhStretch, ImageNormalize, PercentileInterval
from astropy.wcs import WCS, FITSFixedWarning
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.offsetbox import AnchoredOffsetbox, DrawingArea
from matplotlib.patches import FancyArrowPatch
from scipy.spatial import cKDTree

from moria import roman_gdc


######################
# Written by Dex Code#
######################
# Data preparation, everything before STEP 1
libr_url = "https://www.stsci.edu/~jayander/RST1PASS/LIB"
# Filters whose library PSF has another name. F146 has a strong color dependence and
# the library has no F146 PSF, only color slices in STDPSFs/F146/, B146 ("blue",
# instrumental F087-F213 = -2.0) and G146 ("green", F087-F213 = -0.5). We use G146.
psf_name_of_filter = {"F146": "G146"}
rst1pass_path = Path(__file__).parent / "fortran_compile" / "rst1pass.e"


def data_prep_early(directory, download_folder, library_folder):
    """
    1. copy the downloaded ASDF files into 00.DATA/<F>/ASDFs/
    2. copy the 01.XYM scripts into 01.XYM/<F>/
    3. copy rst1pass into 01.XYM/
    4. download the library PSF of every filter + detector, and the
       distortion file (GDC) of every detector.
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
    """
    if len(cal_files) == 0:
        return
    trash = directory / "trash" / "no_library_psf"
    for cal_file in cal_files:
        filter_name = cal_file.parent.parent.name
        prefix = cal_file.name[:-len("cal.asdf")]       # r..._0001_wfi01_f146_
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


def download_file(url, file):
    """
    Download url into file, unless the file is already there.
    Returns False if the file is not on the website (HTTP 404), True otherwise.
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


def detector_of(file):
    """The detector of an image from its file name (..._wfi10_f213_cal.fits gives WFI10)."""
    return Path(file).name.split("_")[2].upper()


def filters_with_images(directory):
    """The filters with _cal.fits images in 00.DATA."""
    filters = []
    for filter_folder in sorted((Path(directory) / "00.DATA").glob("F*")):
        if len(list(filter_folder.glob("*_cal.fits"))) > 0:
            filters.append(filter_folder.name)
    return filters


def choose_master_filter(directory, preferred="F213"):
    """
    The master filter is the filter with the most images. If several filters
    have the most images, the preferred one is chosen.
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


# 03.LOC_TRANS cuts out +-350 pixels around the target
edge_lim = 350
def detectors_in_every_filter(target_table):
    """
    The detectors that have an image with the target on it in every filter.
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
    # no detector chosen (or one that is not in every filter). Show the choices and stop
    if detector not in choices:
        print("Detectors with an image of the target in every filter, and the " + f"distance of the target to the edge of the chip (03.LOC_TRANS needs {edge_lim} pixels):")
        for choice in choices:
            rows = target_table[target_table["detector"] == choice]
            distances = ", ".join(f"{row['filter']} {row['edge']:.0f}" for index, row in rows.iterrows())
            print(f"  {choice}:  {distances}")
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


def move_file(file, destination_folder):
    """Move a file into destination_folder (replacing a file of the same name there)."""
    destination_folder.mkdir(parents=True, exist_ok=True)
    shutil.move(str(file), str(destination_folder / file.name))


def filter_of(image):
    """The filter of an image from its file name (..._wfi02_f213_cal.fits gives F213)."""
    return Path(image).name.split("_")[3].upper()


def run_rst1pass(directory, library_folder, n_at_once=5):
    """
    Find the stars in every image with rst1pass.
    Like the HST version (hst1pass in 01.XYM/reduce_wfc3.src), this writes a script,
    01.XYM/run_rst1pass.src, with one rst1pass line per image.
    Images that already have a finished star list are left out of the script
    (delete the .xympqrds file to run an image again).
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
                print(f"  {filter_name} {detector_of(image)} has"
                      f"{count_stars(star_list)} stars in {star_list.name}")
            else:
                print(f"  There is a problem with {image.name}. See {image_log}!")


def write_rst1pass_script(directory, library_folder, n_at_once=5):
    """
    Write 01.XYM/run_rst1pass.src.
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
    #print(f"{script}: {n_lines} images to run")
    return script


def rst1pass_finished(star_list, log_file):
    """True if rst1pass ran to the end (the star list exists and the log has
    the last line rst1pass prints, the one with NLISTs)."""
    if not star_list.exists() or not log_file.exists():
        return False
    return "NLISTs" in log_file.read_text(errors="replace")


def count_stars(star_list):
    """The number of stars in an rst1pass star list."""
    n_stars = 0
    with open(star_list, errors="replace") as file:
        for line in file:
            if line.strip() and not line.startswith("#"):
                n_stars = n_stars + 1
    return n_stars


# arcsec per pixel of a Roman WFI detector (from the CD matrix of the headers)
roman_pixel_scale = 0.1094
def move_other_pointings_to_trash(directory, ra, dec, master_filter, max_shift_pixels=10):
    """
    Keep only the images taken within max_shift_pixels of the pointing of the
    master filter, and move everything else to trash/.
    run_all.src matches every filter's star list to the master star list. When
    a filter was taken at another pointing (1322 pixels away for MOA-2011-BLG-293),
    xym2mat finds a false match, so those filters are left out.
    Each image is compared with the first image of the master filter on the same
    detector, so images on different detectors can all be kept. An image on a
    detector with no master filter image is moved to trash/.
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


# MATCHUP. Match the stars of all images and stack them.
# Jay Anderson's ASDF reader, which run_img2sam.src needs to compile img2sam_roman
asdf_tools = Path(__file__).parent / "fortran_compile" / "rst1pass" / "02.ASDF_TOOLS"
def compile_xym_programs(folder, programs=("xym2mat", "xym2bar")):
    """
    Compile xym2mat and xym2bar in one folder from their Fortran sources
    (xym2mat.F and xym2bar.F, copied in from scripts/ of the LFA template).
    They are compiled on this computer every time the step runs, so they work on
    any computer with gfortran (a Mac or Linux, like the Roman Research Nexus),
    and a program left over from an older version is never used.
    03.LOC_TRANS/<F>/ only needs xym2mat, so it passes programs=("xym2mat",).
    Returns True if every program compiled, False otherwise.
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
    rst1pass writes a header line "# DATESTR" with raw bytes in it.
    Sometimes one of them is a line break, and xym2mat reads the rest of the
    line as a star and stops ("Bad real number"). So every line that is not a
    header line, an empty line or a star is removed.
    matchup_radec.py stops at the raw bytes ("UnicodeDecodeError"), so only
    the normal text characters of the header lines are kept.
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

def is_number(word):
    """True if word (bytes) is a number."""
    try:
        float(word)
        return True
    except ValueError:
        return False


def make_matchup_files(directory, master_filter, n_at_once=5):
    """
    MATCHUP (01.commands step 2). Match the stars of all images of each filter
    and stack the images, with run_all.src of the LFA template, in 01.XYM/<F>/.
    The master filter runs first, because its star list MATCHUP.<master>.XYM.02
    is the reference for every other filter. The other filters then run
    n_at_once at a time. run_all.src keeps the stars found in at least 80% of
    the images of a filter, and writes MATCHUP.<F>.XYM.02 (the star list, in the
    master frame), outputq.fits (the stack) and run_all.log.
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



def matchup_file(folder, filter_name):
    """The path of MATCHUP.<F>.XYM.02 in a folder."""
    return Path(folder) / f"MATCHUP.{filter_name}.XYM.02"


def filters_in_cmd_folder(directory):
    """The filters with a MATCHUP file in 02.CMD/."""
    filters = []
    for path in sorted((Path(directory) / "02.CMD").glob("MATCHUP.F*.XYM.02")):
        filters.append(path.name.split(".")[1])
    return filters


def copy_matchup_files(directory):
    """
    02.commands step 0. Copy the MATCHUP file of every filter,
    01.XYM/<F>/MATCHUP.<F>.XYM.02, into 02.CMD/.
    04.EXTRACT_PSF also reads them from 02.CMD/, so every filter is copied.
    Copying again replaces the copies (and their target line).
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


# non-binary flag colours (as nb() in github.com/cgallinger/pride_palettes)
nb_cmap = LinearSegmentedColormap.from_list("nb", ["#000000", "#9C59D1", "#BFBFBF", "#FFF430"])
def draw_radius(ax, x0, y0, radius):
    ax.add_patch(plt.Circle((x0, y0), radius, color="hotpink", fill=False, lw=2, zorder=4))
def filters_master_first(directory, master_filter):
    """The filters of 02.CMD/, the master first, then the others from blue to red."""
    others = [f for f in filters_in_cmd_folder(directory) if f != master_filter]
    return [master_filter] + sorted(others, key=lambda f: int(f[1:]))

# 03.LOC_TRANS and 04.EXTRACT_PSF. Build the PSF of every filter.
loc_trans_scripts = ["make_IN_files.src", "run_xym2mat.src",
                     "run_img2extract_roman_psflist_simst.src",
                     "run_img2extract_roman_psflist_Cal.src",
                     "img2extract_roman_psflist.F", "xym2mat.F"]
extract_psf_scripts = ["run_uvp2psf_simst_1.src", "run_uvp2psf_simst_2.src",
                       "subtract_neighbors.py", "uvp2psf_roman.F", "library_psfs.py"]

def make_filter_folder(step_folder, filter_name, scripts):
    """
    Make the folder step_folder/<F>/ of one filter, with the template scripts in it.
    The scripts come from scripts/<step>/ of the template. A script that is
    already in the folder is kept as it is.
    Returns the folder.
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


def set_line(script, start, new_line):
    """
    Replace the line of a script that starts with start by new_line.
    The template scripts have F146 written in them as the master filter
    (MASTERLIST=../../02.CMD/MATCHUP.F146.XYM.02 in make_IN_files.src).
    """
    lines = Path(script).read_text().splitlines(keepends=True)
    for i, line in enumerate(lines):
        if line.startswith(start):
            lines[i] = new_line + "\n"
    Path(script).write_text("".join(lines))


def run_script(folder, command, log_name):
    """
    Run one template script (or command) in folder with zsh, as in the .commands
    files. What it prints goes to folder/log_name and is printed here too.
    Returns True if it worked.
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


def count_psf_stars(directory):
    """The number of star lines in 02.CMD/NEARBY_SIM_STARS.XYIVB_targ (the target is the first)."""
    return count_stars(Path(directory) / "02.CMD" / "NEARBY_SIM_STARS.XYIVB_targ")


def write_good_psf_list(folder, good_psf, iteration):
    """
    Write IN.good_psf_list.<iteration> in an 04.EXTRACT_PSF/<F>/ folder, one line per
    PSF star (star number, then 1 = use it for the PSF or 0 = do not use it).
    """
    with open(Path(folder) / f"IN.good_psf_list.{iteration}", "w") as file:
        for i in range(1, len(good_psf) + 1):
            file.write(f"{i:2d}   {good_psf[i - 1]}\n")


def loc_trans(directory, master_filter):
    """
    0. copy in the three star lists of 02.CMD/ and the star lists (*.xympqrds) of 01.XYM/<F>/
    1. make_IN_files.src writes IN.xym2mat and IN.img2sam_roman
    2. run_xym2mat.src matches every image to the reference stars (MAT.nnn)
    3. run_img2extract_roman_psflist_simst.src cuts out the pixels around the PSF stars
    4. run_img2extract_roman_psflist_Cal.src cuts out the pixels around the calibration stars
    A filter stops at the first step that does not work. The others still run.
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


def show_psf_stars(directory, filter_name, iteration, cmap=None, percent=90):
    """
    Show 04.EXTRACT_PSF/<F>/show_str_simst<iteration>.fits 
    Also prints the table of uvp2psf_roman, one line per panel.
    cmap is the colour map (nb_cmap by default) and percent the percentile
    interval of the colour scale.
    """
    if cmap is None:
        cmap = nb_cmap
    folder = Path(directory) / "04.EXTRACT_PSF" / filter_name
    fits_file = folder / f"show_str_simst{iteration}.fits"
    if not fits_file.exists():
        return
    # uvp2psf_roman writes empty header keywords, which astropy warns about
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        data = fits.getdata(fits_file)
    low, high = PercentileInterval(percent).get_limits(data)
    n_panels = data.shape[1] // 100
    n_rows = data.shape[0] // 100
    row_names = ["star - PSF", "star", "PSF"] + [f"image {i} - PSF" for i in range(1, n_rows - 2)]

    fig, ax = plt.subplots(figsize=(max(8, 1.6 * n_panels), 1.6 * n_rows + 1.5))
    image = ax.imshow(data, origin="lower", cmap=cmap, vmin=low, vmax=high)
    ax.set_xticks([100 * i + 50 for i in range(n_panels)])
    ax.set_xticklabels([str(i) for i in range(n_panels)])
    ax.set_yticks([100 * j + 50 for j in range(n_rows)])
    ax.set_yticklabels(row_names)
    ax.set_xlabel("panel")
    ax.set_title(f"{filter_name}, PSF stars, pass {iteration} ({fits_file.name})")
    fig.colorbar(image, ax=ax, label=f"fraction of the star's light ({percent}% interval)",
                 shrink=0.8)
    plt.show()

    # the table of uvp2psf_roman (NST = panel + 1)
    log_file = folder / f"run_uvp2psf_simst_{iteration}.log"
    print("panel     dx      dy   fit-error  Npix  used for the PSF")
    for line in log_file.read_text(errors="replace").splitlines():
        if line.startswith("SHOW_STR:"):
            nst, dx, dy, error, n_pixels, used = line.split()[1:7]
            used = "yes" if used == "T" else "no"
            print(f"{int(nst) - 1:5d} {dx:>7} {dy:>7} {error:>10} {n_pixels:>5}  {used}")


def show_psf(directory, filter_name, iteration=2, cmap=None, percent=99):
    """
    Show the PSF 04.EXTRACT_PSF/<F>/psfout_simst<iteration>.fits (4 times finer
    than the image pixels). cmap and percent as in show_psf_stars.
    """
    if cmap is None:
        cmap = nb_cmap
    fits_file = Path(directory) / "04.EXTRACT_PSF" / filter_name / f"psfout_simst{iteration}.fits"
    if not fits_file.exists():
        print(f"{filter_name}: no {fits_file.name}")
        return
    # uvp2psf_roman writes empty header keywords, which astropy warns about
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        data = fits.getdata(fits_file)
    low, high = PercentileInterval(percent).get_limits(data)

    fig, ax = plt.subplots(figsize=(7, 6))
    image = ax.imshow(data, origin="lower", cmap=cmap, vmin=low, vmax=high)
    ax.set_title(f"{filter_name}, PSF ({fits_file.name})")
    fig.colorbar(image, ax=ax, label=f"fraction of the star's light ({percent}% interval)")
    plt.show()


# 06.FIT. Fit the target's pixels with the PSF (1, 2 or 3 stars), by MCMC.
fit_scripts = ["run_uvp2tri_NOscon_fs_asym_mcmc.src", "run_mcmc_expand_average.src",
               "uvp2tri_roman.F", "mcmc_expand_average.F"]
def make_fit_folder(directory, filter_name, fit_folder):
    """
    Make the folder 06.FIT/<F>/<fit_folder>/ with the scripts of scripts/06.FIT/
    in it (the same scripts for 1, 2 and 3 stars). A script that is already in
    the folder is kept as it is.
    Returns the folder.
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
                 nmcmc, box, chi2cut):
    """
    Copy in the PSF (04.EXTRACT_PSF/<F>/psfout_simst2.fits) and write IN.uvp2tri_NOscon_fs_asym_mcmc,
    the input file of the fit.
        positions   x1 y1 x2 y2 x3 y3, starting positions (pixels from the target)
        fluxes      f1 f2, starting flux fractions (star 3 gets 1 - f1 - f2)
        steps       dr1 dr2 dr3 df1 df2, the MCMC step sizes
        nmcmc       the number of MCMC steps
        box         the fit uses the pixels within box pixels of the target in x and y
        chi2cut     pixels with a chi2 above this are removed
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
             "0.0  99999.  0.0  99999.",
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
    """
    fit_dataprep(directory, filter_name, "2star-fit",
                 positions=[x1, y1, x2, y2, 0.0, 0.0], fluxes=[f1, f2],
                 steps=[step1, step2, 0.0, flux_step1, flux_step2],
                 nmcmc=nmcmc, box=box, chi2cut=chi2cut)


def fit_dataprep_threestar(directory, filter_name, x1=-0.5, y1=0.01, x2=0.4, y2=-0.01,
                           x3=-0.001, y3=0.004, f1=0.2, f2=0.4,
                           step1=0.01, step2=0.01, step3=0.01,
                           flux_step1=0.01, flux_step2=0.01,
                           nmcmc=150000, box=3.5, chi2cut=45):
    """
    The input file of the 3-star fit, 06.FIT/<F>/3star-fit/. Three stars at
    (x1, y1), (x2, y2), (x3, y3) pixels from the target, with flux fractions f1,
    f2 and 1 - f1 - f2. The default values are the examples of the HST notebook.
    """
    fit_dataprep(directory, filter_name, "3star-fit",
                 positions=[x1, y1, x2, y2, x3, y3], fluxes=[f1, f2],
                 steps=[step1, step2, step3, flux_step1, flux_step2],
                 nmcmc=nmcmc, box=box, chi2cut=chi2cut)


def run_fit(directory, filter_name, fit_folder):
    """
    2. run_uvp2tri_NOscon_fs_asym_mcmc.src fits the target's pixels by MCMC
    3. run_mcmc_expand_average.src writes expanded_mcmc.txt and the mean of each
       value in the last MCMC run, after its first 50000 steps (the burn-in)
    4. plot_corners.py makes the corner plot, expanded_mcmc_corner.pdf/.png
    5. plot_position_contours.py makes <F>_position_contours.pdf/.png
    Returns the acceptance rate as text.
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


def acceptance_rate(folder):
    """
    The acceptance rate of the last MCMC run of one fit (the fit is run again after
    each removed pixel). Returns (rate, accepted, rejected).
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
    """
    folder = Path(folder)
    nmcmc = int(float((folder / "IN.uvp2tri_NOscon_fs_asym_mcmc").read_text().splitlines()[7].split()[0]))
    n_lines = count_stars(folder / "expanded_mcmc.txt")        # the lines that are not "#"
    n_runs = max(1, round(n_lines / (nmcmc + 1)))
    return (n_runs - 1) * (nmcmc + 1) + burn


def plot_corners(directory, filter_name, fit_folder, burn=None, exclude=None):
    """
    expanded_mcmc_corner.pdf/.png, made by scripts/06.FIT/plot_corners.py.
        burn      the steps left out (None uses mcmc_burn_in)
        exclude   the columns to leave out. By default flux1 in a 1-star fit
                  (it is the same as A0). Columns that do not change and chi2
                  are always left out by plot_corners.py.
    Returns the path of the .png (None if the plot was not made).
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
    command = f"'{sys.executable}' '{corners_script}' expanded_mcmc.txt --burn {burn}"
    if len(exclude) > 0:
        command += " --exclude " + " ".join(exclude)
    run_script(folder, command, "plot_corners.log")
    png = folder / "expanded_mcmc_corner.png"
    return png if png.exists() else None


def fit_final(directory, filter_name):
    """
    Run the 1-star and the 2-star fit of one filter (run_fit).
    Returns the two acceptance rates as text.
    """
    string_1star = run_fit(directory, filter_name, "1star-fit")
    string_2star = run_fit(directory, filter_name, "2star-fit")
    return string_1star, string_2star


def tri_fit_opt(directory, filter_name):
    """Run the (optional) 3-star fit of one filter (run_fit). Returns the acceptance rate as text."""
    return run_fit(directory, filter_name, "3star-fit")


def read_fit_average(log_file):
    """
    The averages that run_mcmc_expand_average.src writes at the end of its log, as
    a dictionary name: (mean, RMS). The names are x1, y1, x2, y2, x3, y3, f1, f2, A0,
    flux1, flux2, x2-x1, y2-y1, and x, y (the weighted average position of stars 1 and 2).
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
    """
    folder = Path(directory) / "06.FIT" / filter_name / fit_folder
    if burn is None:
        burn = mcmc_burn_in(folder)
    names = ["x1", "y1", "x2", "y2", "x3", "y3", "f1", "f2", "A0", "flux1", "flux2", "flux3", "chi2"]
    chain = pd.DataFrame(read_chain(folder / "expanded_mcmc.txt"), columns=names)
    return chain.iloc[burn:].dropna().reset_index(drop=True)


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
    """
    zero_points = []
    uncertainties = []
    for image in sorted((Path(directory) / "00.DATA" / filter_name).glob("*_cal.fits")):
        asdf_file = image.parent / "ASDFs" / image.name.replace(".fits", ".asdf")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            with asdf.open(asdf_file, lazy_load=True) as asdf_contents:
                photometry = asdf_contents["roman"]["meta"]["photometry"]
                conversion = photometry["conversion_megajanskys"]
                conversion_error = photometry["conversion_megajanskys_uncertainty"]
                pixel_area = photometry["pixel_area"]
        zero_points.append(-2.5 * np.log10(conversion * 1e6 * pixel_area / 3631))
        uncertainties.append(2.5 / np.log(10) * conversion_error / conversion)
    return np.mean(zero_points), np.std(zero_points), np.mean(uncertainties)


def stack_angle(directory, filter_name):
    """
    The angle of the y axis of the stack 01.XYM/<F>/outputq.fits on the sky,
    in degrees east of north (like PA_APER of an HST image), from the CD
    matrix of its header.
    """
    header = fits.getheader(Path(directory) / "01.XYM" / filter_name / "outputq.fits")
    return np.degrees(np.arctan2(header["CD1_2"], header["CD2_2"])) % 360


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
    mag1_AB and mag2_AB add the AB zero point of the Roman flux calibration
    (roman_ab_zero_point). zp_AB_spread is the spread of the zero point between
    the detectors and zp_AB_err the uncertainty of the calibration.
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
        zero_point, zero_point_spread, zero_point_error = roman_ab_zero_point(directory, filter_name)
        steps = pd.DataFrame({
            "x1": chain["x1"], "y1": chain["y1"], "x2": chain["x2"], "y2": chain["y2"],
            "east_mas": (x2_turned - x1_turned) * pixel_scale_mas,
            "north_mas": (y1_turned - y2_turned) * pixel_scale_mas,
            "flux1": chain["flux1"], "flux2": chain["flux2"],
            "mag1": -2.5 * np.log10(chain["flux1"]),
            "mag2": -2.5 * np.log10(chain["flux2"]),
        })
        steps["separation_mas"] = np.hypot(steps["east_mas"], steps["north_mas"])
        steps["mag1_AB"] = steps["mag1"] + zero_point
        steps["mag2_AB"] = steps["mag2"] + zero_point
        row = {"filter": filter_name, "fit": fit_folder, "angle_deg": round(angle, 3),
               "steps": len(chain)}
        for name in ["x1", "y1", "x2", "y2", "east_mas", "north_mas", "separation_mas",
                     "flux1", "flux2", "mag1", "mag2", "mag1_AB", "mag2_AB"]:
            row[name] = steps[name].median()
            row[name + "_err"] = steps[name].std()
        row["zp_AB"] = zero_point
        row["zp_AB_spread"] = zero_point_spread
        row["zp_AB_err"] = zero_point_error
        rows.append(row)
    return pd.DataFrame(rows)



############################# 
# Script from LFA Templates #
#    But modified by Dex    #
#############################
#  from 00.DATA/make_dumo_fits.py (SCI = data + dumo) and scripts/01.XYM/asdf_wcs_hdr.py (the TAN-SIP WCS)
# Data quality (DQ) flags. The DQ value of a pixel is the sum of its flags,
# DQ = 6 means saturated (2) + jump (4)

saturated = 2    # This is similar to FALLBACK_DW from make_dumo_fits.py
jump = 4         # a sudden jump in the pixel


def has_dq_flag(dq, flag):
    """
    True for every pixel whose DQ value contains this flag.

    has_dq_flag(6, 2) is True, because 6 = 2 + 4.
    has_dq_flag(5, 2) is False, because 5 = 1 + 4.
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
    """
    data_folder = Path(directory) / "00.DATA"
    # one ASDFs folder per filter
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
                # NAME_cal.asdf in ASDFs/ becomes NAME_cal.fits in the filter folder
                fits_name = asdf_file.name.replace(".asdf", ".fits")
                fits_file = filter_folder / fits_name
                convert_one_roman_image(asdf_file, fits_file, use_dumo)


def convert_one_roman_image(asdf_file, fits_file, use_dumo=True):
    """
    Write one _cal.fits from one _cal.asdf.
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


def psf_file(library_folder, filter_name, detector):
    """The library PSF of one filter and detector (see download_library_files)."""
    psf_name = f"STDPSF_RST_{psf_name_of_filter.get(filter_name, filter_name)}_{detector}_5x5_101x101.fits"
    return Path(library_folder).resolve() / "STDPSFs" / filter_name / psf_name
def gdc_file(library_folder, detector):
    """The library distortion file (GDC) of one detector."""
    gdc_name = f"STDGDC_ROMAN_{detector}_v2.fits"
    return Path(library_folder).resolve() / "STDGDCs" / gdc_name


    
##############################
###########Unedited###########
# Scripts from LFA Templates #
##############################
# a Roman detector is 4088 x 4088 pixels
npix = 4088
def find_target(directory, ra, dec, master_filter, library_folder):
    """
    STEP 2 (00.commands step 3). The pixel position x, y of the target on every
    00.DATA/<F>/*_cal.fits (from the WCS of the SCI header, 1-indexed as in the
    rst1pass star lists) and its distance to the nearest edge of the chip (edge).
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


#  from 02.CMD/cmd_diagram.py (the CMD and the star lists)

def color_index(filter_name, master_filter, stars):
    """
    The color of every star from filter_name and the master filter, blue minus
    red (the filter with the smaller number is the bluer one). Returns (colors, label).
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


def draw_stars(ax, xs, ys):
    ax.scatter(xs, ys, s=5, c="k", label="All Stars", zorder=2, rasterized=True)


def draw_selected(ax, xs, ys, label):
    ax.scatter(xs, ys, s=30, c="purple", label=label, zorder=4)


def draw_rejected(ax, xs, ys, isolation):
    if len(xs) > 0:
        ax.scatter(xs, ys, s=15, c="red", zorder=3,
                   label=f"Rejected: neighbor < {isolation:g} pix ({len(xs)})")


def draw_target(ax, xt, yt):
    ax.scatter(xt, yt, marker="x", lw=5, s=100, c="grey", label="Target", zorder=5)


def zoom_to_target(ax, x, y, measured, radius):
    """Show the circle of this radius around the target (x[0], y[0]), and a
    bit more, but no more than the stars of the field."""
    half = 1.15 * radius
    ax.set_xlim(max(x[0] - half, x[measured].min() - 5), min(x[0] + half, x[measured].max() + 5))
    ax.set_ylim(max(y[0] - half, y[measured].min() - 5), min(y[0] + half, y[measured].max() + 5))


def near_target(x, y, measured, radius):
    """The measured stars in a square of 1.2 x radius around the target."""
    return measured & (np.abs(x - x[0]) < 1.2 * radius) & (np.abs(y - y[0]) < 1.2 * radius)


def plot_cmd_targ(cmd_folder, stack, master_filter, x, y, n_id, m_master, color,
                  color_label, has_color, third, selection, window):
    """
    show_cmd_targ.pdf, the CMD with the PSF stars (upper left), the CMD of
    the third filter (upper right), the positions of the PSF stars (lower
    left) and the PSF stars in green on the master stack (lower right).
    The CMDs have every star of the chip, and the position panels only the
    region around the target.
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
    """show_cmd_Cal.pdf, the CMD and the positions of the calibration stars."""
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


# from 02.CMD/plot_cmds.py (a CMD for every pair of filters)

marker_colors = ("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300")

marker_symbols = ("o", "s", "D", "^", "v", "P")


def read_marks(directory, master_filter, mark, label_col="label", id_col="star_id",
               only=None):
    """
    The matched stars of a match_candidates() output (<stem>_matched.csv),
    (rows, labels, ids, the different labels). 
    Checks that each star is still on that line of the master MATCHUP file.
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
    """The marked stars (where ok) at xs, ys, color and symbol by label. The
    legend gives the number per label, or the ID for a single star."""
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


def compass(ax, loc="upper right", length=19):
    """N and E arrows (length in points), for axes with RA increasing to the
    left and Dec up."""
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
    """radec_all_filters.pdf, the RA, Dec of the stars measured in every filter
    (columns 18-19 of the master MATCHUP file), east to the left."""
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


def find_column(names, want):
    """The column of the CSV called want (upper or lower case), or None."""
    for name in names:
        if name.strip().lower() == want.lower():
            return name
    return None


def load_stack(directory, filter_name):
    """The stack 01.XYM/<F>/outputq.fits as (image, WCS, LTV1, LTV2), or None.
    Stack pixel (1-indexed) = master-frame position + LTV."""
    path = Path(directory) / "01.XYM" / filter_name / "outputq.fits"
    if not path.is_file():
        print(f"no 01.XYM/{filter_name}/outputq.fits: no {filter_name} cutouts")
        return None
    with fits.open(path) as contents:
        image = contents[0].data.astype(np.float32)
        header = contents[0].header
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FITSFixedWarning)
        wcs = WCS(header)
    return image, wcs, header.get("LTV1", 0.0), header.get("LTV2", 0.0)


def cutout_compass(ax, wcs, xc, yc, ltv1, ltv2, length):
    """N and E arrows at the lower left of a cutout (master-frame axes)."""
    ra0, dec0 = wcs.all_pix2world(xc + ltv1, yc + ltv2, 1)
    step = 1.0 / 3600                                    # 1 arcsec
    x_north, y_north = wcs.all_world2pix(ra0, dec0 + step, 1)
    x_east, y_east = wcs.all_world2pix(ra0 + step / np.cos(np.radians(dec0)), dec0, 1)
    x0, y0 = xc - 0.7 * length, yc - 0.7 * length
    for x_end, y_end, label in ((x_north, y_north, "N"), (x_east, y_east, "E")):
        direction = np.array([x_end - ltv1 - xc, y_end - ltv2 - yc])
        direction = direction / np.hypot(*direction) * 0.25 * length
        ax.annotate("", xy=(x0 + direction[0], y0 + direction[1]), xytext=(x0, y0),
                    arrowprops=dict(arrowstyle="->", color="yellow", lw=1.2))
        ax.text(x0 + 1.35 * direction[0], y0 + 1.35 * direction[1], label,
                color="yellow", ha="center", va="center", fontsize=9)


def match_candidates(directory, master_filter, csv_file, ra_col="ra", dec_col="dec",
                     id_col="star_id", label_col="label", cal_mag=None,
                     max_sep=100.0, zp_tol=0.3, half_size=30):
    """
    Find the stars of an RA/Dec list (a CSV with RA and Dec columns, in
    degrees) in the MATCHUP files of 02.CMD/, and make image cutouts around
    each one to check the matches (match_candidates.py of the template).

    Each star is matched to the nearest MATCHUP star, with the RA, Dec of
    columns 18-19 of the master MATCHUP file. It is a match if it is within
    max_sep mas (100 mas is about 1 pixel).
    If the CSV has a calibrated magnitude in the master filter (column cal_mag,
    default "<master>_lc_mag"), the zero point is the median of calibrated -
    instrumental over the matches, and a match more than zp_tol mag off it is
    flagged "check dmag".

    Writes in 02.CMD/ (<stem> = the CSV's name without .csv)
      <stem>_matched.csv   the CSV columns, then match (1/0), nid (N-ID of the
                           nearest MATCHUP star), row (its star line, 0 = first),
                           x, y (master frame), sep_mas, nn2_mas (the next-
                           nearest star), m<F> of every filter (0 = not
                           measured), dmag (cal - instrumental - zero point),
                           flag. plot_cmds(mark=...) reads it.
      <stem>_cutouts.pdf   one page per star, with every filter's stack around it.
                           Red + = the CSV RA/Dec, green circle = the matched
                           MATCHUP star (grey dashed if no match), small grey
                           circles = the other MATCHUP stars.
    Returns the matched table.
    """
    cmd_folder = Path(directory) / "02.CMD"
    filters = filters_master_first(directory, master_filter)
    if cal_mag is None:
        cal_mag = f"{master_filter.lower()}_lc_mag"

    # the CSV
    with open(csv_file, newline="") as file:
        rows = list(csv.DictReader(file))
    names = list(rows[0].keys())
    ra_name = find_column(names, ra_col)
    dec_name = find_column(names, dec_col)
    if ra_name is None or dec_name is None:
        raise ValueError(f"no '{ra_col}' or '{dec_col}' column in {csv_file} "
                         f"(columns: {', '.join(names)})")
    id_name = find_column(names, id_col)
    label_name = find_column(names, label_col)
    cal_name = find_column(names, cal_mag)
    csv_ra = np.array([float(row[ra_name]) for row in rows])
    csv_dec = np.array([float(row[dec_name]) for row in rows])
    star_ids = [row[id_name] if id_name else str(i + 1) for i, row in enumerate(rows)]
    labels = [row[label_name] if label_name else "" for row in rows]

    # the MATCHUP stars
    stars = read_all_filters(directory, master_filter)
    x = stars["x"].to_numpy()
    y = stars["y"].to_numpy()
    n_id = stars["n_id"].to_numpy()
    ra = stars["ra"].to_numpy()
    dec = stars["dec"].to_numpy()
    mags = {f: stars[f"mag_{f}"].to_numpy() for f in filters}

    # the nearest and next nearest MATCHUP star of every CSV star, in mas on the sky
    ra0 = np.median(csv_ra)
    dec0 = np.median(csv_dec)
    cos_dec = np.cos(np.radians(dec0))

    def mas_offsets(r, d):
        return np.column_stack([((r - ra0 + 180) % 360 - 180) * cos_dec * 3.6e6,
                                (d - dec0) * 3.6e6])

    distances, neighbors = cKDTree(mas_offsets(ra, dec)).query(mas_offsets(csv_ra, csv_dec), k=2)
    nearest = neighbors[:, 0]
    sep = distances[:, 0]
    sep_next = distances[:, 1]
    is_match = sep <= max_sep

    if is_match.any():
        offsets = (mas_offsets(ra[nearest[is_match]], dec[nearest[is_match]])
                   - mas_offsets(csv_ra[is_match], csv_dec[is_match]))
        print(f"{is_match.sum()} of {len(rows)} matched within {max_sep:g} mas; median "
              f"offset MATCHUP - CSV: RA {np.median(offsets[:, 0]):+.0f}, "
              f"Dec {np.median(offsets[:, 1]):+.0f} mas")

    # the zero point, from the calibrated magnitudes of the matches
    dmag = np.full(len(rows), np.nan)
    if cal_name:
        calibrated = np.array([float(row[cal_name]) for row in rows])
        measured = mags[master_filter][nearest] != 0
        usable = is_match & measured
        if usable.sum() > 0:
            zero_point = np.median(calibrated[usable] - mags[master_filter][nearest[usable]])
            dmag = np.where(measured,
                            calibrated - mags[master_filter][nearest] - zero_point, np.nan)
            print(f"zero point {cal_name} - {master_filter} = {zero_point:.3f} "
                  f"(median of {usable.sum()} matches)")

    # the flags (two CSV stars on one MATCHUP star, or a magnitude that is off)
    csv_stars_of = {}
    for i in np.flatnonzero(is_match):
        csv_stars_of.setdefault(nearest[i], []).append(star_ids[i])
    flags = []
    for i in range(len(rows)):
        if not is_match[i]:
            flags.append("no match")
        elif len(csv_stars_of[nearest[i]]) > 1:
            flags.append("shared:" + "+".join(csv_stars_of[nearest[i]]))
        elif np.isfinite(dmag[i]) and abs(dmag[i]) > zp_tol:
            flags.append("check dmag")
        else:
            flags.append("ok")

    # the table
    table = pd.DataFrame({"id": star_ids, "label": labels, "match": is_match.astype(int),
                          "nid": n_id[nearest], "row": nearest,
                          "x": x[nearest].round(3), "y": y[nearest].round(3),
                          "sep_mas": sep.round(1), "nn2_mas": sep_next.round(1)})
    for f in filters:
        table[f"m{f[1:]}"] = mags[f][nearest].round(4)
    table["dmag"] = dmag.round(3)
    table["flag"] = flags

    stem = Path(csv_file).stem
    out = cmd_folder / f"{stem}_matched.csv"
    with open(out, "w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(names + ["match", "nid", "row", "x", "y", "sep_mas", "nn2_mas"]
                        + [f"m{f[1:]}" for f in filters] + ["dmag", "flag"])
        for i, row in enumerate(rows):
            j = nearest[i]
            writer.writerow([row[name] for name in names]
                            + [int(is_match[i]), n_id[j], j, f"{x[j]:.3f}", f"{y[j]:.3f}",
                               f"{sep[i]:.1f}", f"{sep_next[i]:.1f}"]
                            + [f"{mags[f][j]:.4f}" for f in filters]
                            + ["" if np.isnan(dmag[i]) else f"{dmag[i]:.3f}", flags[i]])
    print(f"02.CMD/{out.name}  (sep, nn2_mas = distance to the nearest and next-nearest "
          f"MATCHUP star, mas; 1 pixel = {roman_pixel_scale * 1000:.0f} mas)")

    # the cutouts
    stacks = {f: load_stack(directory, f) for f in filters}
    tree = cKDTree(np.column_stack([x, y]))
    pdf_name = cmd_folder / f"{stem}_cutouts.pdf"
    h = half_size
    with plt.rc_context({"text.usetex": False, "font.size": 11}), PdfPages(pdf_name) as pdf:
        for i in range(len(rows)):
            fig, axes = plt.subplots(1, len(filters), figsize=(4.4 * len(filters), 4.9))
            # the center is the CSV position in the master frame
            stack = stacks[master_filter]
            if stack is None:
                stack = next(s for s in stacks.values() if s is not None)
            image, wcs, ltv1, ltv2 = stack
            px, py = wcs.all_world2pix(csv_ra[i], csv_dec[i], 1)
            xc = float(px) - ltv1
            yc = float(py) - ltv2
            near = tree.query_ball_point([xc, yc], 1.45 * h)

            for ax, f in zip(axes, filters):
                ax.set_title(f)
                ax.set_xlabel("x coord")
                if stacks[f] is None:
                    ax.text(0.5, 0.5, "no stack", transform=ax.transAxes, ha="center")
                    continue
                image, wcs, ltv1, ltv2 = stacks[f]
                # stack pixel (1-indexed) = master + LTV
                i0 = int(round(xc + ltv1)) - h - 1
                j0 = int(round(yc + ltv2)) - h - 1
                i_start, j_start = max(i0, 0), max(j0, 0)
                cut = image[j_start:j0 + 2 * h + 1, i_start:i0 + 2 * h + 1]
                extent = (i_start + 1 - ltv1 - 0.5, i_start + cut.shape[1] + 1 - ltv1 - 0.5,
                          j_start + 1 - ltv2 - 0.5, j_start + cut.shape[0] + 1 - ltv2 - 0.5)
                finite = cut[np.isfinite(cut)]
                if finite.size > 0:
                    norm = ImageNormalize(finite, interval=PercentileInterval(99.7),
                                          stretch=AsinhStretch(0.05))
                    ax.imshow(cut, origin="lower", cmap=nb_cmap, norm=norm, extent=extent)
                for k in near:
                    if k != nearest[i] and mags[f][k] != 0:
                        ax.add_patch(plt.Circle((x[k], y[k]), 2.0, fill=False,
                                                color="0.6", lw=0.6))
                if mags[f][nearest[i]] != 0 or f == master_filter:
                    ax.add_patch(plt.Circle((x[nearest[i]], y[nearest[i]]), 3.0, fill=False,
                                            color="lime" if is_match[i] else "0.8",
                                            ls="-" if is_match[i] else "--", lw=1.4))
                ax.plot(xc, yc, "+", color="red", ms=14, mew=1.4)
                ax.set_xlim(xc - h, xc + h)
                ax.set_ylim(yc - h, yc + h)
                ax.ticklabel_format(useOffset=False, style="plain")
                cutout_compass(ax, wcs, xc, yc, ltv1, ltv2, h)
                m = mags[f][nearest[i]]
                text = f"{n_id[nearest[i]]}  {m:.2f}" if m != 0 else \
                       f"{n_id[nearest[i]]}  not measured"
                ax.text(0.03, 0.97, text, transform=ax.transAxes, va="top",
                        color="yellow", fontsize=9)
            axes[0].set_ylabel("y coord")
            fig.suptitle(f"{star_ids[i]}  {labels[i]}   RA {csv_ra[i]:.6f}  "
                         f"Dec {csv_dec[i]:+.6f}   sep {sep[i]:.0f} mas   {flags[i]}",
                         fontsize=12)
            fig.tight_layout()
            pdf.savefig(fig, dpi=150)
            plt.close(fig)
    print(f"02.CMD/{pdf_name.name} ({len(rows)} pages)")
    return table
