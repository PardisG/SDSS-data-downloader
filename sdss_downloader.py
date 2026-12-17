#!/usr/bin/env python3
"""
SDSS Data Downloader
Author: Pardis Garavand

A standalone interactive Python tool for downloading galaxy images, optical
spectra, and catalog tables from the Sloan Digital Sky Survey (SDSS DR18)
via astroquery and the SkyServer SQL API.
"""

import gc
import json
import os
from io import StringIO

import numpy as np
import pandas as pd
import requests
from PIL import Image
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.table import Table
from astroquery.sdss import SDSS
from astroquery.skyview import SkyView
from tqdm import tqdm

try:
    from google.colab import drive, files
    COLAB_ENV = True
except ImportError:
    COLAB_ENV = False

# --- Constants and Configurations ---
DEFAULT_IMAGE_BAND = "r"
SUPPORTED_IMAGE_BANDS = ["u", "g", "r", "i", "z"]
DEFAULT_IMAGE_SIZE = 200
SDSS_SPECTRUM_BASE_URL = "http://dr18.sdss.org/optical/spectrum/r/sppParams/final/"
SKYSERVER_SQL_BASE_URL = "http://skyserver.sdss.org/dr18/en/tools/search/x_sql.aspx"

OBJECT_TYPE_MAP_IMAGES = {
    "1": {"name": "Galaxy", "sql_condition": "type = 3"},
    "2": {"name": "Star", "sql_condition": "type = 6"},
    "3": {"name": "QSO", "sql_condition": "type = 1"},
    "4": {"name": "All Common Types", "sql_condition": "type IN (1, 3, 6)"},
}

MORPHOLOGY_TYPE_MAP = {
    "1": {"name": "Elliptical-like (fracDeV_r > 0.8)", "sql_condition": "fracDeV_r > 0.8"},
    "2": {"name": "Spiral-like (fracDeV_r < 0.2)", "sql_condition": "fracDeV_r < 0.2"},
    "3": {"name": "All Galaxies (no morphology filter)", "sql_condition": "1 = 1"},
}

CATALOG_DATA_MAP = {
    "1": {
        "name": "Galaxies (RA, DEC, Spectroscopic Redshift, Petrosian Magnitudes)",
        "table": "SpecPhoto",
        "columns": "objid, ra, dec, z, petroMag_u, petroMag_g, petroMag_r, petroMag_i, petroMag_z",
        "where": "class = 'GALAXY' AND z > 0",
    },
    "2": {
        "name": "Stars (RA, DEC, Petrosian Magnitudes)",
        "table": "PhotoPrimary",
        "columns": "objid, ra, dec, petroMag_u, petroMag_g, petroMag_r, petroMag_i, petroMag_z",
        "where": "type = 6",
    },
    "3": {
        "name": "Quasars / QSOs (RA, DEC, Redshift, Class)",
        "table": "SpecPhoto",
        "columns": "objid, ra, dec, z, class, subClass",
        "where": "class = 'QSO'",
    },
    "4": {
        "name": "Custom SQL Query",
        "table": "",
        "columns": "",
        "where": "",
    },
}


# ==============================================================================
# DATA RETRIEVAL FUNCTIONS
# ==============================================================================

def get_sdss_image_aq(ra, dec, band, size):
    """Fetch an SDSS image PrimaryHDU using astroquery.sdss."""
    try:
        coord = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, frame="icrs")
        radius_arcsec = (size * 0.396 / 2.0) * u.arcsec
        imgs_hdulists = SDSS.get_images(coordinates=coord, band=band, radius=radius_arcsec)
        if not imgs_hdulists:
            return None
        for hdulist in imgs_hdulists:
            if hdulist and hdulist[0].data is not None:
                return hdulist[0]
        return None
    except Exception:
        return None


def get_sdss_image_sv(ra, dec, band, size):
    """Fallback image retrieval using astroquery.skyview."""
    try:
        survey_name = f"SDSS{band}".upper()
        hdus = SkyView.get_images(position=f"{ra} {dec}", survey=survey_name, pixels=(size, size))
        if not hdus:
            return None
        for hdu in hdus:
            if hdu.data is not None:
                return hdu
        return None
    except Exception:
        return None


def get_sdss_spectrum_req(plate, mjd, fiberid):
    """Fetch an SDSS DR18 optical spectrum FITS file via HTTP."""
    url = f"{SDSS_SPECTRUM_BASE_URL}spec-{plate:04d}-{mjd}-{fiberid:04d}.fits"
    try:
        response = requests.get(url, timeout=15)
        response.raise_for_status()
        return response.content
    except requests.exceptions.RequestException as e:
        print(f"[Error] Failed to fetch spectrum {plate}-{mjd}-{fiberid}: {e}")
        return None


def get_sdss_catalog_data_req(query):
    """Execute an SQL query against SDSS SkyServer and return an Astropy Table."""
    params = {"cmd": query, "format": "csv"}
    try:
        response = requests.get(SKYSERVER_SQL_BASE_URL, params=params, timeout=30)
        response.raise_for_status()
        return Table.read(StringIO(response.text), format="csv")
    except requests.exceptions.RequestException as e:
        print(f"[Error] Failed to fetch catalog data: {e}")
        return None
    except Exception as e:
        print(f"[Error] Could not parse catalog response: {e}")
        return None


# ==============================================================================
# IMAGE PROCESSING & SAVING HELPERS
# ==============================================================================

def normalize_png(data, target_size):
    """Min-max normalize 2D FITS array to 8-bit grayscale and resize."""
    data_min = np.nanmin(data)
    data_max = np.nanmax(data)
    if data_max == data_min:
        norm = np.zeros_like(data)
    else:
        norm = (data - data_min) / (data_max - data_min)
    norm = np.nan_to_num(norm, nan=0.0)
    return Image.fromarray(np.uint8(255 * norm)).convert("L").resize((target_size, target_size))


def download_images_to_path(ra_decs, band_name, img_size, output_fmt, target_path):
    """Download FITS and/or PNG cutouts for a list of (RA, DEC) coordinates."""
    downloaded_count = 0
    for ra, dec in tqdm(ra_decs, desc="Downloading Images"):
        hdul = get_sdss_image_aq(ra, dec, band_name, img_size)
        if hdul is None:
            hdul = get_sdss_image_sv(ra, dec, band_name, img_size)
        if hdul is None:
            print(f"[Warning] Could not retrieve image for RA={ra:.4f}, DEC={dec:.4f}")
            continue

        try:
            data = hdul.data.astype(float)
            base_name = f"image_RA{ra:.4f}_DEC{dec:.4f}"

            if output_fmt in (2, 3):
                fits_path = os.path.join(target_path, f"{base_name}.fits")
                fits.HDUList([hdul]).writeto(fits_path, overwrite=True)

            if output_fmt in (1, 3):
                if np.nanmax(data) - np.nanmin(data) > 0:
                    png_path = os.path.join(target_path, f"{base_name}.png")
                    normalize_png(data, img_size).save(png_path)
                else:
                    print(f"[Warning] Skipping PNG for RA={ra:.4f}, DEC={dec:.4f} (constant/NaN data).")

            del data, hdul
            gc.collect()
            downloaded_count += 1
        except Exception as e:
            print(f"[Error] Processing image for RA={ra:.4f}, DEC={dec:.4f}: {e}")

    return downloaded_count


def save_single_item(item_data, item_filename, target_path, data_type, output_fmt):
    """Save a single spectrum (FITS bytes) or catalog table (CSV/FITS/JSON)."""
    label = "Spectrum" if data_type == "2" else "Catalog"
    try:
        full_path = os.path.join(target_path, item_filename)
        if data_type == "2":
            with open(full_path, "wb") as f:
                f.write(item_data)
        elif data_type == "3":
            if output_fmt == 1:
                item_data.write(full_path, format="ascii.csv", overwrite=True)
            elif output_fmt == 2:
                item_data.write(full_path, format="fits", overwrite=True)
            elif output_fmt == 3 and isinstance(item_data, bytes):
                with open(full_path, "wb") as f:
                    f.write(item_data)
            else:
                fallback = os.path.splitext(full_path)[0] + ".csv"
                item_data.write(fallback, format="ascii.csv", overwrite=True)
                full_path = fallback

        print(f"[OK] {label} saved to: {full_path}")
        return 1
    except Exception as e:
        print(f"[Error] Saving {label}: {e}")
        return 0


# ==============================================================================
# INTERACTIVE CLI
# ==============================================================================

def main():
    print("=== SDSS Data Downloader (DR18) ===")
    print("Fetch Images, Optical Spectra, or Catalog Data from SDSS.\n")

    print("--- Step 1: Select Data Type ---")
    print("1. Images (object type & galaxy morphology filters)")
    print("2. Spectra (by Plate, MJD, Fiber ID)")
    print("3. Catalog Data (preset queries or custom SQL)")

    data_type_choice = ""
    while data_type_choice not in ("1", "2", "3"):
        data_type_choice = input("Enter your choice (1, 2, or 3): ").strip()

    ra_decs_list = []
    output_format_choice = None
    image_size = DEFAULT_IMAGE_SIZE
    image_band = DEFAULT_IMAGE_BAND
    plate = mjd = fiberid = None
    catalog_sql_query = ""

    print("\n--- Step 2: Data Parameters ---")
    if data_type_choice == "1":
        for key, val in OBJECT_TYPE_MAP_IMAGES.items():
            print(f"{key}. {val['name']}")
        obj_choice = ""
        while obj_choice not in OBJECT_TYPE_MAP_IMAGES:
            obj_choice = input(f"Select object type ({'/'.join(OBJECT_TYPE_MAP_IMAGES)}): ").strip()

        where_clause = OBJECT_TYPE_MAP_IMAGES[obj_choice]["sql_condition"]
        if obj_choice == "1":
            print("\nGalaxy morphology filter:")
            for key, val in MORPHOLOGY_TYPE_MAP.items():
                print(f"{key}. {val['name']}")
            morph_choice = ""
            while morph_choice not in MORPHOLOGY_TYPE_MAP:
                morph_choice = input(f"Select morphology ({'/'.join(MORPHOLOGY_TYPE_MAP)}): ").strip()
            where_clause = f"type = 3 AND {MORPHOLOGY_TYPE_MAP[morph_choice]['sql_condition']}"

        while True:
            try:
                num_items = int(input("Number of images to download (e.g., 20): "))
                if num_items > 0:
                    break
            except ValueError:
                pass
            print("Please enter a positive integer.")

        sql_query = f"SELECT TOP {num_items} ra, dec FROM PhotoPrimary WHERE {where_clause}"
        print(f"\nQuerying SkyServer: {sql_query}")
        coords_table = get_sdss_catalog_data_req(sql_query)
        if coords_table is None or "ra" not in coords_table.colnames or "dec" not in coords_table.colnames:
            print("[Error] Could not retrieve valid RA/DEC coordinates.")
            return

        ra_decs_list = [(float(row["ra"]), float(row["dec"])) for row in coords_table]
        if not ra_decs_list:
            print("Query returned no objects.")
            return
        print(f"Found {len(ra_decs_list)} targets.")

        while True:
            try:
                image_size = int(input(f"Image size in pixels [default {DEFAULT_IMAGE_SIZE}]: ") or DEFAULT_IMAGE_SIZE)
                if image_size > 0:
                    break
            except ValueError:
                pass
            print("Please enter a positive integer.")

        image_band = input(f"SDSS Band ({'/'.join(SUPPORTED_IMAGE_BANDS)}) [default: {DEFAULT_IMAGE_BAND}]: ").strip().lower() or DEFAULT_IMAGE_BAND
        while image_band not in SUPPORTED_IMAGE_BANDS:
            image_band = input(f"Invalid band. Choose from {', '.join(SUPPORTED_IMAGE_BANDS)}: ").strip().lower()

        while output_format_choice not in (1, 2, 3):
            try:
                output_format_choice = int(input("Save format (1=PNG | 2=FITS | 3=Both): ").strip())
            except ValueError:
                pass

    elif data_type_choice == "2":
        while True:
            try:
                plate = int(input("Plate number (e.g., 2000): "))
                mjd = int(input("MJD (e.g., 53400): "))
                fiberid = int(input("Fiber ID (e.g., 100): "))
                if plate > 0 and mjd > 0 and fiberid >= 0:
                    break
            except ValueError:
                pass
            print("Please enter valid non-negative integers.")
        output_format_choice = 2

    elif data_type_choice == "3":
        for key, val in CATALOG_DATA_MAP.items():
            print(f"{key}. {val['name']}")
        cat_choice = ""
        while cat_choice not in CATALOG_DATA_MAP:
            cat_choice = input(f"Select catalog type ({'/'.join(CATALOG_DATA_MAP)}): ").strip()

        if cat_choice == "4":
            while not catalog_sql_query:
                catalog_sql_query = input("Enter SkyServer SQL query: ").strip()
        else:
            info = CATALOG_DATA_MAP[cat_choice]
            while True:
                try:
                    num_items = int(input("Number of rows to download (e.g., 1000): "))
                    if num_items > 0:
                        break
                except ValueError:
                    pass
                print("Please enter a positive integer.")
            catalog_sql_query = f"SELECT TOP {num_items} {info['columns']} FROM {info['table']}"
            if info["where"]:
                catalog_sql_query += f" WHERE {info['where']}"
            print(f"\nConstructed SQL Query: {catalog_sql_query}")

        while output_format_choice not in (1, 2, 3):
            try:
                output_format_choice = int(input("Save format (1=CSV | 2=FITS | 3=JSON): ").strip())
            except ValueError:
                pass

    print("\n--- Step 3: Storage Location ---")
    folder_name = ""
    while not folder_name:
        folder_name = input("Output folder name or path (e.g., sdss_downloads): ").strip()

    valid_dests = ["1", "3"]
    print("1. Colab /content")
    print("2. Google Drive" + (" (Colab only)" if COLAB_ENV else " (Unavailable locally)"))
    print("3. Local directory")
    if COLAB_ENV:
        valid_dests.extend(["2", "4"])
        print("4. Direct browser download (Colab only)")

    dest_choice = ""
    while dest_choice not in valid_dests:
        dest_choice = input(f"Choose destination ({'/'.join(valid_dests)}): ").strip()

    item_data = None
    item_filename = ""

    if data_type_choice == "2":
        item_data = get_sdss_spectrum_req(plate, mjd, fiberid)
        if item_data is None:
            return
        item_filename = f"spectrum_{plate}-{mjd}-{fiberid}.fits"
    elif data_type_choice == "3":
        catalog_table = get_sdss_catalog_data_req(catalog_sql_query)
        if catalog_table is None:
            return
        if output_format_choice == 1:
            item_data, item_filename = catalog_table, "catalog_data.csv"
        elif output_format_choice == 2:
            item_data, item_filename = catalog_table, "catalog_data.fits"
        elif output_format_choice == 3:
            records = catalog_table.to_pandas().to_dict(orient="records")
            item_data = json.dumps(records, ensure_ascii=False, indent=4).encode("utf-8")
            item_filename = "catalog_data.json"

    if dest_choice == "1":
        save_path = f"/content/{folder_name}"
    elif dest_choice == "2":
        if not os.path.exists("/content/drive/MyDrive"):
            drive.mount("/content/drive")
        save_path = f"/content/drive/MyDrive/{folder_name}"
    else:
        save_path = folder_name

    os.makedirs(save_path, exist_ok=True)

    if data_type_choice == "1":
        count = download_images_to_path(ra_decs_list, image_band, image_size, output_format_choice, save_path)
    else:
        count = save_single_item(item_data, item_filename, save_path, data_type_choice, output_format_choice)

    if dest_choice == "4" and COLAB_ENV and count > 0:
        if data_type_choice == "1":
            zip_name = f"{folder_name}_sdss_images.zip"
            os.system(f"zip -r {zip_name} {save_path}")
            files.download(zip_name)
        else:
            files.download(os.path.join(save_path, item_filename))

    print(f"\nDone. Successfully processed {count} item(s). Saved in: {save_path}")


if __name__ == "__main__":
    main()
