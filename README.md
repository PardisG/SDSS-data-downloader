# SDSS Data Downloader

A standalone Python CLI and notebook utility for querying and downloading galaxy images, optical spectra, and catalog tables from the **Sloan Digital Sky Survey (SDSS DR18)** via `astroquery` and the SDSS SkyServer SQL API.

**Author:** Pardis Garavand (M.Sc. Candidate in Astronomy & Astrophysics, Kharazmi University)

## Features
- **Images:** Query SDSS objects (Galaxies, Stars, QSOs) with optional galaxy morphology filtering (`fracDeV_r` for elliptical-like vs. spiral-like samples) and download cutouts in `FITS`, normalized `PNG`, or both (with `SkyView` fallback).
- **Spectra:** Fetch optical spectra in `FITS` format by Plate, MJD, and Fiber ID.
- **Catalogs:** Download structured tabular catalogs (`CSV`, `FITS`, or `JSON`) using preset astronomical queries or custom SkyServer SQL.
- **Environment-Aware Storage:** Works locally or inside Google Colab / Google Drive.

## Installation

```bash
git clone [https://github.com/PardisG/SDSS-data-downloader.git](https://github.com/PardisG/SDSS-data-downloader.git)
cd SDSS-data-downloader
pip install -r requirements.txt
