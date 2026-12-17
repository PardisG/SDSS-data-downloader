# SDSS Data Downloader

A standalone Python CLI utility for querying and downloading galaxy images, optical spectra, and catalog tables from the **Sloan Digital Sky Survey (SDSS DR18)** via `astroquery` and the SDSS SkyServer SQL API.

**Author:** Pardis Garavand (M.Sc. Candidate in Astronomy & Astrophysics, Kharazmi University)

## Features
- **Images:** Query SDSS objects (Galaxies, Stars, QSOs) from `PhotoPrimary` with optional galaxy morphology filtering (`fracDeV_r` for elliptical-like vs. spiral-like samples) and download cutouts as `FITS`, normalized `PNG`, or both (with automatic `SkyView` fallback).
- **Spectra:** Download DR18 optical spectra in `FITS` format by Plate, MJD, and Fiber ID.
- **Catalogs:** Export tabular catalogs (`CSV`, `FITS`, or `JSON`) using preset astronomical queries (`SpecPhoto` / `PhotoPrimary`) or custom SkyServer SQL.
- **Flexible Storage:** Runs locally or seamlessly inside Google Colab / Google Drive.

## Installation

```bash
git clone [https://github.com/PardisG/SDSS-data-downloader.git](https://github.com/PardisG/SDSS-data-downloader.git)
cd SDSS-data-downloader
pip install -r requirements.txt
```

## Usage

```bash
python sdss_downloader.py
```

Follow the interactive prompts to choose the data type (Images, Spectra, or Catalogs), filters, output format, and destination directory.

## License
Distributed under the GNU General Public License v3.0. See `LICENSE` for details.
