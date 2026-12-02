"""Extract radio measurements, redshift, identifiers, and classifications.

Run with: python3 script/strip_radio.py
Requires astropy. Paths are resolved relative to this project's directory.
FITS masked values are written as empty CSV fields; other sentinel values and
the original coordinate convention are preserved.
Columns retain their source types during extraction, including text labels.
CSV stores text representations and does not embed a data-type schema.
"""

from pathlib import Path

from astropy.table import Table


RADIO_COLUMNS = [
    "Radio_ID",
    "RA",
    "DEC",
    "RA_err",
    "DEC_err",
    "E_Maj_radio",
    "E_Min_radio",
    "PA",
    "Peak_flux",
    "Isl_rms",
    "Total_flux",
    "E_Total_flux",
    "redshift",
    "sour_id",
    "radiativeagn",
    "radioagn",
    "classification",
]


def main():
    root = Path(__file__).resolve().parents[1]
    source = root / "data" / "multiwavelength_uGMRTB3_catalog.fits"
    destination = root / "data" / "radio-cat.csv"
    catalogue = Table.read(source, hdu=1)
    radio = catalogue[RADIO_COLUMNS]
    radio.write(destination, format="ascii.csv", overwrite=True)
    print(f"Wrote {len(radio):,} rows and {len(radio.colnames)} columns to {destination}")


if __name__ == "__main__":
    main()
