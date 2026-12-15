# E91 V7 numerical material

This directory accompanies the E91 manuscript. It contains the figure used
in the article and a reproduction of the manuscript's numerical enclosure.

- `certified_band.pdf` is the original figure included in V7.
- `reproduce.py` implements the formulas stated in V7. It uses 160-bit ball
  arithmetic and the analytic tail bounds to verify the interval for the
  initial Bell value.
- `table.csv` gives the six tabulated rows with outward rounding.
- `band_samples.csv` gives outward-rounded samples of the same enclosure at
  501 coupling values between zero and one half.

Run `python -m pip install -r requirements.txt` in a Python environment,
then run `python reproduce.py`. This regenerates both CSV files.

The script was written from the formulas in V7 for this package. The band
bounds the Bell value for the smooth pulse. The finite-matrix CAR check
described in the article is outside the scope of this script.
