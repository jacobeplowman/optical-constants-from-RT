Put your measured data files in this folder.

Format: a CSV file with ONE header row. One column of wavelength (nm, um, eV or cm-1) and one column each for
T and/or R (in percent 0-100, or as fractions 0-1). Extra columns are ignored. Lines starting with # are ignored.
Rows may be in any order. Then write the file name and the column headers at the top of the run file:

    DATA_FILE = "my_sample.csv"
    WAVELENGTH_COLUMN = "wavelength_nm"
    T_COLUMN = "T_percent"
    R_COLUMN = "R_percent"

Files here now (all SIMULATED from known parameters; no measured data is in this repository):
  example_synthetic_TCO_on_glass.csv     example 1: T and R of a 250 nm conducting film on glass (make_example_data.py)
  example_T_only_bare_glass.csv          T-only example: bare 3.2 mm glass (make_example_T_only_data.py)
  example_T_only_film_on_glass.csv       T-only example: 60 nm conducting film on that glass (make_example_T_only_data.py)
