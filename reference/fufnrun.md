# Run Optimx Using RFO Data

Use the information in an RFO file to run methods from optimx on the
numbered Moré–Garbow–Hillstrom problems and report the results.

## Usage

``` r
fufnrun(filename = "RFO.txt")
```

## Arguments

- filename:

  Path to the RFO specification file.

## Details

The four lines specify the report path, problem numbers, quoted method
names, and a bounds flag (`TRUE` or `FALSE`). Problems run in increasing
order. Methods retain their first occurrence. Relative paths are
resolved from the working directory.

The report must differ from the input file. An existing report is
replaced only after the run completes, including when a solver returns a
failure code. If an error interrupts a run with a new report, the
partial log remains available.
