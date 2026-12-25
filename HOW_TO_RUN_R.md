# Running the verification on your own computer

The whole check is base R. No R package is installed and none is downloaded, so
nothing can break because a package version moved. A complete run takes about
one minute.

## Step 1. Install R, once

Open Terminal (press Command and the space bar, type Terminal, press Return)
and run:

    /bin/bash -c "$(curl -fsSL https://raw.githubusercontent.com/Homebrew/install/HEAD/install.sh)"
    brew install --cask r

If you already have Homebrew, only the second line is needed. If you would
rather not use Homebrew, download the installer for Apple silicon from
https://cran.r-project.org/bin/macosx/ and open it.

Check that it worked:

    Rscript --version

You should see a version number. Anything from R 4.0 upward is fine.

## Step 2. Unpack the deposit

In Terminal, go to the folder holding the archive and unpack it:

    cd /path/to/the/folder/holding/the/downloaded/archive
    unzip -q antigen-selection-reproducibility.zip
    cd antigen-selection-reproducibility

## Step 3. Run everything

    bash run_verification.sh

The script prints five blocks and a verdict. Expect this:

    [1/5] MANIFEST verified: every file matches its recorded checksum.
    [2/4] 566 deterministic comparisons, 0 disagreements
    [3/4] a table of bootstrap differences, each within about two standard errors
    [4/5] 6 passed, 0 failed
    [5/5] 2232 fields compared, 0 disagreements
          ALL CHECKS PASSED

If the last line reads ALL CHECKS PASSED, the deposited numbers reproduce on
your machine from the deposited data, in a second language, with no packages.

## Step 4, optional. Run the slow version

The bootstrap block uses 300 resamples on four antigens by default, which keeps
the run near a minute. For the full panel at 4,000 resamples:

    BOOT_B=4000 BOOT_AG=all bash run_verification.sh

That takes roughly forty minutes. It is the same computation, with smaller
Monte Carlo error.

## What each block checks

Block 1 confirms that no file in the deposit has changed since the manifest was
written.

Block 2 recomputes every deterministic quantity in base R, from the sequence
data, and compares all 566 values against the Python results. These must agree
exactly, and the script reports a disagreement count rather than a tolerance.

Block 3 recomputes the bootstrap quantities with R's own random number
generator. These cannot agree exactly, because each language draws its own
resamples. The script prints the difference beside the Monte Carlo standard
error so you can see that the difference is noise and not disagreement.

Block 4 checks the three analyses added in December 2026: that a rank
correlation between two tie-breaks of one identical score vector is 1 when no
values are tied and averages zero when all are, that relative entropy against a
uniform background reproduces the entropy ordering exactly, which is why the
uniform background is not reported as a separate background, that changing the
background moves the selected tier, and that the resolution threshold falls as
the persistence parameter rises.

## If something fails

A MANIFEST mismatch means a file was edited or the archive was unpacked twice
into the same place. Unpack a fresh copy into an empty folder.

A disagreement in block 2 is the one that matters. Send the file
results/r_verification_local.tsv, which names the antigen, the field and both
values for every row.

A large difference in block 3, meaning several times the printed standard
error, is worth reporting. A difference of one or two standard errors is
expected.

## Raising the resample counts

The default run checks every deterministic quantity exactly and the stochastic
ones at low resample counts, which takes under a minute. To raise them:

    BOOT_B=1000 BOOT_AG=all MS_B=400 bash run_verification.sh

Block 3 then compares the single-score bootstrap over all 31 antigens, and
block 5 adds the five-score bootstrap of rank-biased overlap. Expect about
half an hour. No R packages are needed at any setting.
