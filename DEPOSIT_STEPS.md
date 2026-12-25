# Depositing this analysis on GitHub and Zenodo

Two routes are given. The browser route needs no terminal. Follow one of them,
not both. Nothing here is published until you do it, and no step should be run
until the manuscript author list is final.

## Before you start

1. Open `MANIFEST.sha256` and confirm it is the most recent version. It must be
   regenerated last, after every other change, or it will not match.
2. Confirm `CITATION.cff` and `.zenodo.json` carry the final author list,
   affiliations and ORCID identifiers.
3. Decide the version number. The first public release is `v1.0.0`.

## Route A: browser only, no terminal

### GitHub

1. Sign in to github.com and choose New repository.
2. Name it `antigen-selection-reproducibility`. Set it to Public. Do not add a README,
   licence or .gitignore, because this folder already contains them.
3. On the empty repository page choose "uploading an existing file".
4. Drag the whole contents of this folder into the browser window. Keep the
   folder structure. The folder is about 38 MB across 283 files, the largest
   single file being 6.6 MB, so this works but is slow and easy to get wrong.
   Route B is the better choice at this size.
5. Commit directly to the `main` branch with the message
   `v1.0.0: analysis code, data provenance and results`.
6. Go to Releases, then "Create a new release". Tag `v1.0.0`, title
   `v1.0.0`, and publish.

### Zenodo

1. Sign in to zenodo.org with your GitHub account.
2. Open the GitHub tab in your Zenodo account settings and switch the
   `antigen-selection-reproducibility` repository to On.
3. Back on GitHub, create the release as in step 6 above. If you already
   created it before switching Zenodo on, delete that release and create it
   again, because Zenodo only captures releases made after the switch.
4. Zenodo mints a DOI automatically within a few minutes. It issues two: a
   concept DOI that always points to the newest version, and a version DOI for
   `v1.0.0`. Cite the version DOI in the manuscript.
5. Open the Zenodo record and confirm the metadata was taken from
   `.zenodo.json`. Correct the author list there if anything is missing.

Note: a release created through the GitHub integration cannot have its DOI
reserved in advance. If you need the DOI before the release exists, create the
Zenodo upload manually instead, reserve the DOI, then attach the archive.

## Route B: terminal, recommended

The archive ships without git history, so this initialises a fresh repository.
If the GitHub repository already exists and has commits, clone it instead and
copy these files over the clone, or the push will be rejected.

```
cd antigen-selection-reproducibility
git init
git add .
git commit -m "v1.0.0: analysis code, data provenance and results"
git branch -M main
git remote add origin https://github.com/<your-account>/antigen-selection-reproducibility.git
git push -u origin main
git tag -a v1.0.0 -m "v1.0.0"
git push origin v1.0.0
```

Then follow the Zenodo steps above from step 1.

## After the DOI resolves

1. Open the DOI in a browser and confirm it resolves to the record. Do not
   write a DOI into the manuscript before it resolves.
2. Replace the placeholder in the manuscript Data availability statement with
   the version DOI.
3. Record the DOI, the release tag and the date in the project folder.

## If you add anything later

Change the files, regenerate `MANIFEST.sha256` last, raise the version in
`CITATION.cff` and `.zenodo.json`, and cut a new release. Zenodo will mint a
new version DOI under the same concept DOI.
