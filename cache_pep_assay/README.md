This directory holds the IEDB records retrieved by scripts/61_iedb_retrieve_with_assay.py on
24 December 2026: twenty files, one per organism group, 76,930 rows and 76,874 distinct structure
identifiers.

The records are included in this deposit rather than withheld. The IEDB terms of use state that
NIAID places no restrictions on the use or distribution of the data contained within the IEDB, and
request acknowledgement in subsequent use, which is given in the manuscript and in the citation of
the database. Including them matters here because scripts 45, 52, 62, 64 and 66 read this directory:
without it the epitope analysis cannot be rerun from a clone, and a fresh retrieval against the live
API returns a different record set as curation proceeds, so the reported values would not reproduce.

results/iedb_assay_manifest.json records, per organism group, the record count, the count with a
positive assay and the retrieval date, so a reader who does prefer to retrieve afresh can see how
their set differs from ours before comparing numbers.
