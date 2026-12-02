"""Reading a summary-statistics table and aligning its alleles to a reference panel.
Used by raiss_io.py (prep) and make_masked.py.

Alleles are compared in upper case.  A SNP is usable when both allele pairs (the study's and
the panel's) are two different bases among A, C, G, T that are not complementary (A/T and C/G
are strand-ambiguous) and the pairs match in one of the four orientations: same, same on the
other strand, swapped, swapped on the other strand.  The sign of Z is flipped when swapped.
"""
import numpy as np
import pandas as pd

_CODE = {'A': 0, 'C': 1, 'G': 2, 'T': 3}


def encode(arr):
    """allele strings -> codes (A, C, G, T -> 0..3, upper-cased; anything else, including missing -> 4)"""
    return np.array([_CODE.get(u.upper(), 4) if isinstance(u, str) else 4 for u in np.asarray(arr, dtype=object)],
                    dtype=np.int8).reshape(-1)


def _valid(a1, a2):
    return (a1 < 4) & (a2 < 4) & (a1 != a2) & (a2 != 3 - a1)


def align(a1, a2, r1, r2):
    """(keep, flip) for allele codes a1, a2 of the data and r1, r2 of the reference"""
    c1, c2 = np.where(r1 < 4, 3 - r1, r1), np.where(r2 < 4, 3 - r2, r2)
    unswapped = ((a1 == r1) & (a2 == r2)) | ((a1 == c1) & (a2 == c2))
    swapped = ((a1 == r2) & (a2 == r1)) | ((a1 == c2) & (a2 == c1))
    return _valid(a1, a2) & _valid(r1, r2) & (unswapped | swapped), swapped


def read(path, required=('SNP', 'A1', 'A2', 'Z'), optional=(), strings=('SNP', 'A1', 'A2', 'CHR')):
    """A white-space separated table with the `required` columns and those of `optional` that the
    file has.  Identifier and allele columns are read as strings ('NA' and '' are missing)."""
    head = list(pd.read_csv(path, sep=r'\s+', nrows=0).columns)
    for c in required:
        if c not in head:
            raise ValueError('%s: column %s not found' % (path, c))
    use = list(required) + [c for c in optional if c in head and c not in required]
    return pd.read_csv(path, sep=r'\s+', usecols=use, dtype={c: str for c in strings if c in use},
                       keep_default_na=False, na_values=['NA', ''])
