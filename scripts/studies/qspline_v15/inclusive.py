"""Fit a single response for v15 muons, preserving actual pixel labels in tests."""

from fit import fit

if __name__ == "__main__":
    fit("combined200", inclusive=True)
