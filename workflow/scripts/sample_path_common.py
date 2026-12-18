"""Helpers shared by the Stage 2b scripts and their tests."""

import re

GENE = re.compile(r"^(.+?)_\d+_")


def gene_of(template):
    """ResFinder template <gene>_<variant>_<accession> -> <gene>."""
    match = GENE.match(template)
    return match.group(1) if match else template
