"""Shared sequence-feature conventions used by analysis and design."""
import re

SCHEMA_VERSION = "imgt_v2"


def family_label(positions, sequence=None):
    """Repertoire count classes; these labels do not identify disulfide bonds."""
    at = lambda p: positions.get(p, positions.get(str(p), '-'))
    if at(50) == 'L':
        return 'VH_like'
    if at(52) == 'W':
        return 'VHH_W52'
    if sequence is None:
        sequence = ''.join(positions.values())
    count_class = 'C4' if sequence.count('C') >= 4 else 'C2'
    return f'{at(42)}_{count_class}' if at(42) in ('F','Y') else 'Other_VHH'


def imgt_base(label):
    match = re.match(r"^(\d+)", str(label))
    return int(match.group(1)) if match else -1


def ordered_region(positions, start, end):
    """Extract from a numbering map in sequence order, including insertions.

    Numberers emit positions in sequence order. Do not sort CDR3 insertion
    identifiers: the 112-side insertion order is reversed under IMGT.
    """
    return "".join(aa for pos, aa in positions.items()
                   if start <= imgt_base(pos) <= end and aa not in ("", "-"))


def cdr3_features(sequence):
    length = len(sequence)
    charge = sum(aa in "RKH" for aa in sequence) - sum(aa in "DE" for aa in sequence)
    cysteines = sequence.count("C")
    return {
        "cdr3_len": "short" if length <= 8 else "medium" if length <= 14 else "long",
        "cdr3_charge": "positive" if charge >= 2 else "negative" if charge <= -2 else "neutral",
        "cdr3_cys": "no_cys" if cysteines == 0 else "one_cys" if cysteines == 1 else "multi_cys",
        "cdr3_end": sequence[-3:],
        "cdr3[-1]": sequence[-1] if sequence else "",
        "cdr3[-2]": sequence[-2] if length >= 2 else "",
        "cdr3[-3]": sequence[-3] if length >= 3 else "",
    }
