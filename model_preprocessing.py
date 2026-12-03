"""Shared sequence transforms used by notebooks and saved pipelines."""

import numpy as np
import math
from collections import Counter
from itertools import combinations_with_replacement


def nac_features(sequences):
    """A/C/G/T percentages in the iFeatureOmega NAC column order."""
    return np.array([
        [seq.count(base) / len(seq) * 100 for base in "ACGT"]
        for seq in sequences
    ]).reshape(-1, 4)


def mmi_feature_names():
    return [
        "MMI_" + "".join(letters)
        for size in [2, 3]
        for letters in combinations_with_replacement("ACGT", size)
    ]


def mmi_features(sequences):
    """Reproduce the installed iFeatureOmegaCLI 1.0.2 DNA _MMI formula."""
    rows = []
    for seq in sequences:
        length = len(seq)
        if length < 3 or any(base not in "ACGT" for base in seq):
            raise ValueError("MMI input must contain at least three A/C/G/T bases.")
        f1 = {base: seq.count(base) / length for base in "ACGT"}
        f2 = Counter("".join(sorted(seq[i:i+2])) for i in range(length - 1))
        f3 = Counter("".join(sorted(seq[i:i+3])) for i in range(length - 2))
        for key in f2:
            f2[key] /= length - 1
        for key in f3:
            f3[key] /= length - 2
        values = []
        for letters in combinations_with_replacement("ACGT", 2):
            a, b = letters
            p = f2[a+b]
            denominator = f1[a] * f1[b]
            values.append(p * math.log(p / denominator) if p and denominator else 0.0)
        for letters in combinations_with_replacement("ACGT", 3):
            a, b, c = letters
            pair = f2[a+b]
            denominator = f1[a] * f1[b]
            term1 = pair * math.log(pair / denominator) if pair and denominator else 0.0
            ratio2 = f2[a+c] / f1[c] if f1[c] else 0.0
            ratio3 = f3[a+b+c] / f2[b+c] if f2[b+c] else 0.0
            term2 = ratio2 * math.log(ratio2) if ratio2 else 0.0
            term3 = ratio3 * math.log(ratio3) if ratio3 else 0.0
            values.append(term1 + term2 - term3)
        rows.append(values)
    return np.array(rows).reshape(-1, 30)


def nac_mmi_features(sequences):
    sequences = list(sequences)
    return np.hstack([nac_features(sequences), mmi_features(sequences)])


def gc_content(seq):
    return (seq.count("G") + seq.count("C")) / len(seq) * 100


def gc_features(sequences):
    return np.array([gc_content(seq) for seq in sequences]).reshape(-1, 1)

# Encode supplied positions as A/C/G/T binary indicators.
# Preserve supplied orientation; no TSS or strand realignment.
def one_hot_features(sequences):
    rows = []
    for sequence in sequences:
        if len(sequence) != 81:
            raise ValueError("One-hot input must contain exactly 81 bases.")
        values = []
        for base in sequence:
            if base not in "ACGT":
                raise ValueError("One-hot input must contain only A/C/G/T.")
            for expected in "ACGT":
                values.append(int(base == expected))
        rows.append(values)
    return np.array(rows, dtype=np.uint8).reshape(-1, 81 * 4)
