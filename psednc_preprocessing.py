"""PseDNC compatible with the recorded iFeatureOmegaCLI 1.0.2 export."""
import numpy as np

PROPERTY_NAMES = ("Twist", "Tilt", "Roll", "Shift", "Slide", "Rise")
DINUCLEOTIDES = tuple(a + b for a in "ACGT" for b in "ACGT")
PROPERTY_VALUES = {'Twist': [0.063, 1.502, 0.783, 1.071, -1.376, 0.063, -1.664, 0.783, -0.081, -0.081, 0.063, 1.502, -1.233, -0.081, -1.376, 0.063], 'Tilt': [0.502, 0.502, 0.359, 0.215, -1.364, 1.077, -1.22, 0.359, 0.502, 0.215, 1.077, 0.502, -2.368, 0.502, -1.364, 0.502], 'Roll': [0.09, 1.19, -0.28, 0.83, -1.01, -0.28, -1.38, -0.28, 0.09, 2.3, -0.28, 1.19, -1.38, 0.09, -1.01, 0.09], 'Shift': [1.587, 0.126, 0.679, -1.019, -0.861, 0.56, -0.822, 0.679, 0.126, -0.348, 0.56, 0.126, -2.243, 0.126, -0.861, 1.587], 'Slide': [0.111, 1.289, -0.241, 2.513, -0.623, -0.822, -0.287, -0.241, -0.394, 0.646, -0.822, 1.289, -1.511, -0.394, -0.623, 0.111], 'Rise': [-0.109, 1.044, -0.623, 1.171, -1.254, 0.242, -1.389, -0.623, 0.711, 1.585, 0.242, 1.044, -1.389, 0.711, -1.254, -0.109]}
PROPERTY_SOURCE_SHA256 = "ee2341d2de5b6b98ae009251780c27f8be76af8010de33dc1455f025de2b6d2e"
PSEDNC_NAMES = tuple("PseDNC_" + pair for pair in DINUCLEOTIDES) + tuple("PseDNC_lamada_" + str(i) for i in range(1, 4))

def psednc_features(sequences):
    rows = []
    index = {pair: i for i, pair in enumerate(DINUCLEOTIDES)}
    for sequence in sequences:
        if not isinstance(sequence, str) or len(sequence) != 81 or any(base not in "ACGT" for base in sequence):
            raise ValueError("Expected an 81 bp uppercase A/C/G/T sequence.")
        pairs = [sequence[i:i + 2] for i in range(len(sequence) - 1)]
        frequency = {pair: 0 for pair in DINUCLEOTIDES}
        for pair in pairs:
            frequency[pair] += 1
        theta = []
        for lag in range(1, 4):
            total = 0.0
            for i in range(len(pairs) - lag):
                correlation = 0.0
                for prop in PROPERTY_NAMES:
                    correlation += (PROPERTY_VALUES[prop][index[pairs[i]]] - PROPERTY_VALUES[prop][index[pairs[i + lag]]]) ** 2
                total += correlation / len(PROPERTY_NAMES)
            theta.append(total / (len(pairs) - lag))
        denominator = 1 + 0.05 * sum(theta)
        rows.append([frequency[pair] / len(pairs) / denominator for pair in DINUCLEOTIDES] +
                    [0.05 * value / denominator for value in theta])
    return np.asarray(rows, dtype=float).reshape(-1, 19)
