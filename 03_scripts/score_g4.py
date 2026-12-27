import pandas as pd
import numpy as np
from pathlib import Path

# Target repeat expansion loci and their canonical motifs
LOCI = {
    "HTT (CAG)": "CAG",
    "DMPK (CTG)": "CTG",
    "FMR1 (CGG)": "CGG",
    "FXN (GAA)": "GAA",
    "C9orf72 (GGGGCC)": "GGGGCC",
}

REPEAT_COUNTS = [10, 20, 30, 40, 60, 100, 150, 200, 250]
WINDOW = 25

def g4hunter_base_scores(seq: str) -> list:
    """Compute G4Hunter-style per-base scores based on G/C run length."""
    n = len(seq)
    scores = [0.0] * n
    i = 0
    while i < n:
        ch = seq[i]
        if ch in ("G", "C"):
            j = i
            while j < n and seq[j] == ch:
                j += 1
            run_len = min(j - i, 4)
            val = float(run_len) if ch == "G" else -float(run_len)
            for k in range(i, j):
                scores[k] = val
            i = j
        else:
            i += 1
    return scores

def max_window_g4_score(seq: str, window: int = 25) -> float:
    scores = g4hunter_base_scores(seq)
    if len(scores) < window:
        return abs(float(np.mean(scores)))
    arr = np.array(scores, dtype=float)
    kernel = np.ones(window) / window
    win_means = np.convolve(arr, kernel, mode="valid")
    return float(np.max(np.abs(win_means)))

rows = []
for locus, motif in LOCI.items():
    for count in REPEAT_COUNTS:
        seq = motif * count
        gc_pct = 100.0 * (seq.count("G") + seq.count("C")) / len(seq)
        max_g4 = max_window_g4_score(seq, WINDOW)
        rows.append({
            "Locus": locus,
            "Motif": motif,
            "Repeat_Count": count,
            "Sequence_Length_bp": len(seq),
            "GC_Percent": round(gc_pct, 2),
            "Max_G4_Score": round(max_g4, 3),
        })

out_path = Path("02_data/processed/repeat_stability_scores.csv")
out_path.parent.mkdir(parents=True, exist_ok=True)
df = pd.DataFrame(rows)
df.to_csv(out_path, index=False)
print(f"Saved {len(df)} rows to {out_path}")
