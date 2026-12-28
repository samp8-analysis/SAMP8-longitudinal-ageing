"""
Calculate Y-maze alternation from ezTrack location output.

Reads the frame-by-frame ``*_LocationOutput.csv`` files written by ezTrack's
LocationTracking_BatchProcess workflow and calculates, for each video:

  * total arm entries
  * spontaneous alternations (overlapping triplets containing all three arms)
  * percentage alternation = alternations / (entries - 2) * 100

Definition of an arm entry
--------------------------
An entry is a change of location from one arm ROI to a *different* arm ROI.
Frames outside every ROI (e.g. the central junction, "non_roi") and frames
in overlapping ROIs (labelled e.g. "left_right") are ignored, and
consecutive repeats of the same arm are collapsed. A mouse that leaves an arm
via the junction and re-enters the SAME arm is therefore not counted as a new
entry. This differs from manual scoring (every four-paw entry), so entry
counts are not directly comparable between the two methods.

Usage
-----
    python ymaze_alternation.py /path/to/folder --out ymaze_results_summary.csv
"""

import argparse
import glob
import os

import pandas as pd

DEFAULT_ROIS = ("left", "right", "centre")
MIN_ENTRIES = 5  # Flag recordings with fewer than five detected entries


def entry_sequence(df, valid_rois=DEFAULT_ROIS):
    """Return the ordered list of arm entries from a LocationOutput dataframe."""
    is_transition = df["ROI_transition"].astype(str).str.lower().isin(["true", "1"])
    locations = df.loc[is_transition, "ROI_location"].astype(str).str.lower().tolist()
    locations = [x for x in locations if x in valid_rois]

    entries = []
    for arm in locations:
        if not entries or arm != entries[-1]:
            entries.append(arm)
    return entries


def count_alternations(entries):
    """Count overlapping triplets of consecutive entries that contain all three arms."""
    return sum(len(set(entries[i:i + 3])) == 3 for i in range(len(entries) - 2))


def calc_ymaze_alternation(csv_path, valid_rois=DEFAULT_ROIS, min_entries=MIN_ENTRIES):
    df = pd.read_csv(csv_path)
    entries = entry_sequence(df, valid_rois)
    alternations = count_alternations(entries)
    possible = len(entries) - 2
    pct = round(alternations / possible * 100, 2) if possible > 0 else float("nan")
    return {
        "csv": os.path.basename(csv_path),
        # Retain frame information to check the observation window
        "start_frame": int(df["Start_Frame"].iloc[0]) if "Start_Frame" in df else None,
        "n_frames": len(df),
        "entries": len(entries),
        "alternations": alternations,
        "percent_alternation": pct,
        "meets_min_entries": len(entries) >= min_entries,
    }


def summarise_folder(folder, out_csv=None, valid_rois=DEFAULT_ROIS):
    paths = sorted(glob.glob(os.path.join(folder, "*_LocationOutput.csv")))
    results = []
    for path in paths:
        try:
            results.append(calc_ymaze_alternation(path, valid_rois))
        except Exception as err:  # keep going, but report which file failed
            print(f"ERROR on {os.path.basename(path)}: {err}")
    out = pd.DataFrame(results)
    if out_csv:
        out.to_csv(out_csv, index=False)
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    parser.add_argument("folder", help="folder containing *_LocationOutput.csv files")
    parser.add_argument("--out", default="ymaze_results_summary.csv")
    args = parser.parse_args()
    print(summarise_folder(args.folder, args.out).to_string(index=False))
