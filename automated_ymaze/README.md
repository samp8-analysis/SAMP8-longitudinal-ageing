# Automated Y-maze analysis

Python code developed to investigate automated Y-maze scoring using ezTrack (Pennington et al., 2019).

## Contents

- `LocationTracking_BatchProcess_YMaze.ipynb` — video preprocessing, location tracking and ROI definition.
- `ymaze_alternation.py` — arm-entry extraction and spontaneous alternation calculations.
- `video_params_example.csv` — example video-specific start times.
- `requirements.txt` — Python dependencies.

## Usage

Install the required packages:

```bash
pip install -r requirements.txt
```

Obtain `LocationTracking_Functions.py` from the [ezTrack repository](https://github.com/denisecailab/ezTrack) and place it alongside the notebook.

Copy `video_params_example.csv` to `video_params.csv` in the video directory, specify video start times, set the video directory in the notebook and execute the relevant cells in order. Recordings with fewer than five detected entries are flagged and should be excluded from SA comparisons.

## Scope

The workflow accompanies Appendix 2. Automated scoring was evaluated during methodological development, but manual scoring was retained for the longitudinal analyses. Experimental recordings and datasets are not publicly distributed. Exact reproduction of the original automated outputs has not been verified.
