The preprocessing is organized into two scripts: a main pipeline script that iterates across participants/dyads, and a preprocessing function that performs all signal processing steps for each participant individually.
The pipeline assumes a folder structure in which each dyad has its own subfolder containing separate adult and child .nirs files. The script automatically identifies the files based on filename suffixes (_adult and _child) and processes each participant separately.

The preprocessing steps are as follows:

1. Loading raw .nirs data: The script loads the raw intensity signals and extracts the sampling frequency and channel information.
2. Conversion from raw intensity to optical density (OD): Raw intensity measurements are converted into optical density values using Homer2 functions.
3. Motion correction using MARA: Motion artifacts are corrected using the MARA algorithm implemented in SPM-fNIRS. The method applies LOESS smoothing and was adapted here for our 3-wavelength acquisition setup. Motion correction is applied channel-by-channel.
4. Band-pass filtering: The motion-corrected optical density data are band-pass filtered using a second-order Butterworth filter (0.01–0.5 Hz) applied with zero-phase filtering (filtfilt) to avoid phase distortions.
5. Conversion from optical density to hemoglobin concentrations: Optical density data are converted into HbO and HbR concentration changes using the modified Beer–Lambert law.
- The pipeline uses three wavelengths (780, 805, and 830 nm).
- Age-dependent differential pathlength factors (DPFs) are computed following Scholkmann & Wolf (2013), allowing different corrections for adult and child participants.
- Hemoglobin concentrations are estimated using a least-squares solution across the three wavelengths.

The output files generated for each participant include:
1. oxyhemoglobin (HbO) time series (_oxyHb.csv)
2. deoxyhemoglobin (HbR) time series (_deoxyHb.csv)
3. total hemoglobin (_totalHb.csv)
4. sampling frequency information (_fs.csv)
5. a saved MATLAB .nirs structure containing intermediate preprocessing outputs
6. 
The scripts also include automatic looping across all dyads, basic error handling, and logging messages to track preprocessing progress.
