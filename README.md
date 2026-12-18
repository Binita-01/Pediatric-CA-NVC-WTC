# NVC after Pediatric Cardiac Arrest: Wavelet Transform Coherence (WTC) using aEEG–rSO₂

MATLAB code to quantify neurovascular coupling (NVC) from amplitude-integrated EEG (aEEG) and cerebral regional oxygen saturation (rSO₂) using wavelet transform coherence (WTC), as used in:

Yu P, K C B, Li X, Stowe A, Raman L, Busch D, Liu H. Neurovascular Coupling Within 24 Hours After Pediatric Cardiac Arrest Is Associated with Brain Injury Biomarkers. Neurophotonics (submitted).

Overview: The code calculates wavelet transform coherence between two non-stationary time series signal. It also computes time-resolved Significant Coherence (trSC) by averaging significant coherence over 30–150 min wavelet scales and over the first 24 hours after return of circulation.

How to run: Download or clone this repository. Open MATLAB and add the folder to your path. Run wtc_nvc.m. This is the main script, and it calls the other functions.

Files: wtc_nvc.m: main script to run. All other .m files are supporting functions. Most are adapted from the wavelet coherence toolbox by Grinsted et al. and modified for this study.

Data: Patient data are not included. They may be available from the corresponding author on reasonable request, subject to institutional and data-sharing requirements. 
