This folder contains the following scripts used to analyse the PIE-FLIM data:


0_Correlation_Calibration: Correlates the calibration measurements
0_Decays_Calibration: Exports the fluorescence intensity decays of the calibration measurements and exports the average count rates

1_Save_intensity_images: Export the fluorescence intensity images of the FLIM data for subsequent image segmentation
2_MeanTauImages: Generates the mean arrival time images for the FLIM data

3_cellpose: Runs cell pose for segmentation and sorting of the nuclei in the intensity images

4_ExportROIDecays: Exports the fluorescence intensity decays based on the cell pose segmentation
4_ExportROIDecays_Multi: modified script to perform the same operation for the multiple segmented cell (intensity-based, brightness-based)

5_NumberBrightness: Calculates the images required for Number&Brightness based analysis

6_Write_px_information: Collects pixel-wise information (intensities, mean arrival time, brightness) in a single file for 2D histograms

7_MultiSegmentation: Performs the intensity- and brightness-based sub-ROI segmentation

8_RadialHighNBDistance: calculates the radial distribution of high brightness pixel