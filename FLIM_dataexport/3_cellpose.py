# example comand: python /srv/cui-bee/agheinze/Prithivi/cellp.py -i /srv/cui-bee/agheinze/'DATA(2023)'/ZeissLSM980/2023/khm_20230428_FoxP/Cells/Donly
# example comand: python /srv/cui-bee/agheinze/'DATA(2023)'/ZeissLSM980/2023/khm_20230428_FoxP/3_cellp.py -i /srv/cui-bee/agheinze/'DATA(2023)'/ZeissLSM980/2023/khm_20230428_FoxP/Cells/Donly

import time, os, sys, gc

## Setting DEFAULTS
mod='cyto2' #Model is set to cyto because our fluroscent image of nucleus have a single boundry, and if we choose the nucleus model then it will start to segment the nucleolus
gpu_set=False #the images are small so gpu is not required, for high volume data it can be set to true in command line or in this script
kmeans=False #this does k.means clustering in the images with multiple nucleus and classifies incomplete and complete nuclues. Area based differentiation of nucleus requires a False argument
wd=os.getcwd() #just sets the current working directory and assigns path
out_dir=None
ending = "_all_SUM.tif"  # this is used to identify the suffix of file that is used for segmentaiton


#Now making options for command line inputs
for i in range (1,len(sys.argv),2):
    if sys.argv[i] == "-i":
        wd = sys.argv[i+1]
        if not os.path.isdir(wd):
            print("Error: The specified folder path does not exist")
            sys.exit(1) 
    elif sys.argv[i] == "-gpu":
        gpu_set = bool(sys.argv[i+1])
    elif sys.argv[i] == "-k":
         kmeans = bool(sys.argv[i+1])
    elif sys.argv[i] == "-s":
         ending = sys.argv[i+1]
    elif sys.argv[i] == "-o":
        out_dir = sys.argv[i+1]
        if not os.path.isdir(wd):
            os.makedirs(out_dir)
    elif sys.argv[i] == "-h" or "--help":
        usage='''Usage: python cellp.py [OPTIONS]
        for example python cellp.py -i C:\\Users\\foxP\\foxP_test. 
        Also note that folder path in Windows cmd takes \\ as path separator while in linux terminal / is used. If script doesnot work in linux terminal,
        process the file using dos2unix program
        Dependencies: numpy >1.16, matplotlib, pandas, scikit-learn, cellpose 2.0, scikit-image
        more detail on version number in cellpose.yml environment file'''
        print(usage)
        help_comment= '''This script requires no arguments
            -i : takes input directory path
            -gpu : The default sets gpu operation to False and if gpu operation is needed True argument is given
            -kmeans : The default uses kmeans clustering to separate complete and incomplete nucleus. 
                        If only area based nucleus filtering is needed it needs a False argument
            -o : takes path of the output directory where the binary images are to be stored. no argument here saves files in the current working directory
            -s : suffix/extension of the desired file
            -h, --help   Show this help message and exit'''
        print(help_comment)
        sys.exit(0)
    else:
        print('unknown option ' + str(sys.argv[i]))
        quit()

#Importing necessary libraries
import numpy as np
from urllib.parse import urlparse
import matplotlib.pyplot as plt
import matplotlib as mpl
#%matplotlib inline
mpl.rcParams['figure.dpi'] = 300
from cellpose import utils, io, models, plot
from skimage.measure import label, regionprops, regionprops_table
import tifffile as tiff
import pandas as pd
from sklearn.cluster import KMeans
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D

os.environ["OMP_NUM_THREADS"] = "1" #to avoid kmeans memory leak warning, the line is not required and there is no problem if included
model = models.Cellpose(gpu=gpu_set, model_type=mod) #here we get model for generating segmentation
if out_dir==None:
    out_dir = wd # setting the output directory
 
#Now iterating over files in the set working directory
for file_name in os.listdir(wd):
    file_path = os.path.join(wd, file_name)
    if os.path.isfile(file_path) and file_name.endswith(ending):
        img = io.imread(file_path)  #reading the image
        #Now separating path, name of file and extension of file
        base = os.path.basename(file_path)
        photo_name = os.path.splitext(base)[0]
        basenam = photo_name.replace(os.path.splitext(ending)[0], "")
        #setting channel to [0,0] for grayscale image for blue green id [2,3]
        channels = [0,0]
        
        #the line below generates masks
        masks, flows, styles, diams = model.eval(img, diameter=None, channels=channels)
        io.masks_flows_to_seg(img, masks, flows, diams, file_path, channels)

        io.save_to_png(img, masks, flows, os.path.join(out_dir, basenam+'.tif'))
        img1 = io.imread(os.path.join(out_dir, basenam+'_cp_masks.png')) #or just masks
        #to check the lable to different masks in the image
        label_image = label(img1)
        temp_mask = masks
        
        #If the image only has one mask then it will just convert it into binary image and export it otherwise in the else statement it separates the masks and also checks complete and incomplete nucleus
        #np.max(masks) checks the highest label number
        if np.max(masks)<2:
            boolean_matrix_1 = masks.astype(bool)
            #it is first converted to boolean matrix and it is converted to binary. any number in mask other than zero is True and zero is False.Then again True =1 and False =0
            bool1 = boolean_matrix_1.astype(int)
            #it initailly wants to make a 32bit data so it is forced to be an 8 bit data
            dd = bool1.astype(np.uint8)
            tif_filename = os.path.join(out_dir, basenam+'_ROI1.tif')
            #Now export to binary image, compression 0 means that the image is not compressed. This argument may not be necessary in newer version of library. if error in this argument try compress instead of compression
            tiff.imwrite(tif_filename, dd, compression=0,imagej=True)
            print(f"Binary mask saved as {tif_filename} successfully.")
            #os.remove(os.path.join(out_dir, basenam+'_cp_masks.png'))
            #os.remove(os.path.join(out_dir, basenam+'_cp_outlines.png'))
        else:
            props = regionprops_table(label_image, properties=('area','perimeter','centroid',
                                                         'orientation',
                                                         'axis_major_length',
                                                         'axis_minor_length'))
                                                         
            #props calculates different surface based measurements that we can use to classify complete and incomplete nucleus
            max_element = np.max(temp_mask)
            #making separate matrix for separate masks
            my_dict = {}
            for i in range(max_element + 1):
                key = "mask" + str(i)
                value = temp_mask == i
                my_dict[key] = value

            #converting the separate masks to binary matrix
            indi_dict = {}
            for i in range(max_element):
                key = "result" + str(i+1)
                new_mat = np.where(my_dict['mask0'] | my_dict['mask'+str(i+1)], temp_mask, 0)
                value = binary_matrix = np.where(new_mat == 0, 0, 1)
                indi_dict[key] = value
            #making props to dataframe
            cells = pd.DataFrame.from_dict(props)
            
            #if kmeans was true it will run kmeans classification
            if kmeans==True:
                X= cells.to_numpy() # converting df to matrix
                km = KMeans(n_clusters=2) #cluster 2 means we make 2 differentiation in cells, complete and incomplete
                km.fit(X)
                km.predict(X)
                labels = km.labels_  #gives a list of 1 and 0. 1 value is assigned to nucleus of one charateristics and 0 is for mask with different features 
                mean_for_1 = cells.loc[labels == 1, 'area'].mean()
                mean_for_0 = cells.loc[labels == 0, 'area'].mean()
                indices = np.where(labels == 1)[0] if mean_for_1 > mean_for_0 else np.where(labels == 0)[0]  #only take the group of nucleus with average area greater than next group
                for i in range(len(indices)):
                    tif_filename = os.path.join(out_dir, basenam+'_ROI'+str(i+1)+'.tif')
                    a= indices[i]
                    d1=indi_dict["result" + str(a+1)]
                    dd=d1.astype(np.uint8)
                    tiff.imwrite(tif_filename,dd, compression=0,imagej=True)
                    print(f"Binary mask saved as {tif_filename} successfully.")
                #os.remove(os.path.join(out_dir, basenam+'_cp_masks.png'))
                #os.remove(os.path.join(out_dir, basenam+'_cp_outlines.png'))
            else:
                highest_value_index = cells['area'].idxmax()
                #used for area based differntiation of nucleus types
                highest_value = cells['area'].max()
                #means that first it takes mask with the highest area and only takes other nucleus with area about 70% of that mask
                threshold_value = 0.50 * highest_value
                indices = cells[cells['area'] >= threshold_value].index.tolist()
                for i in range(len(indices)):
                    tif_filename =os.path.join(out_dir, basenam+'_ROI'+str(i+1)+'.tif')
                    a= indices[i]
                    d1=indi_dict["result" + str(a+1)]
                    dd=d1.astype(np.uint8)
                    tiff.imwrite(tif_filename, dd, compression=0,imagej=True)
                    print(f"Binary mask saved as {tif_filename} successfully.")
    #removes unlinked variables and clears memory in for loop for faster operationa and lesser memory
    gc.collect()
        
        