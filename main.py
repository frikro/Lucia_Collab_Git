#this file contains functions for the collaboration with Lucia
import os.path

########################################################################################################################
########################################################################################################################
######################################################setting up########################################################
########################################################################################################################
########################################################################################################################
from preprocess_functions import *
import pandas as pd
from intermediate_functions_Max import *
from harmonize_data import *
def main():
    #setting everything up
    all_data=pd.read_csv('longitudinal_combined.csv')
    if os.path.exists('long_combined_Max.csv'):
        combined=pd.read_csv('long_combined_Max.csv')
    else:
        combined=combine_Max_data_longitudinal(all_data)
    #preprocess_wrapper()
    harmonized=harmonize_discrete(combined)
    print('this worked!')
    #extract_contrast_volume(all_data)

if __name__ == "__main__":
    main()
