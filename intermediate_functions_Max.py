import numpy as np
import pandas as pd
from pandas import read_csv


def combine_Max_data_longitudinal(long_data):
    ### This function combines Max's information into
    max_data=read_csv('extracted_features_delcode_longitudinal.csv')
    long_data[['LC_max','LC_vol','LC_med']]= np.nan
    for l in enumerate(long_data.Subject):
        sub=l[1]
        tp=long_data.loc[l[0],'visnam']
        if tp == 'M00':
            teststr=sub
        else:
            teststr=sub+'_'+tp
        mas=max_data['subject']==teststr
        if sum(mas)>0:
            long_data.loc[l[0],'LC_max']=max_data.loc[mas,'CR_maximum_bilateral'].item()
            long_data.loc[l[0], 'LC_med'] = max_data.loc[mas, 'CR_median_bilateral'].item()
            long_data.loc[l[0], 'LC_vol'] = max_data.loc[mas, 'volume_bilateral_mm3'].item()
    long_data.to_csv('long_combined_Max.csv')
    long_data.to_excel('long_data_combined_max.xlsx')
    return long_data