def add_long_info(combined):
    import pandas as pd
    import numpy as np
    from datetime import timedelta
    """
    This function adds longitudinal additional information such as binary time points and durations to the data
    :return: combined dataset that also includes time points and days from the start date
    """

    combined.visdat = pd.to_datetime(combined.visdat)
    #identify M00 dates for everyone
    baseline_data=combined.loc[combined.visnam.eq('M00')]
    combined['time_days']=np.nan
    combined.time_bin=np.nan
    for sub in baseline_data.Subject:
        if sum(combined.Subject.eq(sub))>1:
            basetime=baseline_data.visdat.loc[baseline_data.Subject.eq(sub)].item() # here you can use the boolean
            vals= ((combined.loc[combined["Subject"] == sub, "visdat"])-basetime).dt.days
            combined.loc[combined["Subject"] == sub, "time_days"] = vals
    combined["time_bin"] =round(combined["time_days"]/ 365)
    combined.to_csv('long_combined_Max_harmonized.csv')
    return combined
