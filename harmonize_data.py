from neuroCombat import neuroCombat

def harmonize_discrete(unharmonized):
    baseline = unharmonized.loc[
        unharmonized["visnam"].eq("M00")

    ].copy()

    nonnan = baseline[["LC_max","LC_vol","LC_med","siteid","diag"]].notna().all(axis=1)
    subset = baseline.loc[nonnan, ["LC_max", "LC_vol", "LC_med", "siteid", "diag"]].copy()

    covars = subset[["siteid", "diag"]].copy()

    # dat must be numeric only, and usually (features x samples)
    dat = subset[["LC_max", "LC_vol", "LC_med"]].to_numpy().T

    out = neuroCombat(
        dat=dat,
        covars=covars,
        batch_col="siteid",
        categorical_cols=["diag"],
    )

    data_combat = out["data"]  # shape (3, n_samples)
    baseline.loc[nonnan,["LC_max", "LC_vol", "LC_med"]]=data_combat.T
    baseline = baseline.loc[:, ~baseline.columns.str.contains('^Unnamed')]

    # if you want it back as a DataFrame aligned to subset rows:
    baseline.to_csv('long_combined_Max_harmonized.csv')
    return baseline
