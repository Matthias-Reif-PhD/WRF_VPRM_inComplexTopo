import pandas as pd, sys
O=pd.read_csv(sys.argv[1])
c=[x for x in O.columns if x.startswith('nnse')]
print(len(O), "site-years;", O.site.nunique(), "sites")
print("median over site-years\n", O[c].median().round(3).to_string())
print("mean over site-years\n", O[c].mean().round(3).to_string())
S=O.groupby(['PFT','site'])[c].mean()
print("mean over per-site means (each site equal)\n", S.mean().round(3).to_string())
print("per PFT, median over site-years\n", O.groupby('PFT')[c].median().round(3).to_string())
for f in ['gpp','reco']:
    d=O[f'nnse_{f}_med']-O[f'nnse_{f}_sitemean']
    ds=S[f'nnse_{f}_med']-S[f'nnse_{f}_sitemean']
    print(f"\n{f}: median better in {(d>0).sum()}/{len(d)} site-years, {(ds>0).sum()}/{len(ds)} sites; median diff {d.median():.4f}, mean diff {d.mean():.4f}")
    print(" per-site diff (med - sitemean):", ds.round(3).to_dict())
