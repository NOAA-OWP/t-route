# LowerColorado_TX_v4 test case (HFv4.0)

Colorado River (Texas) basin on the Lynker-Spatial HFv4.0 hydrofabric. Used by CI and by
the unit tests in src/troute-network.

```
python3 -m nwm_routing -f -V4 test_AnA_V4_HYFeature.yaml        # flowpaths, with DA
python3 -m nwm_routing -f -V4 test_AnA_V4_HYFeature_noDA.yaml   # flowlines, no DA
```

Both cases route one day (2023-04-02 00:00 to 2023-04-03 00:00) with Muskingum-Cunge.
The DA case runs streamflow nudging, USGS and USACE reservoir persistence and RFC
reservoir DA. HFv4.0 has no USACE gage ids, so USACE DA is skipped with a warning.
Hybrid (diffusive) routing is not part of this case yet.

## Contents

| Path | What |
|---|---|
| domain/LowerColorado_HFv4.gpkg | HFv4.0 subset: everything upstream of fp-598108 (6,589 flowpaths, 24,875 flowlines, 30 lakes) |
| channel_forcing/LowerColorado_forcing_20230401.nc | Hourly lateral inflow per nexus, 2023-04-01 00:00 to 2023-04-03 00:00, single-file format (runoff_rate, time, feature_id) |
| usgs_timeslices/, usace_timeslices/, rfc_timeseries/ | Observations and RFC forecasts for the same dates, unchanged from the previous version of this case |

## How the data were made

Hydrofabric:
- Source: superconus_ngen.gpkg (HFv4.0, 8,382,418,944 bytes).
- Subset with hfv4_subset.py 1.0.0: upstream --outlet fp-598108.
- The divides and pois layers were then removed (t-route does not read them) and the
  file vacuumed.
- Checks: every flowpath_toid is in nexus, one outlet, no lake interrupted by a
  non-lake flowpath.

Forcing:
- Moved from the previous version of this case (HF v2.0.1 hourly CHRTOUT csv files,
  same dates) to HFv4.0.
- Inflow at each old nexus was shared among the old divides draining to it by area,
  moved to the HFv4.0 divides by overlap area, and summed per nexus downstream of each
  HFv4.0 flowpath.
- Hourly volume is kept to within 0.013 % (ratio 0.99987 or better).

Older hydrofabrics (v1.x, v2.x) are not supported on this branch of t-route; use
t-route v2.4.1 for them.
