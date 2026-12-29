from datetime import datetime, timedelta
from types import SimpleNamespace

import pytest
import xarray as xr

from troute.AbstractNetwork import AbstractNetwork


@pytest.mark.parametrize("hours, steps", [(1, 12), (24, 288), (25, 300)])
@pytest.mark.parametrize("suffix", ["NEXOUT", ".CHRTOUT_DOMAIN1"])
def test_forcing_sets_use_full_interval(tmp_path, hours, steps, suffix):
    start = datetime(2020, 1, 1)
    end = start + timedelta(hours=hours)
    names = [f"{stamp:%Y%m%d%H%M}{suffix}" for stamp in (start, end)]
    for name, stamp in zip(names, (start, end)):
        if suffix == "NEXOUT":
            (tmp_path / name).touch()
        else:
            attrs = {"model_output_valid_time": stamp.strftime("%Y-%m-%d_%H:%M:%S")}
            xr.Dataset(attrs=attrs).to_netcdf(tmp_path / name)

    network = SimpleNamespace(
        t0=start,
        supernetwork_parameters={},
        output_parameters={},
        forcing_parameters={
            "qlat_input_folder": tmp_path,
            "qlat_file_pattern_filter": "*" + suffix,
            "dt": 300,
            "nts": steps + 1,
            "max_loop_size": 1,
        },
    )

    runs = AbstractNetwork.build_forcing_sets(network)

    assert network.forcing_parameters["qts_subdivisions"] == steps
    assert [run["qlat_files"] for run in runs] == [[names[0]], [names[1]]]
    assert [run["nts"] for run in runs] == [steps, 1]
    assert [run["final_timestamp"] for run in runs] == [start, end]
