from pathlib import Path
from types import SimpleNamespace

import cartopy.crs as ccrs
import matplotlib.pyplot as plt
import numpy as np


def test_compare_temperature_adds_colorbar(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "schneida_tools"))
    # The manuscript entry point imports these source-only modules in this order.
    import verify_precip_era5

    analysis = verify_precip_era5.analysis_era5
    fig, ax = plt.subplots(subplot_kw={"projection": ccrs.PlateCarree()})
    record = SimpleNamespace(variables={"lon": [0, 1], "lat": [0, 1], "t2m": np.full((2, 2), 275)})
    era5_data = SimpleNamespace(t_air=[], get_tair=lambda: None)
    monkeypatch.setattr(analysis.era5, "ERA5", lambda: era5_data)
    monkeypatch.setattr(analysis.era5, "get_temporal_mean", lambda *args, **kwargs: record)
    monkeypatch.setattr(analysis, "setup_map", lambda **kwargs: ax)
    monkeypatch.setattr(analysis.coordinate_space, "mask_vals", lambda lon, lat, data, **kw: data)
    contour_intervals = []
    model = SimpleNamespace(
        args=SimpleNamespace(TFRZ=273.15),
        compute_means=False,
        greenland=True,
        antarctica=False,
        draw_elevation_contours=lambda ax, levels_interval: contour_intervals.append(levels_interval),
    )
    try:
        assert analysis.Analysis.compare_temperature(model) is ax
        assert len(fig.axes) == 2
        assert fig.axes[1].get_ylabel().startswith("Temperature")
        assert contour_intervals == [500]
    finally:
        plt.close(fig)
