"""Convert raw BK waveforms to ZRT ground velocities in cm/s for gcap."""
from pathlib import Path

import numpy as np
from obspy import read, read_events, read_inventory
from obspy.geodetics import gps2dist_azimuth
from obspy.io.sac import SACTrace


def prepare(sta, inv, origin):
    """Remove the instrument response and rotate one station's records to ZRT."""
    t = origin.time
    key = f"BK_{sta.code}"
    st = read(f"raw/{key}.mseed")
    if st.get_gaps() or len(st) != 3 or {tr.stats.component for tr in st} != set("ZNE"):
        raise ValueError(f"{key}: missing components, gaps or overlaps")
    for tr in st:
        if tr.stats.starttime > t - 179 or tr.stats.endtime < t + 299 or not np.ptp(tr.data):
            raise ValueError(f"{tr.id}: incomplete or flat record")

    dist, az, baz = gps2dist_azimuth(origin.latitude, origin.longitude, sta.latitude, sta.longitude)
    dist /= 1000

    # Keep the pre-filter below the Nyquist frequency of the resampled traces
    st.detrend("linear").taper(max_percentage=0.05, type="cosine")
    st.remove_response(inventory=inv, output="VEL", pre_filt=(0.005, 0.012, 1.0, 2.0), water_level=None, zero_mean=False, taper=False)
    st.interpolate(sampling_rate=5, method="lanczos", a=20, starttime=t - 90, npts=1351)
    st.rotate("->ZNE", inventory=inv, components=["ZNE"])
    st.rotate("NE->RT", back_azimuth=baz)

    folder = Path("obs") / key
    folder.mkdir(parents=True, exist_ok=True)
    cmpaz = {"Z": 0, "R": (baz + 180) % 360, "T": (baz + 270) % 360}
    for tr in st:
        c = tr.stats.component
        tr.data *= 100
        if not np.all(np.isfinite(tr.data)):
            raise ValueError(f"{tr.id}: non-finite samples")
        # Use the origin time as the SAC reference. R points outward and T is 90 degrees clockwise from R
        sac = SACTrace(data=tr.data.astype("float32"), delta=0.2, b=-90, o=0, iztype="io", idep="ivel", lcalda=False,
                       nzyear=t.year, nzjday=t.julday, nzhour=t.hour, nzmin=t.minute, nzsec=t.second, nzmsec=t.microsecond // 1000,
                       stla=sta.latitude, stlo=sta.longitude, stel=sta.elevation, dist=dist, az=az, baz=baz,
                       evla=origin.latitude, evlo=origin.longitude, evdp=origin.depth / 1000,
                       knetwk="BK", kstnm=sta.code, khole=tr.stats.location, kcmpnm=tr.stats.channel, cmpaz=cmpaz[c], cmpinc=0 if c == "Z" else 90)
        sac.write(str(folder / f"{key}.{c}.sac"))


if __name__ == "__main__":
    origin = read_events("raw/event.xml")[0].preferred_origin()
    inv = read_inventory("raw/stations.xml")
    for sta in inv[0]:
        prepare(sta, inv, origin)
