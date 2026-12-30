"""Download the Pinnacles event, instrument responses and three-component waveforms with ObsPy."""
from pathlib import Path

import numpy as np
from obspy import read_events, read_inventory
from obspy.clients.fdsn import Client


raw = Path("raw")
raw.mkdir(exist_ok=True)

event = raw / "event.xml"
if not event.exists():
    usgs = Client("https://earthquake.usgs.gov", _discover_services=False)
    usgs.get_events(eventid="nc75468702", filename=str(event))

t = read_events(event)[0].preferred_origin().time
span = dict(starttime=t - 180, endtime=t + 300)
ncedc = Client("https://service.ncedc.org", timeout=90, _discover_services=False)

# Request StationXML with instrument responses for the BK stations listed in weight.dat
stations = raw / "stations.xml"
if not stations.exists():
    names = np.genfromtxt("weight.dat", dtype=str, usecols=0, ndmin=1)
    codes = ",".join(name.removeprefix("BK_") for name in names)
    ncedc.get_stations(network="BK", station=codes, channel="BH?", level="response", filename=str(stations), **span)

for sta in read_inventory(stations)[0]:
    path = raw / f"BK_{sta.code}.mseed"
    if not path.exists():
        loc, = {ch.location_code for ch in sta}
        print(f"Downloading BK.{sta.code}.{loc}.BH?")
        ncedc.get_waveforms("BK", sta.code, loc, "BH?", filename=str(path), **span)
