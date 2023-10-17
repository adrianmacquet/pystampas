from gwpy.timeseries import TimeSeries

ch = 'H1:GDS-CALIB_STRAIN'
f = 'H1_HOFT_C00'
t0 =  1371426444 - 18
t1 = 1371426974 + 16

tsd = TimeSeries.get(ch, t0, t1, frametype=f, verbose=True)
