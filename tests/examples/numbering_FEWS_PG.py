# -*- coding: utf-8 -*-
"""

"""

import os
import datetime as dt
import pandas as pd
from netCDF4 import Dataset, num2date
import hatyan
import xarray as xr
import matplotlib.pyplot as plt
plt.close('all')

#dir_testdata = 'P:\\1209447-kpp-hydraulicaprogrammatuur\\hatyan\\hatyan_data_acceptancetests'
dir_testdata = 'C:\\DATA\\hatyan_data_acceptancetests'

os.chdir(r"c:\DATA\checkouts\hatyan\tests\examples") # TODO: remove this again

analyse_ts_bool = False

station_name = 'HOEKVHLD'

file_meas = os.path.join(dir_testdata,'other','FEWS_202010221200_testdata_S_2.nc')
data_nc_meas = xr.open_dataset(file_meas)
ts_meas = data_nc_meas.water_level.to_pandas().rename(columns={0:"values"})
ts_meas.attrs["station"] = station_name
ts_meas.attrs["vertref"] = "NAP"

file_pred = os.path.join(dir_testdata,'other','FEWS_202010221200_testdata_S_4.nc')
data_nc_pred = xr.open_dataset(file_pred)
ts_prediction = data_nc_pred.water_level.to_pandas().rename(columns={0:"values"})
ts_prediction.attrs["station"] = station_name
ts_prediction.attrs["vertref"] = "NAP"

file_comp = os.path.join(dir_testdata,'predictie2019','HOEKVHLD_ana.txt')

file_pngout = f'{station_name}_getijnummers_new.png'
file_ncout_ts = f'{station_name}_ts.nc'
file_ncout_nosidx = f'{station_name}_ext.nc'
file_ncout_hw = f'{station_name}_ext_hw.nc'
file_ncout_lw = f'{station_name}_ext_lw.nc'

if analyse_ts_bool:
    # results in weird difference line in timeseries plot
    COMP_merged = hatyan.analysis(ts=ts_meas, const_list='year', xfac=True, fu_alltimes=False)
    ts_prediction_fromcomp = hatyan.prediction(comp=COMP_merged, times=ts_prediction.index)
    
else:
    COMP_merged = hatyan.read_components(filename=file_comp)
    times_pred_2019 = slice(dt.datetime(2019,1,1),dt.datetime(2019,12,31,23,50), "10min")
    times_pred_2020 = slice(dt.datetime(2020,1,1),dt.datetime(2020,12,31,23,50), "10min")
    ts_prediction_fromcomp_2019 = hatyan.prediction(comp=COMP_merged, times=times_pred_2019)
    ts_prediction_fromcomp_2020 = hatyan.prediction(comp=COMP_merged, times=times_pred_2020)
    ts_prediction_fromcomp = pd.concat([ts_prediction_fromcomp_2019,ts_prediction_fromcomp_2020],axis=0)
    # convert from MET to UTC
    ts_prediction_fromcomp.index = ts_prediction_fromcomp.index.tz_convert(None)

print(hatyan.Timeseries_Statistics(ts_prediction))
ts_ext_prediction = hatyan.calc_HWLW(ts=ts_prediction)
ts_ext_prediction_nos = hatyan.calc_HWLWnumbering(ts_ext=ts_ext_prediction, station=station_name)

fig, (ax1,ax2) = hatyan.plot_timeseries(ts=ts_prediction, ts_validation=ts_prediction_fromcomp, ts_ext=ts_ext_prediction)
ax2.set_ylim(-0.2,0.2)
fig.savefig(file_pngout)

fig, (ax1,ax2) = plt.subplots(2,1,figsize=(14,5))
ax1.plot(ts_ext_prediction_nos.index,ts_ext_prediction_nos['HWLWno'],'o')
ax1.set_ylim(ts_ext_prediction_nos['HWLWno'].min()-100,ts_ext_prediction_nos['HWLWno'].max()+100)
ax1.set_ylabel('tide_number_dummies')
ax2.plot(ts_ext_prediction_nos.index,ts_ext_prediction_nos['HWLWno'].diff(),'o')
ax2.set_ylim(-1,2)
fig.savefig(file_pngout.replace('.png','_nrs.png'))

ts_ext_hw = ts_ext_prediction_nos.loc[ts_ext_prediction_nos["HWLWcode"]==1]
ts_ext_lw = ts_ext_prediction_nos.loc[ts_ext_prediction_nos["HWLWcode"]==2]

hatyan.write_netcdf(ts=ts_prediction, filename=file_ncout_ts)
hatyan.write_netcdf(ts=ts_ext_prediction_nos, filename=file_ncout_nosidx)
hatyan.write_netcdf(ts=ts_ext_hw, filename=file_ncout_hw)
hatyan.write_netcdf(ts=ts_ext_lw, filename=file_ncout_lw)

import xarray as xr
ts = xr.open_dataset(file_ncout_ts)
ext = xr.open_dataset(file_ncout_nosidx)
fig, ax = plt.subplots(figsize=(10,5))
ts.waterlevel.plot(ax=ax)
ext.waterlevel.plot.scatter(ax=ax, color="r")

# data_ncout = Dataset(file_ncout_nosidx)
# data_ncout.variables['waterlevel_astro_HW']
# data_ncout.variables['HWLWno']
# times_all_out = num2date(data_ncout.variables['time'],units=data_ncout.variables['time'].units, only_use_cftime_datetimes=False, only_use_python_datetimes=True)
