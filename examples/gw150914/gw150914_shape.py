import matplotlib.pyplot as plt

from pycbc.catalog import Merger
from pycbc.filter import highpass_fir, lowpass_fir
from pycbc.psd import interpolate, welch

for ifo in ["H1", "L1"]:
    # Read data and remove low frequency content
    h1 = Merger("GW150914").strain(ifo)
    h1 = highpass_fir(h1, 15, 8)

    # Calculate the noise spectrum
    psd = interpolate(welch(h1), 1.0 / h1.duration)

    # whiten
    white_strain = (h1.to_frequencyseries() / psd**0.5).to_timeseries()

    # remove some of the high and low
    smooth = highpass_fir(white_strain, 35, 8)
    smooth = lowpass_fir(smooth, 300, 8)

    # time shift and flip L1
    if ifo == "L1":
        smooth *= -1
        smooth.roll(int(0.007 / smooth.delta_t))

    plt.plot(smooth.sample_times, smooth, label=ifo)

plt.legend()
plt.xlim(1126259462.21, 1126259462.45)
plt.ylim(-150, 150)
plt.ylabel("Smoothed-Whitened Strain")
plt.grid()
plt.xlabel("GPS Time (s)")
plt.show()
