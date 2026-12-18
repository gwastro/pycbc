import matplotlib.pyplot as plt

import pycbc.catalog

m = pycbc.catalog.Merger("GW170817", source="gwtc-1")

fig, axs = plt.subplots(2, 1, sharex=True, sharey=True)
for ifo, ax in zip(["L1", "H1"], axs, strict=True):
    plt.sca(ax)
    plt.title(ifo)
    # Retreive data around the BNS merger
    ts = m.strain(ifo).time_slice(m.time - 15, m.time + 6)

    # Whiten the data with a 4s filter
    white = ts.whiten(4, 4)

    times, freqs, power = white.qtransform(
        0.01, logfsteps=200, qrange=(110, 110), frange=(20, 512)
    )
    plt.pcolormesh(times, freqs, power**0.5, vmax=5)

plt.yscale("log")
plt.ylabel("Frequency (Hz)")
plt.xlabel("Time (s)")
plt.show()
