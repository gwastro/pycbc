import matplotlib.pyplot as plt

from pycbc.waveform import get_td_waveform

for apx in ["SEOBNRv4", "IMRPhenomD"]:
    hp, hc = get_td_waveform(
        approximant=apx, mass1=10, mass2=10, spin1z=0.9, delta_t=1.0 / 4096, f_lower=40
    )

    plt.plot(hp.sample_times, hp, label=apx)

plt.ylabel("Strain")
plt.xlabel("Time (s)")
plt.legend()
plt.show()
