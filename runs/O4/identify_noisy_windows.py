import glob

import numpy as np
from tqdm import tqdm

from pystampas.windows import compute_total_time

# Merge results from condor DAG (number of pixels above SNR=2 per ft-map)
print("Merge results...")
files = glob.glob("n_seeds/*.txt")

n = np.zeros(len(files))
start = np.zeros(len(files))
ifo = np.zeros(len(files))

for i in tqdm(range(len(files))):
    start[i] = files[i][-14:-4]
    if files[i][8] == "H":
        ifo[i] = 1
    else:
        ifo[i] = 2
    with open(files[i], "r") as k:
        n[i] = int(k.read())

res = np.column_stack((ifo, start, n))
np.save("seeds", res)

# Identify windows for which the number of bright pixel is above a threshold
threshold = 40000
print(
    "Remove windows where the number of bright pixels is above "
    + str(threshold)
    + "..."
)
bad_maps = np.where(res[:, 2] > threshold)
np.save("bad_maps", res[bad_maps])

windows_initial = np.loadtxt("dag/BKG/windows-H1L1.txt")
start_final = np.empty(0)
end_final = np.empty(0)

bad_seeds = res[bad_maps]
count = 0
for i in tqdm(range(len(windows_initial))):
    if np.any(bad_seeds[:, 1] == windows_initial[i, 0]):
        count += 1
    else:
        start_final = np.append(start_final, windows_initial[i, 0])
        end_final = np.append(end_final, windows_initial[i, 1])

print("Number of windows removed: " + str(count))
windows_final = np.column_stack((start_final, end_final))
np.savetxt("windows-H1L1_after_cut.txt", windows_final)

# Compute new observing time after removing these windows
t_obs_before = compute_total_time(windows_initial)
t_obs_after = compute_total_time(windows_final)
deadtime = t_obs_after - t_obs_before

print("Observing time")
print("Before: " + format(t_obs_before / 86400, ".2f") + " days.")
print("After: " + format(t_obs_after / 86400, ".2f") + " days.")
