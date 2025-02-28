# USES THE SAME PARAMETER FILE AS THE OG burstegard
import copy
import time

import numpy as np
import pywt
from loguru import logger
from scipy.spatial import cKDTree
from skimage import color, data, io, restoration
from tqdm import tqdm

from pystampas.cluster import BurstegardCluster


def adaptive_thresholding_randomized(
    coeffs, sample_fraction=0.1, repetitions=10, alpha=0.1
):
    """
    Perform adaptive thresholding using the energy of the wavelet coefficients.
    alpha: the fraction of coefficients assumed to represent signal (default is 10%)
    """
    denoised_coeffs = [
        copy.deepcopy(coeffs[0])
    ]  # Keep the approximation coefficients as they are
    for level in coeffs[1:]:
        details = copy.deepcopy(level)  # Extract the detail coefficients
        total_pixels = sum(
            detail.size for detail in details.values()
        )  # Calculate the total number of pixels in the detail array
        sample_size = min(int(total_pixels * sample_fraction), total_pixels)

        # Flatten the 2D data array for random sampling
        flattened_details = np.hstack([detail.ravel() for detail in details.values()])

        # Generate all random indices at once
        random_indices = np.random.choice(
            total_pixels, (repetitions, sample_size), replace=True
        )
        random_samples = flattened_details[random_indices]

        # Calculate energy standard deviation for all samples at once
        energy_stddev_est = np.std(random_samples, axis=1)

        # Calculate all thresholds at once
        thresholds = energy_stddev_est / len(energy_stddev_est)

        # Average the thresholds
        threshold = np.median(thresholds)
        denoised_level = {
            direction: pywt.threshold(detail, threshold, mode="soft", substitute=0)
            for direction, detail in details.items()
        }
        denoised_coeffs.append(denoised_level)
    return denoised_coeffs


def select_pixels_above_threshold(ft_maps, thr=0.85):
    t = np.empty(0)
    f = np.empty(0)
    dt = np.empty(0)
    df = np.empty(0)
    v = np.empty(0, dtype=complex)

    for ftmap in ft_maps:
        data = ftmap.value.T

        ############################### WAVELET ANALYSIS ##############################
        amplified_data = data
        # Normalize the data to [0, 255] range for 8-bit image
        amplified_normalized_data = np.uint8(
            (np.abs(amplified_data) / np.abs(amplified_data).max()) * 255
        )

        # Perform wavelet decomposition
        wavelet = "db8"
        coeffs = pywt.wavedecn(
            amplified_normalized_data, wavelet
        )  # Use wavedecn instead of wavedec2

        # Apply adaptive thresholding based on energy
        denoised_coeffs = adaptive_thresholding_randomized(coeffs)

        # Reconstruct the signal
        reconstructed = pywt.waverecn(
            denoised_coeffs, wavelet
        )  # Use waverecn instead of waverec2
        reconstructed = reconstructed / 255
        reconstructed = (reconstructed / reconstructed.max()) * data.max()
        denoised_image = np.clip(
            reconstructed, 0, np.inf
        )  # Clip to zero to avoid negative values

        energy_threshold = thr * compute_randomized_energy_threshold(denoised_image)

        logger.debug("energy_threshold : " + str(energy_threshold))

        good_y, good_x = np.where(np.abs(denoised_image) > energy_threshold)

        # Create a mask that holds True if the index is less than the size of ftmap.frequencies
        mask = good_y < len(ftmap.frequencies)

        # Apply the mask to good_y to get only the valid indices
        good_y = good_y[mask]
        good_x = good_x[mask]

        t = np.hstack((t, ftmap.times[good_x].value))
        f = np.hstack((f, ftmap.frequencies[good_y].value))
        v = np.hstack((v, ftmap[good_x, good_y].value))
        dt = np.hstack((dt, np.full(len(good_x), ftmap.dt.value)))
        df = np.hstack((df, np.full(len(good_x), ftmap.df.value)))

    good_pixels = np.zeros((len(t), 8))
    good_pixels[:, 0] = t
    good_pixels[:, 1] = f
    good_pixels[:, 2] = dt
    good_pixels[:, 3] = df
    good_pixels[:, 4] = np.real(v)
    good_pixels[:, 5] = np.imag(v)
    good_pixels[:, 6] = np.zeros(len(t))
    # Sort pixels by time
    sort = np.argsort(t)
    good_pixels = good_pixels[sort]
    good_pixels[:, 7] = np.arange(0, len(good_pixels), 1)  # index

    return good_pixels


def compute_randomized_energy_threshold(data, sample_fraction=0.1, repetitions=10):
    thresholds = []
    total_pixels = data.size
    sample_size = int(total_pixels * sample_fraction)

    # Flatten the 2D data array for random sampling
    flattened_data = data.ravel()

    for _ in range(repetitions):
        # Randomly select pixels
        random_indices = np.random.choice(total_pixels, sample_size, replace=False)
        random_samples = flattened_data[random_indices]

        # Estimate the energy standard deviation
        energy_stddev_est = np.std(random_samples)

        thresholds.append(energy_stddev_est * np.sqrt(2 * np.log2(sample_size)))
        # thresholds.append(energy_stddev_est)

    # Average the thresholds
    avg_threshold = np.median(thresholds)

    return avg_threshold


def KDTree(ft_maps, x_r, y_r, min_pix, context=True, thr=0.85):
    logger.debug("min_pix: " + str(min_pix))
    logger.debug("x_r: " + str(x_r))
    logger.debug("y_r: " + str(y_r))

    n = 0
    max_pix = 0
    t1 = time.time()
    cluster_time = 0

    clusters = np.empty(0)

    x_metric_1 = np.min(list(f.dt.value for f in ft_maps))  # 0.25
    y_metric = np.min(list(f.df.value for f in ft_maps))  # 0.0625

    ###############################################################################
    ##################################### SEED ####################################
    seeds = select_pixels_above_threshold(ft_maps, thr=thr)  # PixelMap
    logger.info("Run KDTree over " + str(len(seeds)) + " seeds...")
    if context == True:
        x_metric = x_metric_1 * 2
        seeds[:, 2] *= 2

    ###############################################################################
    ################################### KDTREE ####################################
    # Build a KDTree using seed coordinates
    tree = cKDTree(seeds[:, :2])

    for i in tqdm(range(len(seeds))):
        if seeds[i, 6] == 1 or seeds[i, 0] == 0:
            continue
        seed = seeds[i]
        seeds[i, 6] = 1
        candidate_cluster = [seed]
        i_current_seed = 0

        while i_current_seed < len(candidate_cluster):
            current_seed = candidate_cluster[i_current_seed]
            index = int(current_seed[7])

            # Query the KDTree to find neighbors within the search radius
            search_radius = np.sqrt(
                (x_r / current_seed[2]) ** 2 + (y_r / current_seed[3]) ** 2
            )
            neighbors_indices = [
                idx
                for idx in tree.query_ball_point(current_seed[:2], search_radius)
                if idx != i and seeds[idx, 6] == 0
            ]  # Skip visited seeds
            new_seeds = seeds[neighbors_indices]

            n = n + 1

            # Mark new_seeds as visited and add them to candidate_cluster
            for new_seed in new_seeds:
                new_seed_idx = int(new_seed[7])
                seeds[new_seed_idx, 6] = 1
                candidate_cluster.append(new_seed)

            i_current_seed += 1

        candidate_cluster = np.array(candidate_cluster)
        # No more seeds to add to that cluster :
        if len(candidate_cluster) >= max_pix:
            max_pix = len(candidate_cluster)

        if len(candidate_cluster) >= min_pix:
            logger.debug("len(candidate_cluster) : " + str(len(candidate_cluster)))
            if context == True:
                candidate_cluster[:, 2] /= 2.0

            # ResolutionFrac
            frac = len(candidate_cluster[candidate_cluster[:, 2] == 0.25]) / len(
                candidate_cluster
            )

            cluster = BurstegardCluster(candidate_cluster, x_metric_1, y_metric)
            clusters = np.append(clusters, cluster)

    logger.debug("Number of pixels in largest cluster: " + str(max_pix))
    return clusters
