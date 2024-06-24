# import numpy as np
# import matplotlib as mpl
# mpl.use('Agg')
# import matplotlib.pyplot as plt
import csv
import json
import os

from find_cut_lines_lib import *

"""Various settings and selecting which background set to analyze"""

line_info_dir = "line_info"

base_line_summary_dir = os.path.join(line_info_dir, "line_cut_data")

data_set = 2
# data_set = 3
# data_set = "gaussian"
# data_set = "aligo_design_gaussian"
# data_set = "aligo_design_gaussian_4"
# data_set = "aligo_design_gaussian_5"

cut_thresholds = {
    "none": {
        "HL": 17,
        "HV": 12,
        "LV": 10,
    },
    7: {
        "HL": 6,
        "HV": 4,
        "LV": 3,
    },
}

total_N = {
    "HL": 1260 * 6,
    "HV": 1260 * 3,
    "LV": 1260 * 2,
}

if data_set == 2:
    analysis_dirs = {
        "HL": {
            "trigger_2653/stamp_analysis_anteproc-2021_5_29/",
            "trigger_2654/stamp_analysis_anteproc-2021_5_29/",
            "trigger_2655/stamp_analysis_anteproc-2021_5_31/",
            "trigger_2656/stamp_analysis_anteproc-2021_6_2/",
            "trigger_2657/stamp_analysis_anteproc-2021_6_2/",
            "trigger_2674/stamp_analysis_anteproc-2021_6_7/",
        },
        "HV": {
            "trigger_2652/stamp_analysis_anteproc-2021_6_3/",
            "trigger_2660/stamp_analysis_anteproc-2021_6_4/",
            "trigger_2661/stamp_analysis_anteproc-2021_6_5/",
        },
        "LV": {
            "trigger_2668/stamp_analysis_anteproc-2021_6_6/",
            "trigger_2673/stamp_analysis_anteproc-2021_6_7/",
        },
    }
    base_line_summary_dir = os.path.join(base_line_summary_dir, "background_set_2")

elif data_set == 3:
    analysis_dirs = {
        "HL": {
            "trigger_2653/stamp_analysis_anteproc-2021_5_29/",
            "trigger_2654/stamp_analysis_anteproc-2021_5_29/",
            "trigger_2655/stamp_analysis_anteproc-2021_5_31/",
            "trigger_2656/stamp_analysis_anteproc-2021_6_2/",
            "trigger_2657/stamp_analysis_anteproc-2021_6_2/",
            "trigger_2674/stamp_analysis_anteproc-2021_6_10/",
        },
        "HV": {
            "trigger_2652/stamp_analysis_anteproc-2021_6_12/",
            "trigger_2660/stamp_analysis_anteproc-2021_6_4/",
            "trigger_2661/stamp_analysis_anteproc-2021_6_5/",
        },
        "LV": {
            "trigger_2668/stamp_analysis_anteproc-2021_6_6/",
            "trigger_2673/stamp_analysis_anteproc-2021_6_7/",
        },
    }
    base_line_summary_dir = os.path.join(base_line_summary_dir, "background_set_3")

elif data_set == "gaussian":
    analysis_dirs = {
        "HL": {
            "gaussian_test/stamp_analysis_anteproc-2021_7_20_v2/",
            "gaussian_test/stamp_analysis_anteproc-2021_7_24/",
            "/home/sophie.bini/public_html/magnetar_long_search/simulated_data/stamp_analysis_anteproc-2021_7_21/",
            "/home/kara.merfeld/public_html/STAMP_testing/gaussian_data/stamp_analysis_anteproc-2021_7_27/",
            "/home/kara.merfeld/public_html/STAMP_testing/gaussian_data/stamp_analysis_anteproc-2021_7_28/",
        },
    }
    base_line_summary_dir = os.path.join(
        base_line_summary_dir, "background_set_gaussian"
    )

elif data_set == "aligo_design_gaussian":
    analysis_dirs = {
        "HL": {
            "gaussian_test/aLIGODesign/stamp_analysis_anteproc-2021_8_12/",
        },
    }
    base_line_summary_dir = os.path.join(
        base_line_summary_dir, "background_set_aligo_design_gaussian"
    )

elif data_set == "aligo_design_gaussian_4":
    analysis_dirs = {
        "HL": {
            "gaussian_test/aLIGODesign/stamp_analysis_anteproc-2021_8_12/",
            "gaussian_test/aLIGODesign/stamp_analysis_anteproc-2021_8_15/",
            "gaussian_test/aLIGODesign/stamp_analysis_anteproc-2021_8_16/",
            "/home/sophie.bini/public_html/magnetar_long_search/aLIGO_design/stamp_analysis_anteproc-2021_8_16/",
        },
    }
    base_line_summary_dir = os.path.join(
        base_line_summary_dir, "background_set_aligo_design_gaussian_4"
    )

elif data_set == "aligo_design_gaussian_5":
    analysis_dirs = {
        "HL": {
            "gaussian_test/aLIGODesign/stamp_analysis_anteproc-2021_8_12/",
            "gaussian_test/aLIGODesign/stamp_analysis_anteproc-2021_8_15/",
            "gaussian_test/aLIGODesign/stamp_analysis_anteproc-2021_8_16/",
            "/home/sophie.bini/public_html/magnetar_long_search/aLIGO_design/stamp_analysis_anteproc-2021_8_16/",
            "/home/kara.merfeld/public_html/STAMP_testing/aLIGODesign/stamp_analysis_anteproc-2021_8_20/",
        },
    }
    base_line_summary_dir = os.path.join(
        base_line_summary_dir, "background_set_aligo_design_gaussian_5"
    )


# Find cut lines preprocessing
"""Searching the STAMP backgrounds for lines, where a line is defined as having a max frequency and min frequency within 3 Hz or less"""

full_all_lines_info = {}
full_all_lines_count = {}
full_mult_lines_info = {}
full_mult_lines_count = {}
full_cluster_count_ab_th = {}

# Looping through each threshold for counting lines and SNRs
for threshold in cut_thresholds:
    if threshold == "none":
        threshold_snr = None
    else:
        threshold_snr = threshold
    all_lines_info = {}
    all_lines_count = {}
    mult_lines_info = {}
    mult_lines_count = {}
    cluster_count_ab_th = {}
    # line_summary_dir = os.path.join(base_line_summary_dir, "threshold_" + str(threshold))
    line_summary_dir = line_summary_directory(base_line_summary_dir, threshold)

    # Looping through each detector pair
    for ifo_pair, dir_list in analysis_dirs.items():
        all_lines_info[ifo_pair] = {}  # includes SNR info
        all_lines_count[ifo_pair] = {}  # just the counts for each frequency
        mult_lines_info[ifo_pair] = {}
        mult_lines_count[ifo_pair] = {}
        cluster_count_ab_th[
            ifo_pair
        ] = 0  # used to count all clusters about the threshold for calculating the percentage above threshold

        # looping over each trigger
        for dir in dir_list:
            (
                all_lines_info_temp,
                all_lines_count_temp,
                mult_lines_info_temp,
                mult_lines_count_temp,
                clusters_above_threshold,
            ) = get_lines(dir, threshold_snr)

            # This was used for some debugging purposes
            if 24.5 in all_lines_info_temp:
                print(all_lines_info_temp[24.5])
            if 24.5 in all_lines_info["HL"]:
                print(all_lines_info["HL"][24.5])

            # getting data for trigger
            all_lines_info[ifo_pair] = combine_info_dict(
                all_lines_info[ifo_pair], all_lines_info_temp
            )
            if 24.5 in all_lines_info["HL"]:
                print(all_lines_info["HL"][24.5])
            all_lines_count[ifo_pair] = combine_simple_dict(
                all_lines_count[ifo_pair], all_lines_count_temp
            )
            mult_lines_info[ifo_pair] = combine_info_dict(
                mult_lines_info[ifo_pair], mult_lines_info_temp
            )
            mult_lines_count[ifo_pair] = combine_simple_dict(
                mult_lines_count[ifo_pair], mult_lines_count_temp
            )
            cluster_count_ab_th[ifo_pair] += clusters_above_threshold
            # line_dir_1 = os.path.join(dir, "line_info")
            line_dir_2 = os.path.join(line_summary_dir, dir.split("/")[0])
            os.makedirs(line_dir_2, exist_ok=True)
            # line_dirs = [line_dir_1, line_dir_2]
            line_dirs = [line_dir_2]  # only one output directory in use now

            # Creating histograms and scatterplots
            hist_data = [val for key, val in all_lines_count_temp.items()]
            histogram_data(hist_data, line_dir_2, "line_appearances")
            hist_data_2 = [val for key, val in mult_lines_count_temp.items()]
            histogram_data(hist_data_2, line_dir_2, "multiple_line_appearances")
            histogram_data(
                [x / 1260 * 100 for x in hist_data_2],
                line_dir_2,
                "multiple_line_appearances_percentage",
                20,
                percentage=True,
            )
            histogram_data(
                [x / clusters_above_threshold * 100 for x in hist_data_2],
                line_dir_2,
                "multiple_line_appearances_percentage_above_threshold",
                20,
                percentage=True,
            )
            scatter_data(
                mult_lines_info[ifo_pair], line_dir_2, "snr_vs_frequency_mult_lies"
            )
            scatter_data(all_lines_info[ifo_pair], line_dir_2, "snr_vs_frequency")

            # Saving data to JSON, CSV, and HTML for each trigger
            for line_dir in line_dirs:
                os.makedirs(line_dir, exist_ok=True)
                with open(os.path.join(line_dir, "all_line_info.json"), "w") as outfile:
                    json.dump(all_lines_info_temp, outfile, indent=4, sort_keys=True)
                with open(
                    os.path.join(line_dir, "all_line_counts.json"), "w"
                ) as outfile:
                    json.dump(all_lines_count_temp, outfile, indent=4, sort_keys=True)
                with open(
                    os.path.join(line_dir, "mult_line_info.json"), "w"
                ) as outfile:
                    json.dump(mult_lines_info_temp, outfile, indent=4, sort_keys=True)
                with open(
                    os.path.join(line_dir, "mult_line_counts.json"), "w"
                ) as outfile:
                    json.dump(mult_lines_count_temp, outfile, indent=4, sort_keys=True)
                with open(
                    os.path.join(line_dir, "clusters_above_threshold.json"), "w"
                ) as outfile:
                    json.dump(
                        [clusters_above_threshold], outfile, indent=4, sort_keys=True
                    )

                csv_filename = os.path.join(line_dir, "line_info_by_freq.csv")
                html_filename = os.path.join(line_dir, "line_info_by_freq.html")
                info_to_csv(csv_filename, all_lines_info_temp, clusters_above_threshold)
                csv_file_to_html(csv_filename, html_filename)

                csv_filename = os.path.join(line_dir, "line_info.csv")
                html_filename = os.path.join(line_dir, "line_info.html")
                info_to_csv(
                    csv_filename,
                    all_lines_info_temp,
                    clusters_above_threshold,
                    sort_by="count",
                )
                csv_file_to_html(csv_filename, html_filename)

                csv_filename = os.path.join(line_dir, "line_info_by_snr.csv")
                html_filename = os.path.join(line_dir, "line_info_by_snr.html")
                # info_to_csv_by_snr(csv_filename, all_lines_info_temp, clusters_above_threshold)
                info_to_csv(
                    csv_filename,
                    all_lines_info_temp,
                    clusters_above_threshold,
                    sort_by="SNR",
                )
                csv_file_to_html(csv_filename, html_filename)

    # Saving data to JSON, CSV, and HTML for all data
    with open(os.path.join(line_summary_dir, "all_line_info.json"), "w") as outfile:
        json.dump(all_lines_info, outfile, indent=4, sort_keys=True)
    with open(os.path.join(line_summary_dir, "all_line_counts.json"), "w") as outfile:
        json.dump(all_lines_count, outfile, indent=4, sort_keys=True)
    with open(os.path.join(line_summary_dir, "mult_line_info.json"), "w") as outfile:
        json.dump(mult_lines_info, outfile, indent=4, sort_keys=True)
    with open(os.path.join(line_summary_dir, "mult_line_counts.json"), "w") as outfile:
        json.dump(mult_lines_count, outfile, indent=4, sort_keys=True)
    with open(
        os.path.join(line_summary_dir, "clusters_above_threshold.json"), "w"
    ) as outfile:
        json.dump(cluster_count_ab_th, outfile, indent=4, sort_keys=True)

    # Saving data to JSON, CSV, and HTML for each IFO pair and also creating histograms, although the data saved ended up being all of the data
    for ifo_pair in mult_lines_count:
        save_dir = os.path.join(line_summary_dir, ifo_pair)
        os.makedirs(save_dir, exist_ok=True)
        hist_data = [val for key, val in all_lines_count[ifo_pair].items()]
        histogram_data(hist_data, save_dir, "line_appearances", 20)
        hist_data_2 = [val for key, val in all_lines_count[ifo_pair].items() if val > 1]
        histogram_data(hist_data_2, save_dir, "multiple_line_appearances", 20)
        hist_data_3 = [val for key, val in mult_lines_count[ifo_pair].items()]
        histogram_data(
            hist_data_3, save_dir, "line_multiple_per_trigger_appearances", 20
        )

        csv_filename = os.path.join(
            line_summary_dir, "line_info_" + ifo_pair + "_by_freq.csv"
        )
        html_filename = os.path.join(
            line_summary_dir, "line_info_" + ifo_pair + "_by_freq.html"
        )
        info_to_csv(
            csv_filename,
            all_lines_info[ifo_pair],
            cluster_count_ab_th[ifo_pair],
            total_N[ifo_pair],
        )
        csv_file_to_html(csv_filename, html_filename)

        csv_filename = os.path.join(line_summary_dir, "line_info_" + ifo_pair + ".csv")
        html_filename = os.path.join(
            line_summary_dir, "line_info_" + ifo_pair + ".html"
        )
        info_to_csv(
            csv_filename,
            all_lines_info[ifo_pair],
            cluster_count_ab_th[ifo_pair],
            total_N[ifo_pair],
            sort_by="count",
        )
        csv_file_to_html(csv_filename, html_filename)

        csv_filename = os.path.join(
            line_summary_dir, "line_info_" + ifo_pair + "_by_snr.csv"
        )
        html_filename = os.path.join(
            line_summary_dir, "line_info_" + ifo_pair + "_by_snr.html"
        )
        info_to_csv(
            csv_filename,
            all_lines_info[ifo_pair],
            cluster_count_ab_th[ifo_pair],
            total_N[ifo_pair],
            sort_by="SNR",
        )
        csv_file_to_html(csv_filename, html_filename)

    try:
        hist_data_HL = [val for key, val in mult_lines_count["HL"].items()]
        histogram_data(
            hist_data_HL,
            line_summary_dir,
            "line_multiple_per_trigger_appearances_HL",
            200,
            (0, 200),
        )
        histogram_data(
            hist_data_HL,
            line_summary_dir,
            "line_multiple_per_trigger_appearances_HL_zoom",
            200,
            (0, 200),
            [0, 200],
            [0, 25],
        )
        histogram_data(
            [x / 1260 / 6 * 100 for x in hist_data_HL],
            line_summary_dir,
            "line_multiple_per_trigger_appearances_HL_percentage",
            200,
        )  # , (0, 200))
        histogram_data(
            [x / cluster_count_ab_th["HL"] * 100 for x in hist_data_HL],
            line_summary_dir,
            "line_multiple_per_trigger_appearances_HL_percentage_ab_th",
            200,
        )  # , (0, 200))
    except:
        print("No HL ifo pair.")

    try:
        hist_data_HV = [val for key, val in mult_lines_count["HV"].items()]
        histogram_data(
            hist_data_HV,
            line_summary_dir,
            "line_multiple_per_trigger_appearances_HV",
            42,
            (0, 42),
        )
        histogram_data(
            hist_data_HV,
            line_summary_dir,
            "line_multiple_per_trigger_appearances_HV_zoom",
            42,
            (0, 42),
            [0, 44],
            [0, 15],
        )
        histogram_data(
            [x / 1260 / 3 * 100 for x in hist_data_HV],
            line_summary_dir,
            "line_multiple_per_trigger_appearances_HV_percentage",
            42,
        )  # , (0, 42))
        histogram_data(
            [x / cluster_count_ab_th["HV"] * 100 for x in hist_data_HV],
            line_summary_dir,
            "line_multiple_per_trigger_appearances_HV_percentage_ab_th",
            42,
        )  # , (0, 42))
    except:
        print("No HV ifo pair.")

    try:
        hist_data_LV = [val for key, val in mult_lines_count["LV"].items()]
        histogram_data(
            hist_data_LV,
            line_summary_dir,
            "line_multiple_per_trigger_appearances_LV",
            67,
            (0, 67),
        )
        histogram_data(
            hist_data_LV,
            line_summary_dir,
            "line_multiple_per_trigger_appearances_LV_zoom",
            67,
            (0, 67),
            [0, 69],
            [0, 15],
        )
        histogram_data(
            [x / 1260 / 2 * 100 for x in hist_data_LV],
            line_summary_dir,
            "line_multiple_per_trigger_appearances_LV_percentage",
            57,
        )  # , (0, 57))
        histogram_data(
            [x / cluster_count_ab_th["LV"] * 100 for x in hist_data_LV],
            line_summary_dir,
            "line_multiple_per_trigger_appearances_LV_percentage_ab_th",
            57,
        )  # , (0, 57))
    except:
        print("No LV ifo pair.")

# Find cut lines analysis

"""Identify which lines are known detector lines."""

line_data = {  # check if this needs to be reloaded.
    "H": {},
    "L": {},
    "V": None,
}

# loading H1 and L1 lines
# Gathering lines from Evan's line lists
for ifo in "HL":
    filename_base = os.path.join(line_info_dir, "O3" + ifo + "1lines")

    # load identified lines
    lines_file = filename_base + ".csv"
    with open(lines_file, "r") as infile:
        csv_reader = csv.reader(infile)
        raw_local_data = [line for line in csv_reader]
    local_data = []
    for index, row in enumerate(raw_local_data[1:]):
        temp = [float(x) for x in row[:-1]]
        lines = []
        if temp[1] == 0:
            lines += [(temp[0] - temp[5], temp[0] + temp[6])]
        if temp[1] == 1:
            lines += [
                (temp[2] + temp[0] * x - temp[5], temp[2] + temp[0] * x + temp[6])
                for x in range(int(temp[3]), int(temp[4] + 1))
            ]
        if temp[1] == 2:
            lines += [
                (temp[2] + (temp[0] - temp[5]) * x, temp[2] + (temp[0] + temp[6] * x))
                for x in range(int(temp[3]), int(temp[4] + 1))
            ]
        local_data += [[lines, index + 1, row[0], row[-1]]]
    line_data[ifo]["identified"] = local_data

    # load unidentified lines
    unidentified_lines_file = filename_base + "_Unidentified.csv"
    with open(unidentified_lines_file, "r") as infile:
        csv_reader = csv.reader(infile)
        raw_local_data_2 = [line for line in csv_reader]
    local_data_2 = [
        [float(x[0]), index, x[1]] for index, x in enumerate(raw_local_data_2)
    ]
    line_data[ifo]["unknown"] = local_data_2

# loading V1 lines
v1_filename = os.path.join(line_info_dir, "O3V1lines.txt")
with open(v1_filename, "r") as infile:
    raw_local_data_3 = [line for line in infile]
title_row = raw_local_data_3[31].split()[1:]
local_data_3 = [title_row]
v1_lines = []
for index, x in enumerate(raw_local_data_3[32:-1]):
    processed_x = x.split()[:14] + [" ".join(x.split()[14:])]
    temp_data = (
        [
            float(processed_x[0]),
            [float(val) for val in processed_x[1].split("-")],
        ]
        + [float(val) for val in processed_x[2:7]]
        + [int(val) for val in processed_x[7:9]]
        + [
            processed_x[9],
            int(processed_x[10]),
            processed_x[11],
            int(processed_x[12]),
        ]
        + processed_x[13:]
        + [index + 32]
    )
    v1_lines += [temp_data]
line_data["V"] = v1_lines

# First search all lines
line_summary_dir = line_summary_directory(base_line_summary_dir)
processed_line_data = {}
line_tracking = {}
if data_set in [
    "gaussian",
    "aligo_design_gaussian",
    "aligo_design_gaussian_4",
    "aligo_design_gaussian_5",
]:
    ifo_pairs = ["HL"]
else:
    ifo_pairs = ["HL", "HV", "LV"]
for ifo_pair in ifo_pairs:
    processed_line_data[ifo_pair] = []
    line_tracking[ifo_pair] = {}
    data = load_line_csv(ifo_pair, base_line_summary_dir)
    for index, line in enumerate(data[1:]):
        line_id = {}
        line_id["line"] = line
        print(line)
        print(line[3])
        print([x for x in line[3] if x >= 7])
        line_id["above_7"] = len([x for x in line[3] if x >= 7])
        for ifo in ifo_pair:
            line_id[ifo] = identify_line(
                line[0], ifo, line_data
            )  # using identify_line function to identify any detector lines near the line.
        processed_line_data[ifo_pair] += [line_id]
        line_tracking[ifo_pair][line[0]] = index
print(line_summary_dir)
print(base_line_summary_dir)

# Saving to JSON file
output_filename = "line_sources.json"
output_file_path = os.path.join(base_line_summary_dir, output_filename)
# print(json.dumps(processed_line_data, indent = 4))
# input("pause")
with open(output_file_path, "w") as outfile:
    json.dump(processed_line_data, outfile)
print(output_file_path)

# Find cut lines analysis part 2

"""Make markdown files with tables of lines and identified sources from processed data."""

input_filename = "line_sources.json"
with open(os.path.join(base_line_summary_dir, input_filename), "r") as infile:
    raw_data = json.load(infile)

output_list = []
output_list_ab_th = []

# print(json.dumps(raw_data, indent = 4))
# input("pause")

ifo_pair_order = []
for ifo_pair, lines in raw_data.items():
    # sorted by number clusters
    output_list += [make_md_table(lines)]  # using make_md_table to create table
    ifo_pair_order += [ifo_pair]
    print(ifo_pair)

    # sorted by number clusters above thresold
    sort_data = [x["above_7"] for x in lines]
    indices = np.argsort(sort_data)
    sorted_lines = [lines[x] for x in indices]
    sorted_lines = sorted_lines[::-1]
    output_list_ab_th += [
        make_md_table(sorted_lines)
    ]  # using make_md_table to create table

output = "\n\n".join(output_list)
output_ab_th = "\n\n".join(output_list_ab_th)

# Saving all tables
output_file = os.path.join(base_line_summary_dir, "line_analysis.md")
print(output_file)
with open(output_file, "w") as outfile:
    outfile.write(output)
output_file = os.path.join(base_line_summary_dir, "line_analysis_above_7.md")
with open(output_file, "w") as outfile:
    outfile.write(output_ab_th)

# Saving each table separately
for index, ifo_pair in enumerate(ifo_pair_order):
    print(ifo_pair)
    output_file = os.path.join(
        base_line_summary_dir, "line_analysis_" + ifo_pair + ".md"
    )
    print(output_file)
    with open(output_file, "w") as outfile:
        outfile.write(output_list[index])
    output_file = os.path.join(
        base_line_summary_dir, "line_analysis__above_7_" + ifo_pair + ".md"
    )
    print(output_file)
    with open(output_file, "w") as outfile:
        outfile.write(output_list_ab_th[index])

# Finding lines above thresholds and printing (ordered and not ordered) and creating line list
ifo_thresholds = {
    "HL": {
        "any": 15,
        7: 4,
    },
    "HV": {
        "any": 9,
        7: 2,
    },
    "LV": {
        "any": 9,
        7: 2,
    },
}

cal_lines = {  # roaming calibration lines
    "H": [1000, 1001, 1002, 1500, 1501, 1502, 2000, 2001, 2002, 2500],
    "L": [1152, 1153, 1154, 1652, 1653, 1654, 2152, 2153, 2154],
}

for ifo_pair, lines in raw_data.items():
    above_7 = []
    other = []
    print()
    print(ifo_pair)
    # print(json.dumps(lines, indent = 4))
    # print(lines[:3])
    # print(lines[0])
    # print(len(lines[0]["line"][3]))
    # input("pause")
    for line in lines:
        if line["above_7"] >= ifo_thresholds[ifo_pair][7]:
            above_7 += [line["line"][0]]
        if line["line"][1] >= ifo_thresholds[ifo_pair]["any"]:
            other += [line["line"][0]]
    additional_lines = [x for x in other if x not in above_7]
    print("above 7 lines")
    print(above_7)
    print("Other lines")
    print(other)
    print(additional_lines)
    above_7.sort()
    # other.sort()
    additional_lines.sort()
    print("sorted above 7 lines")
    print(above_7)
    # print(other)
    print("sorted other lines")
    print(additional_lines)

    line_list = above_7 + additional_lines
    line_list.sort()
    print("Preparing line list")
    print(line_list)
    new_lines = []
    for ifo, ifo_cal_lines in cal_lines.items():
        if ifo in ifo_pair:
            new_lines += ifo_cal_lines
    for x in line_list:
        add_lines = []
        if x == 60:
            add_lines += [58, 59, 61, 62]
        elif x % 60 == 0 or ("V" in ifo_pair and x % 50 == 0):
            add_lines += [x - 1, x + 1]
        new_lines += add_lines
    line_list += [x for x in new_lines if x not in line_list]
    if ifo_pair == "HL":
        line_list += [x for x in [513, 514] if x not in line_list]
    if ifo_pair == "HV":
        line_list = [x for x in line_list if x not in [24.5, 38.5]]
        line_list += [
            x
            for x in [25, 39, 49, 50, 51, 99, 100, 101, 299, 300, 301]
            if x not in line_list
        ]
    if ifo_pair == "LV":
        line_list = [x for x in line_list if x not in [305.5, 175]]
        line_list += [x for x in [306] if x not in line_list]
    line_list.sort()
    print("Full line list")
    print([int(x) if int(x) == x else x for x in line_list])
