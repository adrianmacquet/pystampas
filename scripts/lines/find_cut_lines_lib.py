# Find cut lines preprocessing
import json
import os

import matplotlib as mpl
import numpy as np

mpl.use("Agg")
import csv

import matplotlib.pyplot as plt
import pandas as pd


def histogram_data(
    data,
    save_path,
    save_file,
    n_bins=None,
    range=None,
    xlim=None,
    ylim=None,
    percentage=False,
):  # , xmin = None, ymin = None):
    n, bins, patches = plt.hist(x=data, bins=n_bins, range=range)

    plt.grid(axis="y", alpha=0.75)
    if percentage:
        plt.xlabel("Percentage of times line appears")
    else:
        plt.xlabel("Number of times line appears")
    plt.ylabel("Number of different lines")
    if ylim:
        plt.ylim(ylim)
    if xlim:
        plt.xlim(xlim)
    plt.savefig(os.path.join(save_path, save_file))
    plt.close()


def scatter_data(
    snr_dict, save_path, save_file, xlim=None, ylim=None
):  # , xmin = None, ymin = None):
    x_val = []
    y_val = []

    for key, val in snr_dict.items():
        for x in val["SNR"]:
            x_val += [key]
            y_val += [x]

    plt.plot(x_val, y_val, ".", markersize=5)

    plt.grid(axis="y", alpha=0.75)
    plt.ylabel("SNR")
    plt.xlabel("Frequency (Hz)")
    if ylim:
        plt.ylim(ylim)
    if xlim:
        plt.xlim(xlim)
    plt.savefig(os.path.join(save_path, save_file))
    plt.close()


def info_to_csv(
    file_name, info_dict, clusters_above_threshold_snr, base_number=1260, sort_by=None
):
    columns = [
        "Frequency (Hz)",
        "Number",
        "Percentage",
        "SNRs",
        "Percentage Above Threshold (N = " + str(clusters_above_threshold_snr) + ")",
    ]
    csv_data = []
    sort_data = []
    for line, item in info_dict.items():
        snrs = [x for x in np.around(item["SNR"], decimals=2)]
        snrs.sort()
        snrs = [str(x) for x in snrs[::-1]]
        count = item["count"]
        percentage = np.around(count / base_number * 100, decimals=2)
        percentage_ab_th = np.around(
            count / clusters_above_threshold_snr * 100, decimals=2
        )
        line_data = [line, count, percentage, "; ".join(snrs), percentage_ab_th]
        csv_data += [line_data]
        if sort_by == "SNR":
            temp_snrs = [x for x in item["SNR"]]
            # print(temp_snrs)
            # input("puase")
            temp_snrs.sort()
            sort_data += [temp_snrs[::-1][0]]
        elif sort_by == "count":
            sort_data += [count]
        else:
            sort_data += [line]
    if sort_by == "count":
        data = pd.DataFrame(csv_data, columns=columns)
        data = data.sort_values(
            ["Number", "SNRs", "Frequency (Hz)"], ascending=[False, False, True]
        )
        data.to_csv(file_name, index=False)
    else:
        indices = np.argsort(sort_data)
        if sort_by:
            csv_data = [csv_data[x] for x in indices[::-1]]
        else:
            csv_data = [csv_data[x] for x in indices]
        csv_data = [columns] + csv_data
        with open(file_name, "w") as outfile:
            csv_writer = csv.writer(outfile)
            csv_writer.writerows(csv_data)


def csv_file_to_html(csv_file, html_file):
    csv_data = pd.read_csv(csv_file)
    html_file_name = csv_data.to_html(html_file)
    print(html_file_name)


def get_lines(analysis_dir, threshold):
    if not threshold:
        threshold = -1e20
    file_path = os.path.join(analysis_dir, "plotlisting.json")

    with open(file_path, "r") as infile:
        data = json.load(infile)

    lines = []
    clusters_above_threshold = 0

    for x in data["plot_info"]:
        if float(x["SNR"]) >= threshold:
            clusters_above_threshold += 1
        min_f = int(x["label_info"][2].split(" = ")[-1])
        max_f = int(x["label_info"][3].split(" = ")[-1])
        if max_f - min_f <= 3:
            mean_f = (max_f + min_f) / 2
            info = {}
            info["SNR"] = x["SNR"]
            info["central_freq"] = mean_f
            lines += [info]

    num_lines = {}
    for line in lines:
        if float(line["SNR"]) >= threshold:
            freq = line["central_freq"]
            if freq not in num_lines:
                num_lines[freq] = {}
                num_lines[freq]["SNR"] = []
                num_lines[freq]["count"] = 0
            num_lines[freq]["count"] += 1
            num_lines[freq]["SNR"] += [line["SNR"]]

    num_lines_count_only = {key: x["count"] for key, x in num_lines.items()}

    repeating_lines = {key: x for key, x in num_lines.items() if x["count"] > 1}
    repeating_lines_count_only = {key: x["count"] for key, x in repeating_lines.items()}

    return (
        num_lines,
        num_lines_count_only,
        repeating_lines,
        repeating_lines_count_only,
        clusters_above_threshold,
    )


def combine_simple_dict(first, second):
    for key, value in second.items():
        if key not in first:
            first[key] = 0
        first[key] += value
    return first


def combine_info_dict(first, second):
    for key, value in second.items():
        if key not in first:
            first[key] = {"SNR": [], "count": 0}
        for key_2 in value:
            first[key][key_2] += value[key_2]
    return first


# Find cut lines analysis


def identify_HL_line(line, ifo, line_data, diffs=[0.5]):
    matched_lines = {}
    for key in diffs:
        matched_lines["identified_" + str(key)] = []
        matched_lines["unknown_" + str(key)] = []
    for ref_line in line_data[ifo]["identified"]:
        found = False
        for key in diffs:
            found_lines = []
            if not found:
                for pair in ref_line[0]:
                    if line >= pair[0] - key and line <= pair[1] + key:
                        found_lines += [pair]
                        found = True
                if found:
                    matched_lines["identified_" + str(key)] += [
                        [found_lines]
                        + [str(len(found_lines)) + " lines"]
                        + ref_line[1:]
                    ]
    for ref_line in line_data[ifo]["unknown"]:
        found = False
        for key in diffs:
            if line >= ref_line[0] - key and line <= ref_line[0] + key and not found:
                matched_lines["unknown_" + str(key)] += [ref_line]
                found = True
    return matched_lines


def identify_V1_line(line, line_data, diffs=[0.5]):
    matched_lines = {key: [] for key in diffs}
    for ref_line in line_data["V"]:
        found = False
        for key in diffs:
            if (
                line >= ref_line[1][0] - key
                and line <= ref_line[1][1] + key
                and not found
            ):
                matched_lines[key] += [ref_line]
                found = True
    return matched_lines


def identify_line(line, ifo, line_data):
    if ifo in "HL":
        local_data = identify_HL_line(line, ifo, line_data)
    elif ifo == "V":
        local_data = identify_V1_line(line, line_data)
    return local_data


def line_summary_directory(base_line_summary_dir, threshold=None):
    line_summary_dir = os.path.join(
        base_line_summary_dir, "threshold_" + str(threshold).lower()
    )
    return line_summary_dir


def load_line_csv(ifo_pair, base_line_summary_dir, threshold=None):
    line_summary_dir = line_summary_directory(base_line_summary_dir, threshold)
    csv_filename = os.path.join(line_summary_dir, "line_info_" + ifo_pair + ".csv")
    print(csv_filename)
    with open(csv_filename, "r") as infile:
        csv_reader = csv.reader(infile)
        raw_data = [line for line in csv_reader]
    data = [raw_data[0]]
    for x in raw_data[1:]:
        row = [
            float(x[0]),
            int(x[1]),
            float(x[2]),
            [float(y) for y in x[3].split("; ")],
            float(x[4]),
        ]
        data += [row]
    return data


# Find cut lines analysis part 2


def hl_md_row_data(line, ifo, identified, combs, unknown):
    temp = []
    temp_combs = []
    keys2 = [key2 for key2 in line[ifo] if "identified" in key2]
    for key2 in keys2:
        for item in line[ifo][key2]:
            if "Apr 16 2019" not in item[4]:
                if "comb" in item[4]:
                    temp_combs += [
                        "("
                        + item[1]
                        + " at index "
                        + str(item[2])
                        + ", dF "
                        + item[3]
                        + ")"
                    ]
                else:
                    temp += [
                        item[4]
                        + " ("
                        + item[1]
                        + " at line index "
                        + str(item[2])
                        + ", F/dF "
                        + item[3]
                        + ")"
                    ]
    if temp:
        temp = ifo + ": " + ", ".join(temp)
        identified += [temp]
    else:
        identified += [":x:"]
    if temp_combs:
        temp_combs = ifo + ": " + ", ".join(temp_combs)
        combs += [temp_combs]
    else:
        combs += [":x:"]

    temp = []
    keys2 = [key2 for key2 in line[ifo] if "unknown" in key2]
    for key2 in keys2:
        for item in line[ifo][key2]:
            print(item)
            temp += ["(" + str(item[0]) + " Hz at " + str(item[1]) + ")"]
    if temp:
        temp = ifo + ": " + ", ".join(temp)
        unknown += [temp]
    else:
        unknown += [":x:"]
    return identified, combs, unknown


def v_md_row_data(line, ifo, identified, combs, unknown):
    temp = []
    temp_combs = []
    print(json.dumps(line[ifo], indent=4))
    for key2 in ["0.5"]:
        for item in line[ifo][key2]:
            value = [
                item[-2]
                + " ("
                + str(item[0])
                + " Hz at index "
                + str(item[-1])
                + ", "
                + item[-5]
                + " - "
                + item[-3]
                + ")"
            ]
            if "comb" in item[-2]:
                temp_combs += value
            else:
                temp += value
    if temp:
        temp = ifo + ": " + ", ".join(temp)
        identified += [temp]
    else:
        identified += [":x:"]
    if temp_combs:
        temp_combs = ifo + ": " + ", ".join(temp_combs)
        combs += [temp_combs]
    else:
        combs += [":x:"]

    unknown += [":x:"]
    return identified, combs, unknown


def make_md_table_row(line):
    string = [
        str(line["line"][0]),
        str(line["line"][1]),
        str(line["above_7"]),
        str(line["line"][2]),
    ]
    identified = []
    combs = []
    unknown = []
    ifos = [key for key in line if key in "HLV"]
    for ifo in ifos:
        if ifo == "V":
            identified, combs, unknown = v_md_row_data(
                line, ifo, identified, combs, unknown
            )
        else:
            identified, combs, unknown = hl_md_row_data(
                line, ifo, identified, combs, unknown
            )
    print(identified)
    identified = "//".join(identified)
    combs = "//".join(combs)
    unknown = "//".join(unknown)
    string += [identified]
    string += [combs]
    string += [unknown]
    string += [str(max(line["line"][3])) + " -- " + str(min(line["line"][3]))]
    string = "\n" + " | ".join(string)
    return string


def make_md_table(data):
    string = """| Line (Hz) | Number clusters | Number clusters SNR >= 7 | percentage | Potential source (:x:/:white_check_mark:) | Comb (:x:/:white_check_mark:) | Unknown lines (:x:/:white_check_mark:) | SNR Range |
| - | - | - | - | - | - | - | - |"""
    for line in data:
        string += make_md_table_row(line)
    return string
