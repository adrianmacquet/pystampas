"""
Script to generate ad hoc monochromatic waveforms (sine Gaussian, sine damped,
half sine Gaussian, etc).
This script just calls the generating functions defined in pystampas.waveform.
Generated waveforms are written to a file and placed in the pystampas/waveforms
directory.

"""

import argparse

from pystampas.waveforms import (generate_damped_sine,
                                 generate_half_sine_Gaussian,
                                 generate_sine_Gaussian)


def parse_input():
    """Parse user arguments.

    Returns
    -------
    args : argparse.Namespace
        Object that contains arguments.
    """

    parser = argparse.ArgumentParser(description="parse!")
    parser.add_argument("--type", type=str, help="Type of signal")
    parser.add_argument("--f0", type=float, help="Central frequency.")
    parser.add_argument("--tau", type=float, help="Decay time.")
    parser.add_argument("--h0", type=float, help="Amplitude.")
    parser.add_argument("--save", type=float,
                        help="Save file in pystampas/waveforms/data. Default is False",
                        default=False)
    parser.add_argument("--fs", type=int, help="Sample rate. Default is 4096 Hz.",
                        default=4096)

    args = parser.parse_args()

    return args


args = parse_input()

print(args)

# Parse type
if args.type == "halfSineGaussian":
    _ = generate_half_sine_Gaussian(args.tau, args.f0, args.h0, fs=args.fs, save=args.save)

if args.type == "dampedSine":
    _ = generate_damped_sine(args.tau, args.f0, args.h0, fs=args.fs, save=args.save)

if args.type == "sineGaussian":
    _ = generate_sine_Gaussian(args.tau, args.f0, args.h0, fs=args.fs, save=args.save)

    
