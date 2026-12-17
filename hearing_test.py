#!/usr/bin/env python3
"""Hearing test using trains of pure tones, producing Pure Tone Audiogram plots.

Python port of ``hearing_test.m``.

For each ear and each test frequency, a train of three pure tones is played
starting at the lowest hearing level and stepping up in 5 dB increments until
the participant reports hearing the tones. After each "Yes", the level drops
by 15 dB (3 steps) and the ascent is repeated, for 3 repetitions in total.
The threshold at each frequency is the median of the three heard levels.

Outputs (in ``out_path``):
    <name>_<time>_log.txt                 trial-by-trial log
    <time>/<name>_results.txt             tab-separated results table
    <time>/<name>_results_audiogram.png   audiogram plot for both ears

Usage::

    python hearing_test.py                 # GUI dialogs for responses
    python hearing_test.py --no-gui        # respond at the command line
    python hearing_test.py --debug         # no audio, random responses

Author: Pradeep D, Uhlhaas lab,
Institute of Neuroscience & Psychology, University of Glasgow, Glasgow, UK
(C) 2022. Python port 2026.
"""

import argparse
import os
import time

import numpy as np

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
# path to store the results
OUT_PATH = "./results/"

# list of frequencies to be tested in kHz (standard PTA frequencies)
LIST_FREQ = [0.25, 0.5, 1, 2, 4, 6, 8]

# list of dB(HL) hearing levels to systematically test hearing
LIST_DB_HL = list(range(0, 86, 5))

# number of repetitions
NUM_REPETITIONS = 3

# ear sides that need to be tested
EAR_SIDES = ["Left", "Right"]

# sampling frequency in Hz
SAMP_FREQ = 48000

# max hearing level that can be tested
MAX_DB_HL = 85

# question and title for the response window
RESP_QUESTION = "did you hear these tones?"
RESP_TITLE = "Please respond"

# strings to display for both options, and the default choice
STR_CHOICE_1 = "Yes"
STR_CHOICE_2 = "No"
STR_DEF_CHOICE = STR_CHOICE_2

# colours for the audiogram plot
COL = ["b", "r"]

# statement to display between runs
INTER_EAR_STATEMENT = "Press Enter to continue testing on other ear"

# names for header columns
HEADER_NAMES = ["Ear", "Freq", "dB HL", "Repeat", "Choice", "Latency"]


# ---------------------------------------------------------------------------
# Stimulus generation
# ---------------------------------------------------------------------------
def window_adsr(data, samp_rate=44100, window_ms=10):
    """Apply a raised cosine (Hann) window at the onset and offset of data.

    Used to shape the attack and decay characteristics of stimuli.

    Parameters
    ----------
    data : ndarray
        Input data, 1-D or (time x channels).
    samp_rate : float
        Sampling rate in Hz.
    window_ms : float
        Attack or decay duration in ms.

    Returns
    -------
    ndarray
        Windowed data in (time x channels) format.
    """
    out_data = np.array(data, dtype=np.float64, copy=True)
    if out_data.ndim == 1:
        out_data = out_data[:, np.newaxis]
    elif out_data.shape[0] < out_data.shape[1]:
        out_data = out_data.T.copy()

    if out_data.shape[1] > 2:
        print("Warning: unsupported data")

    # length of the window and the Hann (raised cosine) window function
    win_len = int(round(window_ms / 1000 * samp_rate))
    hann_win = (1 - np.cos(np.linspace(0, 2 * np.pi, 2 * win_len))) / 2

    # onset uses the first half (attack), offset the second half (decay)
    out_data[:win_len, :] *= hann_win[:win_len, np.newaxis]
    out_data[-win_len:, :] *= hann_win[win_len:, np.newaxis]
    return out_data


def generate_tones(tone_freq=1000, ear="Left", samp_rate=48000):
    """Generate a stereo train of pure tones presented to one ear.

    Returns
    -------
    ndarray, shape (n_samples, 2)
        Stereo stimulus with the tones in the requested ear's channel.
    """
    tone_dur = 0.2              # duration of each tone in s
    int_tone_interval = 0.100   # inter tone interval in s
    rms_level = 0.7             # RMS level of the tones
    num_tones = 3               # number of tones in a train
    onset_duration = 20         # onset/offset duration of each tone in ms

    # standard tone with the requested RMS level
    t_vec = np.arange(int(round(tone_dur * samp_rate))) / samp_rate
    std_tone = np.sin(2 * np.pi * tone_freq * t_vec)
    std_tone = rms_level * std_tone / np.std(std_tone, ddof=1)

    # shape the onset and offset of the tone
    std_tone = window_adsr(std_tone, samp_rate, onset_duration)

    # train of tones separated by gaps
    int_tone_gap = np.zeros((int(round(int_tone_interval * samp_rate)), 1))
    stimulus = np.vstack([std_tone, int_tone_gap] * (num_tones - 1) + [std_tone])

    # convert to stereo
    silence = np.zeros_like(stimulus)
    if ear.lower() == "left":
        return np.hstack([stimulus, silence])
    if ear.lower() == "right":
        return np.hstack([silence, stimulus])
    raise ValueError("ear must be 'Left' or 'Right'")


# ---------------------------------------------------------------------------
# User interaction
# ---------------------------------------------------------------------------
def play(stimulus, samp_rate):
    """Play a stimulus and block until playback has finished."""
    import sounddevice as sd
    sd.play(stimulus, samp_rate)
    sd.wait()


def questdlg(question, title, choices, default):
    """Modal dialog with buttons, like MATLAB's questdlg.

    Returns the chosen button's label, or '' if the window was closed.
    """
    import tkinter as tk

    result = {"value": ""}
    root = tk.Tk()
    root.title(title)
    root.resizable(False, False)
    root.attributes("-topmost", True)

    tk.Label(root, text=question, padx=20, pady=15, wraplength=400).pack()
    frame = tk.Frame(root, pady=10)
    frame.pack()

    def choose(value):
        result["value"] = value
        root.destroy()

    for choice in choices:
        btn = tk.Button(frame, text=choice, width=10,
                        command=lambda c=choice: choose(c))
        btn.pack(side=tk.LEFT, padx=8)
        if choice == default:
            btn.focus_set()
            root.bind("<Return>", lambda e, c=choice: choose(c))

    root.protocol("WM_DELETE_WINDOW", root.destroy)
    root.update_idletasks()
    x = (root.winfo_screenwidth() - root.winfo_width()) // 2
    y = (root.winfo_screenheight() - root.winfo_height()) // 2
    root.geometry("+%d+%d" % (x, y))
    root.focus_force()
    root.mainloop()
    return result["value"]


def ask_quit():
    """Give the user an opportunity to exit. Returns True to quit."""
    print(" ")
    intent = input("Do you wish to quit? Y or [N]: ") or "n"
    if intent.lower() == "y":
        print("Quitting..")
        return True
    print("Continuing..")
    print(" ")
    return False


# ---------------------------------------------------------------------------
# Plotting
# ---------------------------------------------------------------------------
def plot_audiogram(thresholds, list_heard_levels, ears_done, file_path):
    """Plot the pure tone audiogram for each ear and save it as a PNG."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    freqs = np.asarray(LIST_FREQ)
    fig, axes = plt.subplots(1, len(EAR_SIDES), figsize=(16, 8), squeeze=False)
    for ear_indx in range(ears_done):
        ax = axes[0, ear_indx]
        c = COL[ear_indx % len(COL)]
        ax.semilogx(freqs, thresholds[ear_indx, :], c + "o-")
        ax.semilogx(freqs, list_heard_levels[ear_indx, :, :], c + "x")
        ax.set_xlabel("Pure Tone Frequency (kHz)")
        ax.set_ylabel("Hearing Threshold (dB-HL)")
        ax.set_title(EAR_SIDES[ear_indx] + " ear")
        ax.grid(True, which="both")
        ax.set_ylim(-10, 100)
        ax.set_xlim(freqs.min() - 0.1, freqs.max() + 1)
        ax.set_xticks(freqs)
        ax.set_xticklabels(["%g" % f for f in freqs])
        ax.minorticks_off()
    fig.savefig(file_path)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Experiment
# ---------------------------------------------------------------------------
def run_hearing_test(out_path=OUT_PATH, flag_enable_gui=True, flag_debug=False,
                     participant=None):
    """Run the hearing test and write log, results and audiogram files.

    Parameters
    ----------
    out_path : str
        Path to store the results.
    flag_enable_gui : bool
        Use popup windows for responses; otherwise use the command line.
    flag_debug : bool
        Skip audio and dialogs, and use random responses (for testing).
    participant : str or None
        Participant name; asked for at the command line when None.

    Returns
    -------
    thresholds : ndarray, shape (n_ears, n_freqs)
        Hearing threshold (dB HL) per ear and frequency, or None if the
        user quit early.
    """
    rng = np.random.default_rng()

    # obtain participant name
    if participant is None:
        participant = "testing" if flag_debug else (
            input("Please enter your name: ") or "Subject")

    num_ears = len(EAR_SIDES)
    num_freqs = len(LIST_FREQ)
    num_dB_HL = len(LIST_DB_HL)

    thresholds = np.zeros((num_ears, num_freqs))
    list_heard_levels = np.zeros((num_ears, num_freqs, NUM_REPETITIONS))
    results_table = []

    # ---------------- file processing ----------------
    time_suffix = time.strftime("%d-%b-%Y_%H_%M_%S")
    os.makedirs(out_path, exist_ok=True)

    if flag_debug:
        log_file_name = participant + "_log.txt"
        out_path_exp = out_path
    else:
        log_file_name = participant + "_" + time_suffix + "_log.txt"
        out_path_exp = os.path.join(out_path, time_suffix)
        os.makedirs(out_path_exp, exist_ok=True)
    out_file_name = participant + "_results"

    hlog_file = open(os.path.join(out_path, log_file_name), "w")
    hout_file = open(os.path.join(out_path_exp, out_file_name + ".txt"), "w")

    try:
        # results file header
        for name in HEADER_NAMES:
            hout_file.write("%s \t" % name)
        hout_file.write("\n\n")

        for ear_indx, ear in enumerate(EAR_SIDES):
            for fr, freq_khz in enumerate(LIST_FREQ):
                cur_freq = freq_khz * 1000

                # generate the acoustic stimulus to be tested
                stimulus_orig = generate_tones(cur_freq, ear, SAMP_FREQ)

                if not flag_debug:
                    # play sample tones at full level so the user knows
                    # what to listen for
                    play(stimulus_orig, SAMP_FREQ)
                    msg = ("In your " + ear + " ear, sample tones were played "
                           "that you need to detect at low volume")
                    if flag_enable_gui:
                        resp = questdlg(msg, RESP_TITLE, ["OK", "Cancel"], "OK")
                        response = 1 if resp == "OK" else 0
                    else:
                        resp = input(msg + ": ")
                        response = 0 if resp.lower() in ("n", "no") else 1

                    # if user does not make a choice, give opportunity to exit
                    if response == 0 and ask_quit():
                        return None

                # reset repeat counter and heard levels
                repeat = 0
                heard_levels = np.full(NUM_REPETITIONS, max(LIST_DB_HL), dtype=float)

                # loop counters: jj = hearing level index, ii = trial number
                jj = 0
                ii = 1

                # iterate over hearing levels
                while jj < num_dB_HL:
                    cur_dB_HL = min(LIST_DB_HL[jj], MAX_DB_HL)

                    print("Ear: %s Freq: %g Trial: %d" % (ear, cur_freq, ii))
                    hlog_file.write("Ear: %s Freq: %g dB HL: %g\n"
                                    % (ear, cur_freq, cur_dB_HL))

                    # stimulus presentation with appropriate gain level
                    gain = 10 ** ((cur_dB_HL - MAX_DB_HL) / 20)
                    stimulus = stimulus_orig * gain
                    if not flag_debug:
                        play(stimulus, SAMP_FREQ)

                    # obtain user response, measuring the latency
                    t = time.perf_counter()
                    if flag_debug:
                        # avoid UI during debug: assign a random choice
                        response = int(rng.random() > (0.1 + repeat / 4)) + 1
                        str_resp = STR_CHOICE_1 if response == 1 else STR_CHOICE_2
                    elif flag_enable_gui:
                        str_resp = questdlg(
                            "In your " + ear + " ear, " + RESP_QUESTION,
                            "Trial: %d %s" % (ii, RESP_TITLE),
                            [STR_CHOICE_1, STR_CHOICE_2], STR_DEF_CHOICE)
                        if str_resp == STR_CHOICE_1:
                            response = 1
                        elif str_resp == STR_CHOICE_2:
                            response = 2
                        else:
                            response = 0  # user closed the window
                    else:
                        resp = input(RESP_QUESTION + "  Y (1) or N (2)?: ").lower()
                        if resp in ("y", "1"):
                            str_resp, response = STR_CHOICE_1, 1
                        elif resp in ("n", "2"):
                            str_resp, response = STR_CHOICE_2, 2
                        elif resp == "":
                            str_resp, response = "", 0  # no response
                        else:
                            str_resp, response = "?", -1  # neither choice
                    resp_lat = time.perf_counter() - t

                    if flag_debug:
                        print("Response: %s   Latency: %.3f s" % (str_resp, resp_lat))
                    hlog_file.write("User choice: %s \nLatency: %.3f s\n"
                                    % (str_resp, resp_lat))

                    # record the trial details (ear index is 1-based)
                    result_cur_trial = [ear_indx + 1, cur_freq, cur_dB_HL,
                                        repeat, response, resp_lat]
                    results_table.append(result_cur_trial)
                    hout_file.write("".join("%.4g\t" % v for v in result_cur_trial))
                    hout_file.write("\n")
                    hlog_file.write("\n")
                    hout_file.flush()
                    hlog_file.flush()

                    # repeat assessment logic
                    if response == 1:
                        heard_levels[repeat] = cur_dB_HL

                        # all repeat assessments complete for this frequency
                        if repeat == NUM_REPETITIONS - 1:
                            break

                        # perform a repeat trial, 15 dB (3 steps) lower
                        repeat += 1
                        jj = max(jj - 3, 0)
                    elif response == 2:
                        # not heard: go up one level
                        jj += 1
                    # otherwise (no or invalid response) repeat the same level

                    ii += 1

                    # if user does not make a choice, give opportunity to exit
                    if response == 0 and ask_quit():
                        return None

                # threshold at this frequency: median of the heard levels
                list_heard_levels[ear_indx, fr, :] = heard_levels
                thresholds[ear_indx, fr] = np.median(heard_levels)

            # save the audiogram after the last ear
            if ear_indx == num_ears - 1:
                plot_audiogram(thresholds, list_heard_levels, num_ears,
                               os.path.join(out_path_exp,
                                            out_file_name + "_audiogram.png"))
                print("Writing plots at: " + out_path_exp)

            # display inter run message
            print(" ")
            hlog_file.write("\n\n")

            # pause between ears, except after the last ear
            if ear_indx < num_ears - 1 and not flag_debug:
                print(INTER_EAR_STATEMENT)
                input()
    finally:
        # close the log file and results file
        hlog_file.close()
        hout_file.close()

    return thresholds


def main(argv=None):
    p = argparse.ArgumentParser(
        description="Pure tone hearing test producing an audiogram.")
    p.add_argument("--out-path", default=OUT_PATH, help="path to store the results")
    p.add_argument("--no-gui", action="store_true",
                   help="respond at the command line instead of popup windows")
    p.add_argument("--debug", action="store_true",
                   help="no audio or dialogs; random responses (for testing)")
    p.add_argument("--name", default=None, help="participant name")
    a = p.parse_args(argv)
    run_hearing_test(out_path=a.out_path, flag_enable_gui=not a.no_gui,
                     flag_debug=a.debug, participant=a.name)


if __name__ == "__main__":
    main()
