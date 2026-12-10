#!/usr/bin/env python3
"""Rank Gaussian16 conformers/isomers by G = E(SP) + Gibbs correction.

Usage:  python3 rankconf.py [folder]      (default: current folder)

Reads every *.log in the folder. Each log should hold opt+freq and a
--Link1-- single point. Writes, into that folder:
  conformers_sorted.xyz    all last structures, lowest G first
  conformers_ranking.txt   the table that is also printed on screen
Only the Python standard library is used (works with plain python3).
"""
import glob
import os
import re
import sys

HARTREE_TO_KCAL = 627.5095

SYMBOLS = [
    "X", "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne",
    "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca",
    "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr",
    "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn",
    "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd",
    "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb",
    "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    "Tl", "Pb", "Bi", "Po", "At", "Rn",
]

SCF_RE = re.compile(r"SCF Done:\s+E\(\S+\)\s*=\s*(-?\d+\.\d+)")
GCORR_RE = re.compile(r"Thermal correction to Gibbs Free Energy=\s*(-?\d+\.\d+)")
FREQ_RE = re.compile(r"^\s*Frequencies --(.*)$")


def natural_key(path):
    name = os.path.basename(path)
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", name)]


def symbol(z):
    return SYMBOLS[z] if 0 < z < len(SYMBOLS) else "X"


def last_geometry(lines, header):
    """Return [(symbol, x, y, z), ...] from the last orientation block, or None."""
    start = None
    for i, line in enumerate(lines):
        if header in line:
            start = i
    if start is None:
        return None
    atoms = []
    # header, dashes, 2 title lines, dashes, then atoms until dashes
    for line in lines[start + 5:]:
        if line.strip().startswith("---"):
            break
        parts = line.split()
        if len(parts) < 6:
            break
        z = int(parts[1])
        x, y, zc = float(parts[-3]), float(parts[-2]), float(parts[-1])
        atoms.append((symbol(z), x, y, zc))
    return atoms or None


def parse_log(path):
    with open(path, "r", errors="replace") as fh:
        lines = fh.read().splitlines()

    res = {"name": os.path.splitext(os.path.basename(path))[0],
           "warnings": [], "e_sp": None, "g_corr": None, "atoms": None}

    gcorr_line = None
    for i, line in enumerate(lines):
        m = GCORR_RE.search(line)
        if m:
            res["g_corr"] = float(m.group(1))
            gcorr_line = i

    # single point = last SCF Done AFTER the freq part
    if gcorr_line is not None:
        for line in lines[gcorr_line:]:
            m = SCF_RE.search(line)
            if m:
                res["e_sp"] = float(m.group(1))

    res["atoms"] = (last_geometry(lines, "Standard orientation:")
                    or last_geometry(lines, "Input orientation:"))

    n_imag = 0
    for line in lines:
        m = FREQ_RE.match(line)
        if m:
            n_imag += sum(1 for v in m.group(1).split() if float(v) < 0)
    if n_imag:
        res["warnings"].append("{} imag. freq.".format(n_imag))

    if any("Error termination" in l for l in lines):
        res["warnings"].append("Error termination")
    elif not _ends_normally(lines):
        res["warnings"].append("not finished")

    if res["g_corr"] is None:
        res["warnings"].append("no Gibbs corr.")
    elif res["e_sp"] is None:
        res["warnings"].append("no SP energy")
    if res["atoms"] is None:
        res["warnings"].append("no geometry")
    return res


def _ends_normally(lines):
    """True if the last non-empty line is a Normal termination line."""
    for line in reversed(lines):
        if line.strip():
            return "Normal termination" in line
    return False


def main():
    folder = sys.argv[1] if len(sys.argv) > 1 else "."
    logs = sorted(glob.glob(os.path.join(folder, "*.log")), key=natural_key)
    if not logs:
        print("No .log files in {}".format(os.path.abspath(folder)))
        return 1

    results = [parse_log(p) for p in logs]
    good = [r for r in results
            if r["e_sp"] is not None and r["g_corr"] is not None and r["atoms"]]
    skipped = [r for r in results if r not in good]
    for r in good:
        r["g"] = r["e_sp"] + r["g_corr"]
    good.sort(key=lambda r: r["g"])
    g_min = good[0]["g"] if good else 0.0

    out = []
    out.append("Folder: {}".format(os.path.abspath(folder)))
    out.append("Read {} .log files, ranked {}, skipped {}.".format(
        len(results), len(good), len(skipped)))
    out.append("G = E(SP) + Gibbs correction;  dG relative to rank 1 (1 Eh = {} kcal/mol)".format(HARTREE_TO_KCAL))
    out.append("")
    head = "{:>4}  {:<20} {:>16} {:>11} {:>16} {:>9}  {}".format(
        "Rank", "Name", "E_SP / Eh", "G_corr / Eh", "G / Eh", "dG kcal", "Warnings")
    out.append(head)
    out.append("-" * len(head))
    for i, r in enumerate(good, 1):
        r["dg"] = (r["g"] - g_min) * HARTREE_TO_KCAL
        out.append("{:>4}  {:<20} {:>16.8f} {:>11.6f} {:>16.8f} {:>9.2f}  {}".format(
            i, r["name"], r["e_sp"], r["g_corr"], r["g"], r["dg"], ", ".join(r["warnings"])))
    if skipped:
        out.append("")
        out.append("Skipped (missing data):")
        for r in skipped:
            out.append("      {:<20} {}".format(r["name"], ", ".join(r["warnings"])))

    text = "\n".join(out) + "\n"
    print(text, end="")

    with open(os.path.join(folder, "conformers_ranking.txt"), "w", newline="\n") as fh:
        fh.write(text)

    with open(os.path.join(folder, "conformers_sorted.xyz"), "w", newline="\n") as fh:
        for r in good:
            fh.write("{}\n".format(len(r["atoms"])))
            fh.write("{}  G = {:.8f} Eh  dG = {:.2f} kcal/mol\n".format(r["name"], r["g"], r["dg"]))
            for s, x, y, z in r["atoms"]:
                fh.write("{:<2} {:>14.8f} {:>14.8f} {:>14.8f}\n".format(s, x, y, z))
    print("Wrote conformers_sorted.xyz and conformers_ranking.txt")
    return 0


if __name__ == "__main__":
    sys.exit(main())
