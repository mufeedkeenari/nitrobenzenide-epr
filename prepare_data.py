"""Extract the three analysis windows from the versioned Zenodo source archive."""

import argparse
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from spectra import FIELD_G_GHZ

ARCHIVE_SHA256 = "2ab9673a10b7dea3666b16d674b7082394a42d0ea65adce1480a17ba98e8b049"
SCANS = {
    "khmds-crown": (
        "KHMDS + 15-crown-5",
        "EPR/KHMDS/Nitrobenzene_10mM/Nitrobenzene_KHMDS_15Crown_1_1_1_molar_ratio/"
        "NB_Crown_KHMDS_THF_298K_20dB_01G_3scans",
    ),
    "khmds-cryptand": (
        "KHMDS + [2.2.2] cryptand",
        "EPR/KHMDS/Nitrobenzene_10mM/Nitrobenzene_KHMDS_22Crypt_1_1_1_molar_ratio/"
        "25dB_01G_10scans",
    ),
    "kotbu-cryptand": (
        "KOtBu + [2.2.2] cryptand",
        "EPR/KOtBu/Nitrobenzene_10mM/Nitrobenzene_KOtBu_222Crypt_1_1_1_molar_ratio/"
        "NB_Crypt_KtButOx_THF_298K_20dB_01G_1scan",
    ),
}


def prepare(read_pair, output):
    output.mkdir(parents=True, exist_ok=True)
    scans = {}
    for name, (label, member) in SCANS.items():
        descriptor, samples = read_pair(name, member)
        values = dict(line.split(maxsplit=1) for line in descriptor.decode("latin1").splitlines()
                      if len(line.split(maxsplit=1)) == 2)
        if (values["XUNI"].strip(), values["BSEQ"].strip(), values["IRFMT"].strip()) != ("'G'", "BIG", "D"):
            raise ValueError(f"Unexpected acquisition format for {name}.")
        start = float(values["XMIN"])
        field = np.linspace(start, start + float(values["XWID"]), int(values["XPTS"]))
        measured = np.frombuffer(samples, dtype=">f8")
        if field.size != measured.size or not np.isfinite(measured).all():
            raise ValueError(f"Invalid measured samples for {name}.")
        frequency = float(values["MWFQ"]) / 1e9
        region = np.abs(field - FIELD_G_GHZ * frequency / 2.004) <= 26.
        with (output / f"{name}.csv").open("w", encoding="utf-8", newline="") as handle:
            np.savetxt(handle, np.column_stack((field[region], measured[region])),
                       fmt=("%.2f", "%.17g"), delimiter=",",
                       header="magnetic_field_gauss,derivative_signal", comments="")
        scans[name] = {"label": label, "microwave_frequency_ghz": frequency,
                       "source_member": member, "stored_points": int(region.sum())}
    metadata = {"dataset_doi": "10.5281/zenodo.14968906", "source_archive_sha256": ARCHIVE_SHA256,
                "scans": scans}
    (output / "sources.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--output", type=Path, default=Path("data"))
    args = parser.parse_args()
    with args.archive.open("rb") as handle:
        if hashlib.file_digest(handle, "sha256").hexdigest() != ARCHIVE_SHA256:
            parser.error("The archive does not match Zenodo version 2.")
    with ZipFile(args.archive) as archive:
        prepare(lambda _, member: (archive.read(member + ".DSC"), archive.read(member + ".DTA")), args.output)
