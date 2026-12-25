"""Prepare a local TRANSFORM v1.0 working copy for HenryBGPlant."""
import argparse
import hashlib
import shutil
from pathlib import Path

DIGEST = "bdd8c71c21dd4a30cb0926b14ccf96db0f8119f83eab5c63ee5330e0cad84e06"
DRUM = Path("Fluid/Volumes/BoilerDrum.mo")
RULE = "h_riser = actualStream(riserPort.h_outflow);"
PATCH = "h_riser = noEvent(actualStream(riserPort.h_outflow));"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("upstream", type=Path, help="Extracted TRANSFORM-Library v1.0 root")
    parser.add_argument("destination", type=Path, help="A new local directory, outside the source trees")
    args = parser.parse_args()
    root = args.upstream.resolve()
    source = root / "TRANSFORM"
    target = args.destination.resolve()
    release = Path(__file__).resolve().parent.parent
    if target.exists() or any(base == target or base in target.parents for base in (root, release)):
        parser.error("Choose a new directory outside the download and this repository.")
    if not (source / DRUM).is_file() or not (root / "LICENSE.txt").is_file():
        parser.error("Point to the extracted v1.0 repository containing TRANSFORM and LICENSE.txt.")
    original = (source / DRUM).read_text(encoding="utf-8-sig")
    if hashlib.sha256(original.encode()).hexdigest() != DIGEST or original.count(RULE) != 1:
        parser.error("Unexpected BoilerDrum.mo. Use the official v1.0 tag linked in README.md.")
    target.mkdir(parents=True)
    shutil.copy2(root / "LICENSE.txt", target)
    if (root / "README.md").is_file():
        shutil.copy2(root / "README.md", target)
    lib = shutil.copytree(source, target / "TRANSFORM")
    # The study suppresses zero-flow events only in the riser stream evaluation.
    modified = original.replace(RULE, "// HenryBGPlant change: suppress riser flow-reversal chatter.\n  " + PATCH)
    (lib / DRUM).write_bytes(modified.encode("utf-8"))
    # Put simulation output alongside the private working copy, outside Git.
    plant = release / "AP1000"
    for case in ("MLP_2in", "BG_2in", "MLP_4in"):
        work = target / case
        work.mkdir()
        # These paths are generated on the reader's machine.
        commands = [
            f'openModel("{lib.as_posix()}/package.mo");',
            f'openModel("{plant.as_posix()}/HenryBGPlant/package.mo");',
            f'cd("{work.as_posix()}");',
            f'RunScript("{plant.as_posix()}/{case}.mos");',
            'getLastError();',
            f'savelog("{work.as_posix()}/dymola.log");',
        ]
        (target / f"run_{case}.mos").write_text("\n".join(commands) + "\n", encoding="utf-8")
    print("In a fresh Dymola session, run one of the run_*.mos scripts in", target)


if __name__ == "__main__":
    main()
