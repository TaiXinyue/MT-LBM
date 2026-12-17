"""Prepare Cora from the pinned local MAT file, or import the archived paper inputs."""
import argparse
import csv
import hashlib
import shutil
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TREE_HASHES = {
    "row_tree.csv": "b211c98d81f7eb91dcc1483f35d42b6c9d104345535580d0f90e71fba865b0e5",
    "col_tree.csv": "08d6199bbf6998c749b65008c27545f35d5e0b9d62e809feac437f290834e606",
}


def check_trees(directory):
    for filename, expected in TREE_HASHES.items():
        with (directory / filename).open(newline="") as source:
            edges = sorted((int(row["parent"]), int(row["child"])) for row in csv.DictReader(source))
        canonical = "".join(f"{parent},{child}\n" for parent, child in edges).encode("ascii")
        if hashlib.sha256(canonical).hexdigest() != expected:
            raise ValueError(f"{filename} differs from the directed tree used in the paper")


def import_frozen(source, stage):
    stage.mkdir(parents=True)
    with (ROOT / "docs/data_preservation_sha256.csv").open(newline="") as manifest:
        for row in csv.DictReader(manifest):
            if not row["file"].startswith("prepared/Cora/df_1/"):
                continue
            name = Path(row["file"]).name
            path = source / name
            if hashlib.sha256(path.read_bytes()).hexdigest() != row["original_sha256"]:
                raise ValueError(f"Archived data checksum mismatch for {name}")
            shutil.copyfile(path, stage / name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--frozen", type=Path, metavar="DF_1",
                        help="Import the paper's prepared/Cora/df_1 directory")
    args = parser.parse_args()
    destination = ROOT / "prepared/Cora/df_1"
    if destination.exists():
        parser.exit(1, f"Inputs already exist at {destination}. Choose a fresh checkout to prepare them again.\n")
    with tempfile.TemporaryDirectory(prefix=".prepare-", dir=ROOT) as temp:
        stage = Path(temp) / "Cora/df_1"
        if args.frozen:
            import_frozen(args.frozen, stage)
        else:
            raw = ROOT / "raw/cora.mat"
            if not raw.is_file():
                parser.exit(1, f"Place the pinned cora.mat at {raw} (see README.md).\n")
            from cora_features import prepare_cora
            prepare_cora(Path(temp))
        check_trees(stage)
        destination.parent.mkdir(parents=True, exist_ok=True)
        stage.rename(destination)
    print(f"Prepared Cora inputs: {destination}")


if __name__ == "__main__":
    main()
