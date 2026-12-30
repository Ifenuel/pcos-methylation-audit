#!/usr/bin/env python3
"""Fetch the published biomarker coefficients used by 02_compute_biomarkers.R."""
import hashlib
import os
import shutil
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
GADD = "https://raw.githubusercontent.com/DanniGadd/EpiScores-for-protein-levels/a5130fab3895a0d95f0dcc8826aa9fb5e8c0fa86/"
BIOLEARN = "https://raw.githubusercontent.com/bio-learn/biolearn/d852ce4cc87935c5b50b2345318edb33ea2364a8/"

FILES = [
    ("gadd2022", "Weights_files/KORA_weights_finalised_120121.csv", GADD, "d41753e26d0618e60cbf38264ea8991c405e8357b163bb7e3c37d471aa0927b5"),
    ("gadd2022", "Weights_files/LBC_weights_finalised_120121.csv", GADD, "782e5165cd2faa339aa53bee2e17ab596ee9314ecdf5f7c479437bb084cc5f4f"),
    ("biolearn", "biolearn/data/GrimAgeV2.csv", BIOLEARN, "437290aae18c45e808b2668535e917cf381d121ab050fb2097617567fdc7f0fd"),
    ("biolearn", "biolearn/data/BMI_McCartney.csv", BIOLEARN, "1f6f5f48cb16669f5b49c2f336ede51a2476839e1545b4e31b456aff6b38604f"),
    ("biolearn", "biolearn/data/BodyFatMcCartney.csv", BIOLEARN, "02b416d7e5f4e4a6a68539b201cf43fe8294da9ebbe1fbf120dee803c9c5d365"),
    ("biolearn", "biolearn/data/HDLCholesterolMcCartney.csv", BIOLEARN, "e92469d510d656e7a9e5306d982fb51209e7745872de4b66c2f373148178f340"),
    ("biolearn", "biolearn/data/Smoking.csv", BIOLEARN, "25b4fce4f47fc6678cb2bb3bed126ac03bcc9cbf537aacd364d24fe4a27d6914"),
    ("biolearn", "biolearn/data/DNAmTL.csv", BIOLEARN, "175e704b34a546dc79f97c5699179c6ac2b99a58c0c22e1672f7065964d600a9"),
    ("biolearn", "biolearn/data/Horvath1.csv", BIOLEARN, "c35043ada7c3daec3ed604cbd18aa5098e9ab4e63a6f585608c4fcc70bbad861"),
    ("biolearn", "biolearn/data/PhenoAge.csv", BIOLEARN, "a5a6b4e4f0f2e078c071e0234bc1db85734e1a6a0520ec97203b17229e96dcd9"),
    ("biolearn", "biolearn/data/Hannum.csv", BIOLEARN, "f37744fa9ea9a18ad419b7dcf02085f1a3ba7e97b6ea3caaf0c4337c7bd37a88"),
]


def main():
    if shutil.which("curl") is None:
        raise SystemExit("curl is required")
    for folder, relative, base, expected in FILES:
        dest = ROOT / "weights" / folder / relative
        if dest.exists() and hashlib.sha256(dest.read_bytes()).hexdigest() == expected:
            print("Already present:", dest.relative_to(ROOT))
            continue
        dest.parent.mkdir(parents=True, exist_ok=True)
        part = dest.with_name(dest.name + ".part")
        try:
            subprocess.run(["curl", "--fail", "--location", "--silent", "--show-error",
                            "--retry", "2", "--connect-timeout", "30",
                            "--output", str(part), base + relative], check=True)
            actual = hashlib.sha256(part.read_bytes()).hexdigest()
            if actual != expected:
                raise SystemExit(f"SHA-256 mismatch for {relative}: {actual}")
            os.replace(part, dest)
            print("Downloaded:", dest.relative_to(ROOT))
        finally:
            if part.exists():
                part.unlink()


if __name__ == "__main__":
    main()
