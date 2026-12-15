"""Validate a kira-scg release tag and check the crates.io sparse index."""

import json
import os
from pathlib import Path
import re
import subprocess
import tomllib


INDEX_URL = "https://index.crates.io/ki/ra/kira-scg"


def release_version(package, tag):
    if package["name"] != "kira-scg":
        raise ValueError("Expected the kira-scg package")
    version = package["version"]
    if not re.fullmatch(r"[0-9]+\.[0-9]+\.[0-9]+", version):
        raise ValueError("Expected a stable release version")
    if tag not in (version, f"v{version}"):
        raise ValueError(f"Expected release tag v{version} or {version}")
    return version


def is_available(index, version):
    # Yanked versions remain reserved. An unreadable index must fail closed.
    entries = [json.loads(line) for line in index.splitlines()]
    if not entries or any(
        not isinstance(entry, dict)
        or entry.get("name") != "kira-scg"
        or not isinstance(entry.get("vers"), str)
        or not entry["vers"]
        for entry in entries
    ):
        raise ValueError("Invalid crates.io index for kira-scg")
    return all(entry["vers"] != version for entry in entries)


def main():
    source = Path("source")
    with (source / "Cargo.toml").open("rb") as manifest:
        package = tomllib.load(manifest)["package"]
    version = release_version(package, os.environ["RELEASE_TAG"])
    revision = subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=source, text=True
    ).strip()
    expected_revision = os.environ.get("EXPECTED_REVISION")
    if expected_revision:
        expected_commit = subprocess.check_output(
            ["git", "rev-parse", f"{expected_revision}^{{commit}}"],
            cwd=source,
            text=True,
        ).strip()
        if revision != expected_commit:
            raise ValueError("The release tag no longer points to the event commit")
    index = subprocess.check_output([
        "curl", "--fail", "--silent", "--show-error", "--retry", "3",
        "--max-time", "30", "--header", "Cache-Control: no-cache", INDEX_URL,
    ])
    available = is_available(index, version)
    if not available:
        print(f"kira-scg {version} already exists on crates.io. Skipping publication.")
    with Path(os.environ["GITHUB_OUTPUT"]).open("a", encoding="utf-8") as output:
        print(f"version={version}", file=output)
        print(f"revision={revision}", file=output)
        print(f"available={str(available).lower()}", file=output)


if __name__ == "__main__":
    main()
