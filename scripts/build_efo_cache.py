#!/usr/bin/env python
"""
Cache the ontologies used for offline cell-line normalisation.

Two ontologies are cached side by side under ./cache/<ACRONYM>:

  * EFO  - Experimental Factor Ontology. Imports the immortalised cell lines it
           knows about, the Cell Ontology / CL (primary cell types) and UBERON
           (tissues), covering most of the `cell_line` column.
  * CVCL - Cellosaurus. The authoritative cell-line resource, carrying the many
           specific lines EFO does not. Cellosaurus ships only as OBO, which
           owlready2/text2term cannot read, so we convert it to OWL with ROBOT
           first (ROBOT + a JRE are baked into the text2term container).

Run this ONCE (needs internet). The NORMALISE_CELLLINES step then stages and
reuses the ./cache directory fully offline.
"""
import argparse
import shutil
import subprocess
import urllib.request
from pathlib import Path

import text2term

CACHE_FOLDER = ".cache"


def cache_from_url(url: str, acronym: str, base_iris=()):
    print(f"Caching {acronym} from {url} ...")
    text2term.cache_ontology(url, acronym, base_iris=base_iris, cache_folder=CACHE_FOLDER)
    _verify(acronym)


def cache_cellosaurus(obo_url: str, acronym: str, work_dir: Path):
    """Download the Cellosaurus OBO, convert OBO->OWL with ROBOT, then cache it."""
    if shutil.which("robot") is None:
        raise SystemExit(
            "ROBOT not found on PATH; rebuild the text2term container from "
            "Singularity_text2term.def (it installs ROBOT + a JRE) before "
            "caching Cellosaurus, or drop CVCL from --ontologies.")
    work_dir.mkdir(parents=True, exist_ok=True)
    obo_path = work_dir / "cellosaurus.obo"
    owl_path = work_dir / "cellosaurus.owl"

    print(f"Downloading Cellosaurus OBO from {obo_url} ...")
    urllib.request.urlretrieve(obo_url, obo_path)
    print(f"  downloaded {obo_path.stat().st_size / 1e6:.0f} MB")

    print("Converting OBO -> OWL with ROBOT (this is memory-heavy; see "
          "ROBOT_JAVA_ARGS) ...")
    subprocess.run(["robot", "convert", "--input", str(obo_path),
                    "--output", str(owl_path), "--format", "owl"], check=True)

    cache_from_url(owl_path.resolve().as_uri(), acronym)


def _verify(acronym: str):
    pickle_file = Path(CACHE_FOLDER) / acronym / f"{acronym}-term-details.pickle"
    if pickle_file.exists():
        print(f"✓ Cached to {Path(CACHE_FOLDER) / acronym}")
    else:
        raise SystemExit(f"Caching failed: {pickle_file} was not created")


def main():
    p = argparse.ArgumentParser(description="Cache EFO (+ Cellosaurus) for offline text2term mapping.")
    p.add_argument("--ontologies", default="EFO,CVCL",
                   help="Comma-separated acronyms to cache (EFO, CVCL)")
    p.add_argument("--efo-url", default="http://www.ebi.ac.uk/efo/efo.owl",
                   help="OWL URL for EFO")
    p.add_argument("--cellosaurus-obo-url",
                   default="https://ftp.expasy.org/databases/cellosaurus/cellosaurus.obo",
                   help="Cellosaurus OBO release URL (converted to OWL via ROBOT)")
    p.add_argument("--work-dir", default=".cvcl_build",
                   help="Scratch dir for the Cellosaurus download/convert")
    args = p.parse_args()

    wanted = [a.strip().upper() for a in args.ontologies.split(",") if a.strip()]
    for acronym in wanted:
        if acronym == "EFO":
            cache_from_url(args.efo_url, "EFO")
        elif acronym in ("CVCL", "CELLOSAURUS"):
            cache_cellosaurus(args.cellosaurus_obo_url, "CVCL", Path(args.work_dir))
        else:
            raise SystemExit(f"Unknown ontology acronym: {acronym}")


if __name__ == "__main__":
    main()
