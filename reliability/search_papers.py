"""Focused, public bibliographic search via Europe PMC. Optional, no study inputs."""

import argparse
import csv
import json
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

KEYS = {
    "smf": 'TITLE_ABS:(("single molecule footprinting" OR "single-molecule footprinting" OR "SMF-ONT" OR "NOMe-seq") AND (missing OR gaps OR uncertainty OR classification OR Bayesian OR imputation OR inference OR coverage OR sparse OR resolution))',
    "calls": 'TITLE_ABS:((chromatin OR nucleosome OR "transcription factor") AND (footprinting OR "fiber-seq" OR "single fiber") AND ("missing data" OR "measurement error" OR "network reliability" OR "partial identification" OR "sharp bounds" OR "hidden Markov" OR posterior OR "selective prediction"))',
    "tools": 'TITLE_ABS:(FootprintCharter OR HiddenFoot OR FiberHMM OR SMFNet OR (("single-molecule" OR "single molecule") AND (accessibility OR nucleosomes) AND (footprints OR footprinting) AND (classifier OR computational OR algorithm OR modeling OR software OR toolkit)))',
    "bounds": 'TITLE_ABS:((chromatin OR nucleosome OR "gene regulation") AND (footprinting OR "methyltransferase accessibility" OR "NOMe-seq" OR "Fiber-seq") AND ("partial identification" OR "all completions" OR "worst-case" OR "interval censoring" OR "Manski" OR "unresolved" OR "ambiguity" OR "informative missingness"))',
}
ENDPOINT = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?"
LIMIT = 100


def collect(output):
    catalog = {}
    counts = {}
    for label, query in KEYS.items():
        url = ENDPOINT + urlencode(
            dict(query=query, format="json", resultType="core", pageSize=LIMIT)
        )
        with urlopen(url, timeout=60) as stream:
            result = json.load(stream)
        records = result["resultList"]["result"]
        counts[label] = (result["hitCount"], len(records))
        for item in records:
            key = item["source"] + "/" + item["id"]
            record = catalog.setdefault(
                key,
                dict(
                    key=key,
                    doi=item.get("doi", ""),
                    title=" ".join(item.get("title", "").split()),
                    date=item.get("firstPublicationDate", ""),
                    queries=[],
                ),
            )
            record["queries"].append(label)
    columns = ["key", "doi", "date", "title", "queries"]
    with output.open("x", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for _, v in sorted(catalog.items()):
            writer.writerow({**v, "queries": ",".join(v["queries"])})
    print("Total hits and reviewed metadata per query", counts, "Distinct records", len(catalog))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    collect(p.parse_args().output)
