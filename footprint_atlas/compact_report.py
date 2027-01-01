"""Export the short display, every positive link and detailed counts for all pairs."""

from xml.etree import ElementTree as ET
from . import compact, compact_evidence, letters, sides, store, web


def edits(doc):
    for w in doc["windows"]:
        for r in w["edits"]:
            yield dict(
                window=w["name"],
                edit=r["edit"],
                site=r["site"],
                status=r["status"],
                sites=len(r["sites"]),
                excluded=len(r["excluded"]),
                pairs=r["pairs"],
                uncertain=r["uncertain"],
                hits=len(r["links"]),
                directions=len({z[2] for z in r["links"]}),
                visible=sum(z[:2] in w["selected"] for z in r["links"]),
                more_readable=len(r.get("readable", ())),
                extra_only_off_display=len(list(compact.outside(w, r, doc["points"]))),
                trios=r.get("sides", {}).get("tested", ""),
                trios_incomplete=r.get("sides", {}).get("skipped", ""),
                trios_paired=r.get("sides", {}).get("pairs", {}).get("hits", 0)
                if r.get("sides")
                else "",
                trios_sites=r.get("sides", {}).get("sites", {}).get("hits", 0)
                if r.get("sides")
                else "",
            )


def trios(doc):
    for w in doc["windows"]:
        for r in w["edits"]:
            for choice, _ in sides.NAMES:
                picked = r.get("sides", {}).get(choice)
                if not picked:
                    continue
                p = picked["sites"]
                row = dict(
                    window=w["name"],
                    edit=r["edit"],
                    method=choice,
                    left=p[0],
                    middle=p[1],
                    right=p[2],
                    direction=picked["direction"],
                    hits=picked["hits"],
                    weakest=picked["margin"],
                    scale=picked["scale"],
                )
                obs = sides.observed(w, p)
                if obs:
                    row.update(
                        measured=obs["n"],
                        complete=obs["complete"],
                        matches_left=obs["cells"][1],
                        matches_right=obs["cells"][2],
                        may_be_empty=int(obs["empty"]),
                        share_low=obs["conditional"][0],
                        share_high=obs["conditional"][1],
                    )
                stages = sides.estimates(w, r, p)
                flag = sides.checked(stages, picked["direction"], doc["points"])
                for name, records in stages.items():
                    for label, v in zip(("original", "edited"), records, strict=True):
                        yield dict(
                            **row,
                            repeat="" if flag is None else int(flag),
                            stage=name,
                            version=label,
                            n=v["n"],
                            equal=v["cells"][0],
                            left_only=v["cells"][1],
                            right_only=v["cells"][2],
                            neither=v["cells"][3],
                            lead=v["score"],
                            lead_min=v["sites"][0][0],
                            lead_max=v["sites"][0][1],
                            independent_lead=v["product"],
                            left_share=v["rate"],
                            site_share_min=v["sites"][1][0],
                            site_share_max=v["sites"][1][1],
                            site_empty=int(v["sites"][2]),
                            independent_share=v["rate_product"],
                            all_protected_min=v["joint"][0],
                            all_protected_max=v["joint"][1],
                        )


def sites(doc):
    for w in doc["windows"]:
        for r in w["edits"]:
            base = dict(window=w["name"], edit=r["edit"], versions="|".join(r["tags"]))
            for i, p in enumerate(r["sites"]):
                counts = [""] * 4
                if r.get("blocks"):
                    j = w["sites"].index(p)
                    counts = [f["missing"][j] for f in w["blocks"]] + [
                        f["missing"][i] for f in r["blocks"]
                    ]
                yield dict(
                    **base,
                    position=p,
                    reason="shared",
                    present="p" + "1" * len(r["tags"]),
                    wt1_missing=counts[0],
                    wt2_missing=counts[1],
                    alt1_missing=counts[2],
                    alt2_missing=counts[3],
                )
            for p, reason, mask in r["excluded"]:
                yield dict(**base, position=p, reason=reason, present="p" + mask)


def evidence(key, a, b, direction, points):
    (lo, hi), need, estimate = compact_evidence.assess(a, b, direction, points)
    return {
        key + "_sites_low": int(lo * sum(a)),
        key + "_sites_high": int(hi * sum(a)),
        key + "_need": need,
        key + "_product_pp": "" if estimate is None else f"{float(estimate) * 100:.8f}",
    }


REFERENCE = "original_total original_both original_agree original_span prefix_size prefix_agree".split()


def ledgers(doc):
    for w in doc["windows"]:
        for r in w["edits"]:
            for a, b, d, *more in r["links"]:
                stages, _ = compact.read(w, r, (a, b))
                row = dict(
                    window=w["name"],
                    edit=r["edit"],
                    left=a,
                    right=b,
                    direction=d,
                    status=compact.status(w, (a, b)),
                    shown=int([a, b] in w["selected"]),
                    **compact.reference(w, (a, b)),
                    check_size=doc["size"],
                )
                row["need"] = compact_evidence.sufficient(
                    [compact_evidence.ranges(x, y) for x, y in stages], d, doc["points"]
                )
                for k, (x, y) in zip(("first", "second"), stages, strict=True):
                    row.update(evidence(k, x, y, d, doc["points"]))
                    for label, h in (("wt", x), ("alt", y)):
                        for key, n in zip(letters.KEYS, h, strict=True):
                            row[k + "_" + label + "_" + key] = n
                if more:
                    z = more[0]
                    row.update(evidence("extra", z[:4], z[4:8], d, doc["points"]))
                    row.update(
                        extra=sum(z[:4]),
                        extra_wt="|".join(map(str, z[:4])),
                        extra_alt="|".join(map(str, z[4:8])),
                        extra_half1=z[8],
                        extra_half2=z[9],
                    )
                yield row


def graph(doc):
    """Only the selected readout pairs. A missing edge does not establish no change."""
    tree = ET.Element("graphml", xmlns="http://graphml.graphdrawing.org/xmlns")
    for name, kind in [
        ("label", "string"),
        ("window", "string"),
        ("kind", "string"),
        ("status", "string"),
        ("direction", "int"),
        ("threshold_points", "int"),
        ("check_size", "int"),
        ("first_low", "int"),
        ("first_high", "int"),
        ("second_low", "int"),
        ("second_high", "int"),
        *((k, "long") for k in REFERENCE),
    ]:
        ET.SubElement(
            tree, "key", id=name, **{"for": "all", "attr.name": name, "attr.type": kind}
        )
    g = ET.SubElement(tree, "graph", edgedefault="undirected")

    def mark(z, **kw):
        for key, v in kw.items():
            ET.SubElement(z, "data", key=key).text = str(v)

    for k, w in enumerate(doc["windows"]):
        lookup = {}
        for j, p in enumerate(w["selected"]):
            identity = f"p{k}_{j}"
            lookup[tuple(p)] = identity
            node = ET.SubElement(g, "node", id=identity)
            mark(
                node,
                label=f"{p[0]} / {p[1]}",
                window=w["name"],
                kind="readout",
                status=compact.status(w, p),
                **compact.reference(w, p),
            )
        for j, r in enumerate(w["edits"]):
            identity = f"e{k}_{j}"
            node = ET.SubElement(g, "node", id=identity)
            mark(
                node,
                label=r["edit"],
                window=w["name"],
                kind="single_edit",
                status=r["status"],
            )
            for a, b, d, *_ in r["links"]:
                if (a, b) not in lookup:
                    continue
                edge = ET.SubElement(g, "edge", source=identity, target=lookup[a, b])
                changes = compact.signed_bounds(compact.read(w, r, (a, b))[0])
                n = doc["size"]
                mark(
                    edge,
                    kind="predicted_agreement",
                    direction=d,
                    check_size=n,
                    threshold_points=doc["points"],
                    first_low=int(n * changes[0][0]),
                    first_high=int(n * changes[0][1]),
                    second_low=int(n * changes[1][0]),
                    second_high=int(n * changes[1][1]),
                )
    ET.indent(tree)
    return ET.tostring(tree, encoding="unicode", xml_declaration=True) + "\n"


def save(path, doc):
    with store.transaction(path) as stage:
        raw = store.encode(doc)
        with store.text_output(stage / "compact.json.gz") as f:
            f.write(raw + "\n")
        with store.text_output(stage / "network.html") as f:
            f.write(web.render(raw, "compact"))
        store.save_rows(
            stage / "windows.csv", [compact.totals(w) for w in doc["windows"]]
        )
        store.save_rows(stage / "edits.csv", list(edits(doc)))
        fields = "window edit versions position reason present wt1_missing wt2_missing alt1_missing alt2_missing".split()
        with store.csv_table(stage / "sites.csv.gz", fields) as f:
            f.writerows(sites(doc))
        fields = (
            "window edit left right direction status shown check_size".split()
            + REFERENCE
        )
        fields += [
            a + "_" + b + "_" + key
            for a in ("first", "second")
            for b in ("wt", "alt")
            for key in letters.KEYS
        ]
        fields += "extra extra_wt extra_alt extra_half1 extra_half2".split()
        fields += ["need"] + [
            k + "_" + field
            for k in ("first", "second", "extra")
            for field in ("sites_low", "sites_high", "need", "product_pp")
        ]
        with store.csv_table(stage / "links.csv.gz", fields) as f:
            f.writerows(ledgers(doc))
        fields = "window edit method rank left right source size low1 high1 low2 high2 outcome".split()
        with store.csv_table(stage / "comparison.csv.gz", fields) as f:
            for w in doc["windows"]:
                for r in w["edits"]:
                    f.writerows(compact.comparison(w, r, doc["points"]))
        fields = (
            "window edit method left middle right direction hits weakest scale measured complete "
            "matches_left matches_right may_be_empty share_low share_high repeat stage version n equal "
            "left_only right_only neither lead lead_min lead_max independent_lead left_share "
            "site_share_min site_share_max site_empty independent_share all_protected_min all_protected_max"
        ).split()
        with store.csv_table(stage / "trios.csv.gz", fields) as f:
            f.writerows(trios(doc))
        with store.text_output(stage / "network.graphml") as f:
            f.write(graph(doc))
    store.verify(path)
