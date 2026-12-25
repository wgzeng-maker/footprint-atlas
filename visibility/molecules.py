"""A filter-by-filter view of the same measured hybrid fragment for a terminal."""

from records_io import LIBS, VERSIONS, load, restrict, OUTPUT, read_csv, OBSERVED, check


def show(fid, bounds=None):
    dual = load(rule="dual")
    match = [(w, f) for w in dual for f in w.fragments if f.id == fid]
    check(len(match) == 1, "Fragment number is not in the panel")
    w, f = match[0]
    if bounds is None:
        saved = next(
            (r for r in read_csv(OUTPUT / "follow.csv") if int(r["fragment"]) == fid),
            None,
        )
        if saved:
            bounds = (int(saved["left"]), int(saved["right"]))
        else:
            r = next(
                (
                    r
                    for r in read_csv(OUTPUT / "dual_intervals.csv")
                    if int(r["fragment"]) == fid and r["erased"] == "1"
                ),
                None,
            )
            if r:
                bounds = int(r["left"]), int(r["right"])
            else:
                anchors = [
                    s.pos
                    for s, c in zip(w.sites, f.calls)
                    if s.shared and c in OBSERVED
                ]
                check(len(anchors) >= 2, "No measured common span")
                bounds = anchors[0], anchors[-1]
    selected = [
        (s, c) for s, c in zip(w.sites, f.calls) if bounds[0] <= s.pos <= bounds[1]
    ]
    check(
        len(selected) >= 2 and (selected[0][0].pos, selected[-1][0].pos) == bounds,
        "Choose two listed sites in increasing order",
    )
    check(
        all(s.both and c in OBSERVED for s, c in (selected[0], selected[-1])),
        "Endpoints must be measured, shared positions",
    )
    print(
        f"FRAGMENT {fid}   |   {VERSIONS[f.version]} in library {LIBS[f.lib]}   |   locus {w.k}"
    )
    print(
        f"Marker at chr{w.chrom} base {w.tag0} in mm10. Offsets follow the minus strand."
    )
    print("The same fragment is evaluated twice. Only the site filter changes.\n")

    def display(label, items):
        print(f"{label:<16}" + "".join(f"{str(x):>6}" for x in items))

    display("Offset", [s.pos for s, c in selected])
    for v, label in enumerate(VERSIONS):
        display(label + " DNA", [s.triplets[v] for s, c in selected])
    display("Recorded", [c for s, c in selected])
    for label, view in (("GCH shared", restrict([w], "gch")[0]), ("Both shared", w)):
        allowed = {
            s.pos for s in view.sites if (s.shared if label == "GCH shared" else s.both)
        }
        marks = [c if s.pos in allowed else "-" for s, c in selected]
        display(label, marks)
    print("\nP protected    o accessible    ? failed call    . no target    - filtered")
    print("GCH shared keeps identical GCH triplets. Both shared uses CpG or GpC")
    print("targets common to both versions. Neither row claims protein identity.")
    if not f.tight:
        print("This fragment fails the additional strict quality check.")
    print("Offsets are local. Each triplet is centered on the target coordinate.")
