"""Read the main pairing evidence offline, without the fitting dependencies."""

from .network import edges, read


def one(file, **where):
    (row,) = [r for r in read(file) if all(r[k] == v for k, v in where.items())]
    return row


def overview():
    mean = one("tree_checks", base="controls")
    repeat = one("repeat", depth="64")
    tested = one(
        "selection",
        plan="rotated",
        scope="top",
        base="chosen_full",
        alternative="single_full",
    )
    strain = one("reverse", condition="site", library="pooled")
    print("CAN THE SAME TWO PERCENTAGES HIDE DIFFERENT PATTERNS?")
    print("""
  Together          Split        P = protected   o = accessible
      A   B           A   B
  1   P---P       1   P---o      Two illustrative DNA molecules
  2   o---o       2   o---P      Each site is protected half the time.
""")
    print("ORIGINAL MOUSE DNA   We compared forecasts with measured reads.")
    print(
        f"  Adding the predicted pair reduced mean squared error by {float(mean['relative']):.2%}."
    )
    print(
        f"  It helped in {mean['better']} of 100 regions against the stronger controls."
    )
    print("\nHOW STABLE IS A HIGHLIGHTED PAIR?   64 model draws per batch.")
    print(
        f"  Only {repeat['repeats']} of {int(repeat['follow']):,} later chances put the exact pair back in the top five."
    )
    print("  Across rotations, using separate draws to score each chosen pair")
    print(
        f"  reduced mean error from {float(tested['before']):.4f} to {float(tested['after']):.4f}. Lower is better."
    )
    print("\nTWO NATURAL DNA VERSIONS   Different mouse experiment, four sites.")
    print("  With the recorded site totals fixed, even the best 5%-level test")
    print(
        f"  would detect this specific prediction only about {int(strain['power_low']) / int(strain['units']):.1%} of the time."
    )
    print("  Neither explanation was ruled out. The simulated edits remain untested.")
    print("\nInspect a concrete example with   python3 -S review.py links W00")


def percent(x):
    return f"{float(x):.1%}" if x != "" else "--"


def region(window, positions=None):
    rows = edges(window)
    print(
        f"{window}   ORIGINAL DNA    {next(iter(rows.values()))[0]['total']} measured molecules"
    )
    print("When two reads differ at both positions, do the protected marks")
    print("fall on one read? Base and Full forecast how often that happens.")
    print("Full adds the direct pair estimate from SMFNet.\n")
    if positions:
        pair = tuple(sorted(positions))
        if pair not in rows:
            raise ValueError(
                "The requested pair is outside the two shortlists. Omit --pair to see the list."
            )
        rows = {pair: rows[pair]}
    print("Ranks   Positions    Called    Base     Full     Seen     With gaps")
    print(" A B")
    for (left, right), (r, v) in rows.items():
        measured = percent(r["measured"]) if r["support"] == "1" else "--"
        bounds = (
            f"{percent(r['minimum'])} to {percent(r['maximum'])}"
            if r["guaranteed"] == "1"
            else "unresolved"
        )
        print(
            f" {v.get('blind', '-')} {v.get('coverage', '-')}   {left:4}--{right:<4}  {r['called']:>5}   {percent(r['base']):>6}   {percent(r['full']):>6}   {measured:>6}     {bounds}"
        )
    print("\nA ranks forecast differences. B also weights coverage.")
    print("Called counts molecules with both readings. Seen uses those calls.")
    print("Missing calls can allow a range or remove all informative comparisons.")
    if positions:
        from footprint_atlas.cooccurrence import limits, COMPLETE, PARTIAL, display

        keys = COMPLETE + PARTIAL
        counts = [int(r[k]) for k in keys]
        print("\n0 accessible, 1 protected, x missing")
        print(" ".join(f"{k:>5}" for k in keys))
        print(" ".join(f"{n:>5}" for n in counts))
        print(display(limits(counts)))
        print("These comparisons reuse reads. The range covers missing calls only.")
        if r["support"] == "1":
            words = {
                "full": "Full",
                "base": "Base",
                "unresolved": "undecided",
                "": "undecided",
            }
            print(f"  Closer across all completions    {words[r['robust']]}")
            print(f"  Sampling test on called rows     {words[r['sampling']]}")
            print("These checks ask different questions. See pairing/METHODS.md.")
        else:
            print("Withheld from scoring. Need 20 joint calls and an informative pair.")
    else:
        print("Offsets count from zero in the model input. No contact is implied.")
