# Data and reproducibility

[What we learned](README.md) · [Analysis](METHODS.md) · [Earlier human benchmark](../fiber/DATA.md)

## Use the released summaries

Run at the repository root with Python 3.12 and NumPy. The first two commands need only the Python standard library. The last command includes the separate [DNase comparison](../orthogonal/README.md).

```sh
python3 -S review.py validation
python3 -S field/recount.py
make field
```

The full offline review starts at per-region scores and compact count tables. It redoes ranking, interval calculations, local tests, the neighboring-site check and DNase pooling. It verifies the arithmetic of the technical and labeling-opportunity summaries. Recomputing the summaries from molecules needs external data. A fresh selection, reading of version labels or redefinition of windows cannot be done from these tables alone.

## Original measured inputs

The [first human study in this repository](../fiber/DATA.md) documented the [GM12878 FIRE alignment and pooled peaks](https://stergachislab.github.io/Fiber-seq-publication-data/papers/FIRE/Vollger_et_al_2025_FIRE.html), [GIAB HG001 v4.2.1 benchmark](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/NA12878_HG001/NISTv4.2.1/GRCh38/) and [hg38](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/). We reused these sources, the [selection code](../fiber/cohort.py) and the [SMFNet authors' decoder](https://github.com/kundajelab/SMFNet/tree/c53dcf2ddd42cc224476fe781f8d957d0a24ffc1/data_preparation/fiberseq). The [published FIRE study](https://pubmed.ncbi.nlm.nih.gov/42880232/) already investigates haplotype-selective chromatin. Our question concerns how well small-sample ranking and molecular summaries retain differences. Finding haplotype differences in this dataset is not a new biological claim.

[Source URLs, hashes, object tags and sizes](../fiber/sources.py) · [Pinned decoder files](../fiber/rebuild.py) · [Fresh selection digest](run.py)

In Fiber-seq a protected call here is an aligned, known A/T target with a recorded modification score below the decoder threshold of 230. The assay probes adenines on either strand. The pipeline leaves sites without a usable call unknown. Neither a decoded protection label nor a low score identifies a protein. The whole-read binary label convention is 0 accessible, 1 protected. We use the supplied haplotype tags for concordance checks. The original base, substitution, molecule identifiers, coordinates, per-molecule rows and DNA sequences stay in an external cache. Region codes and offsets support the calculations. They provide no guarantee of anonymization of a public cell line.

## Rebuild from the public archive

Choose new external cache directories. Use Git, curl, Python 3.12 and HTTPS access to the archives. The measurement-only replay needs no model weights or GPU. A fresh run reads about 1,243 MiB of alignment ranges plus the peak, benchmark, reference and index data. The range extraction took about 17 minutes on this machine. Timing depends on the servers. Existing complete regions can be reused after an interruption. A clean directory avoids trusting a previous local cache.

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r field/requirements.txt
git clone https://github.com/kundajelab/SMFNet.git ../atlas-upstream
git -C ../atlas-upstream checkout --detach c53dcf2ddd42cc224476fe781f8d957d0a24ffc1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 field/collect.py --cache ../atlas-field --smfnet ../atlas-upstream
python3 field/run.py --cache ../atlas-field
python3 field/locations.py --cache ../atlas-field
python3 field/neighbors.py --cache ../atlas-field
python3 field/context.py --cache ../atlas-field
python3 field/opportunity.py --cache ../atlas-field
python3 field/report_check.py --cache ../atlas-field
```

The measurement replay verifies both allocations of reads and checks for repeated molecules across the 280 candidates. For the technical check, the last command converts the held sample of the three example regions into a temporary observed-only fixture in the SMFNet v2 layout. It sends the file through the same public command as user data. It verifies the exact protected and called counts, the named interval and all four cells at the nominated agreement pair, pooled across orientations. The statistical tests keep the orientations separate. Add `--out ../atlas-measured` to retain a **private** report. The fixture is deleted when the check exits. Keep the cache and any reports containing individual-level data out of version control.

## Table guide

| File under [results](results) | Contents |
| --- | --- |
| [regions](results/regions.csv), [reverse](results/reverse.csv), [ledgers](results/ledgers.json) | All 280 region decisions for the original and reversed pilot order, including failures. `spanning` is before haplotype confirmation. `held_pairs` uses the subset of eligible positions complete in every pilot and held molecule. |
| [ranks](results/ranks.csv), [cuts](results/cuts.csv) | One-based ranks and boundary ties. `slot` records membership in the two main lists. |
| [contrasts](results/contrasts.csv), [omit](results/omit.csv), [sensitivity](results/sensitivity.csv) | Selected means, differences and chromosome uncertainty in fractional product units. Multiply by 10,000 for squared percentage points. |
| [nominated](results/nominated.csv), [local](results/local.csv), [global](results/global.csv), [omit_location](results/omit_location.csv) | Pilot choices, observed counts, exact tests, panel totals and deletion checks. `signal / n` is the signed pilot change. Pairs use 00, 01, 10, 11. A site uses 0, 1 and two padding zeros. `best` is the smallest attainable conditional tail. |
| [quality](results/quality.csv), [neighbors](results/neighbors.csv) | Three selected sites under alternate quality rules and average shifts in surrounding positions. |
| [context](results/context.csv), [context_local](results/context_local.csv), [context_total](results/context_total.csv) | Histograms indexed by number of protected neighbors per held molecule and exact results across all regions. `omit=three` drops the motivating examples. |
| [opportunity](results/opportunity.csv) | Aggregate chemical-target classes only. Different depth rules from the split-sample benchmark. |
