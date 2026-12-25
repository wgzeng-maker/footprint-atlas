# Credits and reuse

[Footprint Atlas](README.md) is an independent research prototype maintained by [@wgzeng-maker](https://github.com/wgzeng-maker). The project used OpenAI Codex for assistance with research, software development, testing and documentation. The upstream authors have no implied affiliation with this project.

## Software

* Schwämmle, Diamant and colleagues, [SMFnet reveals principles of combinatorial transcription factor assembly](https://doi.org/10.64898/2026.10.30.762954), bioRxiv preprint. The [companion analysis code](https://github.com/kundajelab/SMFNet_paper_analysis_code/tree/52c61298b2fcee5e00228955ef9f3fa026b9f2b5) supplies the classification functions. [call_states.py](support/vendor/call_states.py) retains their function bodies for serial execution. Its header describes the omissions and adapter. Copyright 2026 Till Schwämmle. [MIT license](support/vendor/LICENSE).
* The [SMFNet model and software](https://github.com/kundajelab/SMFNet/tree/c53dcf2ddd42cc224476fe781f8d957d0a24ffc1) produced the predictions used in the edit analysis. Copyright 2026 Kundaje Lab. [MIT license](support/vendor/LICENSE-SMFNet). This repository distributes compact predicted calls from the earlier screen. The model weights are available through the [original provider](https://huggingface.co/kundajelab/smfnet-ont-mesc/tree/939917ca46b4cc75b8bd1ce4b13771156fca1219).
* The upstream licenses apply to their respective components. No separate reuse license has been selected for the original Footprint Atlas code or text.

## Data

Kundaje Lab provides the [mouse embryonic stem cell demonstration data](https://huggingface.co/datasets/kundajelab/smfnet-data-ont-mesc/tree/a96ada63892c4834156d5942abca198527293516/demo) under [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/). The derived grids were cropped, deduplicated, filtered and encoded for this project. The original read identifiers were removed. See [data sources and transformations](reliability/DATA.md) for revisions, checksums, exclusions and how the saved predictions were selected.

The [measurement audit](visibility/DATA.md) also uses cropped sequence contexts from that demonstration dataset. It compares them with a separate analysis of natural genetic differences using Baderna and colleagues' [hybrid mouse cell study](https://doi.org/10.1038/s41588-026-02703-x), [BioStudies E-MTAB-14460](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-14460) and [ENA ERP164177](https://www.ebi.ac.uk/ena/browser/view/ERP164177). Derived tables contain selected fragment calls and short sequence contexts. The analysis uses the mouse mm10 reference and Sanger strain variants distributed by [UCSC](https://hgdownload.soe.ucsc.edu/gbdb/mm10/mouseStrains/). The [source manifest](visibility/DATA.md#hybrid-mouse-data) explains selection and transformations. The hybrid mouse measurements were generated independently of the simulated edits.

Please credit the original researchers when using their software, data or model, and reference the specific Footprint Atlas revision when reporting results from this implementation.
