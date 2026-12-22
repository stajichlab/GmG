# Licence of the data

The GmG index releases (`bfd-*.gmgi`, `*.gsk` sketches and the threshold and label tables in `data/`, `index/` and `examples/`) are dedicated to the public domain under the
[CC0 1.0 Universal](https://creativecommons.org/publicdomain/zero/1.0/legalcode) waiver, to the extent that the dedicator can do so. You may copy, change and use them for any purpose without asking.

This does not cover:

- the software, which is MIT (see [LICENSE](LICENSE));
- the sequences and metadata of the genomes in the index, which keep the terms of their sources (NCBI and the submitters). NCBI's policies apply to its records; see the index manifest for the accession list and source of each genome;
- third-party tables included in the repository, which keep their own licences:
  - `crates/gmg-core/data/species_complexes.tsv` (the species complexes of the species vote; compiled into every build) is taken from the FusariumID database, <https://www.fusarium.org/page/Homepage>. Its licence and redistribution terms have not been checked. Use it under the terms of that site, and treat the table as derived from it, not as CC0.

Citation: see [CITATION.cff](CITATION.cff) for the software. For an index, cite the release tag it came from (for example `index-2026.10.5`).
