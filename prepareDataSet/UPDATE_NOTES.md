# CodPod guided input update — manual backlog

- Update full manual at end of interface iteration: source profiles, input file examples, local path vs uploaded inspection file, A1/A2/B, EX scope, preflight-only, output legend, advanced options and export presets.
- A1/A2 require explicit lncRNA labels; B uses PC vs all NC.
- EX is inference only. Exact matching removes identical supplied REF, not all annotated or homologous transcripts. Future GFFCompare adapter for genome-aware EX filtering.
- NCBI: planned accession.version / GFF3 parent mapping and transcript-specific labels; no automatic gene-biotype fallback. Use curated full-transcript PC/NC FASTA in the interim.
- Inspector counts raw records and flags IDs/characters, not biological truth nor sequence deduplication.
- Browser checks are preliminary. Preflight R imports actual files, validates classes, runs deterministic split without writing results in check-only mode.
- Logo references original lncRna repository via HTTPS. Package publication DOI 10.1089/cmb.2023.0091; package DOI 10.18129/B9.bioc.lncRna.
