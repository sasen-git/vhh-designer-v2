# Nanobody repository access review

Checked 22 November 2026. A central access catalog is included in the atlas’s **Data library** tab and in `databases.csv` / `databases.json`. It covers 28 specialist repositories, published datasets and relevant general archives. This is a broad checked inventory, not a guarantee that every repository worldwide has been located. Catalog and provenance metadata have been acquired; bulk sequence archives have not been downloaded.

## The highest-value additions

**OAS-nano is the first acquisition priority.** Its live catalog has 347 downloadable units representing 73,063,384 provider-deduplicated sequence records across 17 studies. Twelve studies are absent from our current seven-source analysis. It includes native nucleotide sequences, germline calls and subject/primer context. Species coverage in the germline references is still incomplete, so a reported gene call is not automatically definitive. [OAS-nano](https://oas-nano.opig.stats.ox.ac.uk/), [documentation](https://oas-nano.opig.stats.ox.ac.uk/documentation/).

**Your Drive folder is INDI2.** The provider’s official download link resolves to the same folder. We accessed the folder, read its CC BY-NC 4.0 license, downloaded its small study-metadata table, and listed its annotated-read partitions. Ten BioProjects have sequence folders; four overlap our current data and six are additional. All six additional projects also appear in OAS-nano. The study-metadata table has eleven rows; PRJNA516512 has no corresponding annotated-read folder in this release, so it is not counted as downloadable sequence data. [INDI2](https://naturalantibody.com/indi2/), [supplied Drive folder](https://drive.google.com/drive/u/0/folders/1fb2PSrkexx4aIThAxL-RiYDt0kwbpqyK).

| OAS-nano source absent from current analysis | Archive accession | Also in supplied INDI2 read folders? |
|---|---|---|
| Chen_2021 | PRJNA756264 | Yes |
| Dietrich_2022 | PRJEB85614 | No |
| Dizicheh_2023 | PRJNA984324 | No |
| Hanke_2022 | PRJNA814713 | Yes |
| Khilji_2022 | PRJNA830746 | Yes |
| Kropivsek_2026 | Zenodo 10.5281/zenodo.18679417 | No |
| Lyons_2026 | PRJEB88774 | No |
| Ma_2023 | PRJNA1066481 | Yes |
| Matsuda_2024 | PRJDB11899 | Yes |
| Rafique_2023 | PRJDB13473 | Yes |
| Wang_2024 | PRJNA1148326 | No |
| Zhang_2025 | PRJNA1291406 | No |

These are accession-level comparisons from the live OAS-nano catalog and ENA queries, not an independence claim. Related publications can reuse animals and clones. Hanke_2020, Li_2016, McCoy_2014, Rafique_2019 and Tu_2020 overlap our current studies. Every OAS-nano unit, metadata label and download URL is preserved in `oas_nano_download_manifest.csv`; 282 units belong to the twelve additional studies. No script supplied by a website was executed.

## Complementary data—not just more sequence counts

| Need | Resources | Main limitation |
|---|---|---|
| Curated published/patented VHHs | [PLAbDab-nano](https://opig.stats.ox.ac.uk/webapps/plabdab-nano/), [NanoSaurus](https://nanosaurus.org/), [NanoLAS 2.0](https://www.nanolas2.online/download) | Filter VHH versus VNAR/conventional VH; resolve source and sequence duplicates. NanoLAS now exposes public downloads despite older reports of download limitations. |
| Experimental structures | [SAbDab2](https://sabdab.opig.stats.ox.ac.uk/), [AVIDbase](https://zenodo.org/records/21675248), [RCSB PDB](https://www.rcsb.org/) | Mostly the same underlying PDB structures with different curation. Respect structure date, predictor training overlap and experimental resolution. |
| Measured thermal stability | [NbThermo](https://valdes-tresanco-ms.github.io/NbThermo/), [NanoMelt](https://pmc.ncbi.nlm.nih.gov/articles/PMC11730357/) | NanoMelt incorporates NbThermo; preserve assay conditions, mutation-family and study splits. Native access to the NanoMelt GitLab returned 403 here; the primary paper has supplement links. |
| Broader developability measurements | [TNP](https://tnp.opig.stats.ox.ac.uk/) | The 108-member panel includes 72 proprietary candidates. Do not assume all measured rows have public sequences; assays used IgG-format constructs. |
| Characterized binders / therapeutic context | [Thera-SAbDab](https://opig.stats.ox.ac.uk/webapps/sabdab-sabpred/therasabdab/search/), [CoV-AbDab](https://opig.stats.ox.ac.uk/webapps/covabdab/), [ABCD](https://web.expasy.org/abcd/), [ASD](https://naturalantibody.com/asd/) | Binding and clinical selection are different outcomes from folding or expression. Full resources include conventional antibodies. |
| Better germline ancestry | [IMGT](https://www.imgt.org/vquest/refseqh.html), [ENA](https://www.ebi.ac.uk/ena/browser/home), [SRA](https://www.ncbi.nlm.nih.gov/sra) | Native nucleotide provenance and donor/sample metadata are needed. Reverse-translated protein sequences do not recover native DNA. |

The catalog also retains sdAb-DB and iCAN as historical resources whose current services could not be reached, the MO-IISA and ANDD curated compilations, general GenBank/UniProt/BioStudies/Zenodo routes, and MaveDB as a mutation-data discovery route. No specific VHH score set was verified in MaveDB; it is not counted as acquired VHH data.

## Free access and restrictions

- **Openly licensed data checked:** OAS-nano, SAbDab2 and AVIDbase report CC BY 4.0; RCSB/PDB archive and API data use CC0; CoV-AbDab reports CC BY 4.0. Current IMGT terms now distinguish its CC BY 4.0 data from separately governed tools/services. [IMGT terms](https://www.imgt.org/about/termsofuse.php), [RCSB policy](https://www.rcsb.org/pages/usage-policy).
- **INDI2, ASD and NAStructuralDB:** free for qualifying noncommercial use; commercial access requires an agreement with NaturalAntibody. No commercial price was published on the checked pages. These are not unrestricted commercial-use downloads. [Provider terms](https://naturalantibody.com/indi2/).
- **SNAC-DB:** custom academic/nonprofit noncommercial terms. The bundled license explicitly reserves other rights, including text/data mining and AI training, and directs commercial inquiries to Sanofi. The ~11.1 GB archive was not downloaded or used. [License](https://github.com/Sanofi-Public/SNAC-DB/blob/main/LICENSE.txt), [release](https://zenodo.org/records/18378437).
- **abYsis:** a licensed analysis platform, not a verified source of unique VHH repertoire data. An installation license key is required; current price was not verified. It is listed separately from free data. [Provider](https://info.abysis.org/).
- **Public but unclear reuse terms:** several smaller resources expose free access without a clearly verified dataset license. The catalog marks those explicitly; an open-access article license does not automatically license a separate database or proprietary sequences.

## Acquisition and validation order

1. Preserve the new OAS-nano studies as a future validation pool. Decide primary hypotheses and analysis definitions before reading their association outcomes.
2. Ingest one small, well-annotated nucleotide-containing study to validate numbering, insertion handling, alternative V calls, primer coverage, subject identifiers and source checksums. Keep study/subject/selection-round partitions throughout.
3. Resolve source accession and exact full-domain hashes across OAS-nano and INDI2 before counting anything twice. Audit near-clone sharing and synthetic-library status separately.
4. Add PLAbDab-nano and direct deposited sequences as a curated external collection, keeping patents and engineered variants labelled.
5. Extend structural validation from SAbDab2/AVIDbase with date and homology controls, and evaluate whether candidate associations predict measured stability using deduplicated NbThermo/NanoMelt/TNP subsets.

This order improves independent evidence and outcome relevance. Downloading every aggregate first would mostly increase redundancy and obscure the denominator.
