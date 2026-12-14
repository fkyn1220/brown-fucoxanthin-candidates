# Brown algal fucoxanthin candidate prioritization — reproducibility package

Comparative genomic prioritization of candidate proteins associated with an unresolved oxidative step in brown algal fucoxanthin biosynthesis
Yuki Fukaya, Independent Researcher, Higashiomi, Japan (ORCID: 0009-0001-0285-6756)

Fucoxanthin is a carotenoid of brown algae, yet one oxidative step in its biosynthesis remains unresolved. Identification of the xanthophyll acetyltransferase XACT strongly supports a main pathway in which neoxanthin is converted to fucoxanthinol before acetylation to fucoxanthin, but the protein associated with the proposed neoxanthin-to-fucoxanthinol conversion has not been identified. This study aimed not to identify an enzyme, but to prioritize candidate proteins for experimental testing. Uniformly predicted proteomes from 17 stramenopile genomes (218,737 proteins) were clustered into 27,514 orthogroups and screened by phylogenetic profiling, oxidoreductase-domain and motif assessment, locus re-prediction, phylogenetic analysis, structural evaluation, and distribution testing across 30 genomes. Of 2,948 orthogroups meeting a brown-algal distribution criterion, only 16 (0.54% of the defined background set) carried an oxidoreductase domain; filters left one orthogroup, OG0010211, with the cleanest absence pattern. OG0010211, encoding a flavin monooxygenase-like protein (lower-bound models of 364-408 amino acids retaining a GxGxxG motif), was detected in all six brown algae examined and in their sister lineage Schizocladia, and is ranked first. OG0012461 is ranked second and OG0012280 third. No candidate is claimed to catalyze the reaction: substrate acceptance remains unproven for all three, and quantified detection limits bound every negative result.

Ranking: OG0010211 (first) > OG0012461 (second) > OG0012280 (third);
OG0010111 and OG0012791 were evaluated and excluded. No candidate is claimed to
catalyze the reaction. Absence is reported only as no detectable homolog under
stated criteria, bounded by quantified detection limits (70% at approximately
40% identity, 47% at 35%, 3% at 30%).

## Contents
- `data/` — orthogroup count/presence matrices (27,514 orthogroups x 17 species)
- `sequences/` — final candidate sequences, locus coordinates, tree inputs
- `scripts/` — analysis scripts by stage, plus `make_figures_submission.py`
- `stage3/` — reconstructed stage-3 commands and HMM profiles
- `accessions_30species.csv` — assembly accessions for the 30 genomes
- `environment.yml`, `versions.md` — software environment and versions
- `changelog_major_corrections.md` — correction history (including the withdrawn
  truncated OG0010211 model)
- `LICENSES.md` — layered licensing (scripts MIT; results CC BY 4.0; public-data
  sequences under their original terms)

Large raw data (genome assemblies, reads) are not included; all assemblies are
public and identified by accession in `accessions_30species.csv`.

## Citation
Please cite the Zenodo dataset record (https://doi.org/10.5281/zenodo.25155856) and
the Zenodo preprint record (https://doi.org/10.5281/zenodo.25156000), and, once
published, the journal article. See `CITATION.cff`.

## License
See `LICENSE` (MIT, for original scripts) and `LICENSES.md` for the layered terms.

## Change history

- 2026-12-14: Corrections following an independent re-verification of
  OG0010211 (including re-acquisition and re-search of all 30 genomes).
  OG0010211 calls in `accessions_30species.csv` now match the manuscript
  and its Table 3 (6 species corrected; present 7 / weak 5 / absent 18).
  Added `verification_notes_2026-12-14.md` (best-hit scoring rule, pocket
  volume definitions and parameters, untraceable OG0012461 218.6 Å³
  source, *Schizocladia* PF01494 coverage 0.63). No manuscript values
  changed.
