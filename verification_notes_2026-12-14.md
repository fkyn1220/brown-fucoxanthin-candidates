# Verification notes (2026-12-14)

Added after an independent re-verification of the first-ranked candidate
OG0010211, including re-acquisition of all 30 genomes from public databases
and re-running the genome-direct searches. The core claims reproduced from
the primary data (brown algae 6/6 plus *Schizocladia*, 364–408 aa lower-bound
models, GxGxxG in 6/6, PF01494, funnel counts, negative controls undetected).
No values in the submitted manuscript changed. The items below clarify
definitions and correct a stale table in this package.

## Correction: accessions_30species.csv OG0010211 calls

The OG0010211 column previously carried calls from an earlier query version
(present 7 / weak 1 / absent 22), inconsistent with the manuscript and its
Table 3 (present 7 / weak 5 / absent 18) for six species. Corrected
2026-12-14:

- absent → weak: *Phaeothamnion confervicola*, *Phaeosaccion multiseriatum*,
  *Prymnesium parvum*, *Rebecca billardiae*, *Pelagomonas calceolata*
  (distant paralogs only; weak scores must not be conflated with candidate
  presence)
- weak → absent (no detectable homolog): *Skeletonema costatum* (fragment
  only; best hit identity 0.377, coverage 0.167, below the weak coverage
  threshold)

Calls for OG0012461 (6/2/22), OG0012280 (6/0/24), and OG0010111 (18/12) were
already consistent and are unchanged.

## Distribution scoring rule (best-hit)

The 30-genome calls score each species by its single best hit, defined as
the hit maximizing coverage × identity among the query sequences used.
Present = identity ≥ 0.30 and coverage ≥ 0.50; weak = coverage ≥ 0.20 and
identity ≥ 0.25 below present thresholds; absent/undetected = below weak
thresholds or no hit. This best-hit rule was not stated explicitly in the
submitted manuscript.

Boundary case: *Rebecca billardiae* is scored weak under the best-hit rule
(identity 0.294, coverage 0.989). Under an any-query reading, a different
query reaches identity 0.3047 (coverage 0.933), which would score present
and change the tally to present 8 / weak 5 / absent 17. The *Rebecca* locus
is far outside the candidate clade in alignment score (111 bits versus
290–801 bits within the clade), consistent with a distant paralog, but the
dependence of the headline tally on the scoring rule is disclosed here.

## Pocket volume definitions and parameters

The pocket figures for OG0010211 (399 Å³) and neoxanthin (approx. 626 Å³)
were re-measured during verification and reproduce numerically
(399.4 / 626.0 Å³). However, the two numbers use different definitions:
the pocket value is probe-accessible void volume (probe radius 1.4 Å,
search radius R = 10 Å around the pocket center), whereas the substrate
value is the van der Waals union volume of neoxanthin. They are therefore
not measured "on the same footing", and neither value is evidence for or
against substrate acceptance, as the manuscript states. Measurement
parameters (probe 1.4 Å, R = 10 Å) were not stated in the submitted
manuscript and are recorded here.

The OG0012461 pocket value of 218.6 Å³ cited in the manuscript could not
be traced to a source file during verification; treat it as an approximate,
unverified figure pending re-measurement.

## Additional notes

- *Schizocladia ischiensis* OG0010211 (489 aa): the PF01494 match is split
  into two domain segments with combined coverage 0.63, unlike the
  near-full-length matches (median coverage 0.90) in the six brown algae.
  This was not stated in the submitted manuscript.
- The two *Ectocarpus* OG0010211 models are identical 408 aa sequences, so
  the six brown-algal members represent five distinct sequences.

## Change history

- 2026-12-14: accessions_30species.csv OG0010211 calls corrected to match
  the manuscript (6 species); this note added; checksums regenerated.
  Manuscript values unchanged.
