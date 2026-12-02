# Layout and annotation uncertainties

Publication figures are simplified, self-drawn schemes (approved flavonoid template style), not official KEGG basemaps. Topology follows standard plant biochemistry. Items below are simplifications or annotation limits, not invented reactions or invented log2FC values.

## Time points
Default subtitle convention for contrast IDs named `LL_*_vs_NL_*`:
- LL_1 vs NL_1 = 30 days
- LL_2 vs NL_2 = 45 days
- LL_3 vs NL_3 = 60 days
The old 15 vs 30 day conflict was not reopened.

## Aggregation (all pathways)
Colour = unweighted mean log2FC of every unique gene mapped to that enzyme's KO set in the contrast's `gene_ko.tsv` / `pathway_genes.tsv` (after include/exclude annotation filters). `ko_log2fc.tsv` representative-gene LFC was not used.
A box is grey dashed if no mapped gene is significant (padj < 0.05 and |log2FC| >= 1), including enzymes with detected but non-DE genes and enzymes absent from the contrast table ("not detected").
If significant isoforms have opposite signs, the box is still coloured with the all-gene mean, marked "*", and listed in `mixed_direction_enzymes.tsv`.

## ko00941 Flavonoid biosynthesis
Layout matches the approved template. UFGT is drawn (template-locked) but is not present in the ko00941 table (glycosyltransferases live in ko00942), so it is grey / not detected.
C4H, HCT, CCoAOMT and CHS-like enzymes are present in the table and recorded in `flavonoid_side_enzymes_not_drawn.tsv`; they are not placed on the locked main chain.

## ko00942 Anthocyanin biosynthesis
Simplified downstream glycosylation: pelargonidin, cyanidin and delphinidin all feed a shared 3GT step, then 3GGT, then a generic UGT to "further glycosylated anthocyanins". Species-specific decorations (acylations, other sugar positions) are not expanded.

## ko00710 Calvin–Benson cycle
Core cycle only (RuBP, 3-PGA, 1,3-BPG, G3P, DHAP, FBP, F6P, E4P, SBP, S7P, R5P, Xu5P, Ru5P). C4/CAM enzymes (PEPC, PPDK, NADP-ME, NADP-MDH, PEPCK) and cytosolic GAPDH are in a sidebar, not the core ring.
ALDO is drawn twice (DHAP+G3P → FBP, and E4P → SBP) and TKL twice (F6P–E4P and S7P–R5P/Xu5P), as in the standard cycle; both boxes share the same KO-aggregated colour.
The monomeric SBPase vs aldolase distinction is kept (SBPase on SBP → S7P).
RPI genes were filtered to drop RPS3a contamination of K01807; plastid GAPDH (GAPA, K05298) is used in the core, cytosolic GapC is sidebar-only.

## ko00906 Carotenoid biosynthesis
LCYE is drawn on lycopene → δ-carotene (not β-carotene → α-carotene). The α-branch is δ-carotene --LCYB--> α-carotene --LUT1--> lutein.
LCYB (K06443 only; CCS K14593/K14594 not labelled as LCYB) was not detected in the eggNOG5 LL_2 ko00906 table, so both LCYB boxes are grey.
NSY (neoxanthin synthase) has no confident enzyme assignment in the tables; the step is labelled "NSY not assigned" without a colour box.
The xanthophyll cycle is drawn as zeaxanthin ⇄ violaxanthin (ZEP / VDE); antheraxanthin is omitted.
ABA-aldehyde is used as the AAO3 intermediate name (also called ABA xanthoxin / abscisic aldehyde).
Generic UGT annotations were kept off this chain.

## ko00860 Porphyrin and chlorophyll metabolism
GSA is on the main chain (Glu-tRNA → Glu-1-semialdehyde --GSA--> ALA).
Mg-protoporphyrin IX monomethyl ester is omitted; CHLM is placed beside the Mg-PPIX → divinyl protochlorophyllide interval together with CRD1.
CHLH, CHLI and CHLD are grouped as the Mg-chelatase complex on the PPIX → Mg-PPIX step.
Chlorophyll catabolism (CLH, NYC1, SGR, PAO, RCCR) is a side panel, not a continuous chemical path with every intermediate named.
The heme branch stops at biliverdin (HO).

## ko00195 Photosynthesis
Linear electron transport is drawn as PSII → Cyt b6f → PSI → Fd → FNR, with ATP synthase as a separate complex. Plastocyanin (PC) is shown under Cyt b6f rather than on the b6f–PSI arrow because the inter-complex gap is too narrow for a box; PC is still the soluble carrier between them.
PetB, PetD, PsaA and PsaC were not detected in the eggNOG5 LL_2 table (grey / not detected). Most other subunits were detected but not DE.

## ko00196 Antenna proteins
Genes whose symbol clearly names a different drawn LHC subunit were excluded from that KO's mean (e.g. LHCA4-named genes were removed from the K08908 / LHCA2 box).
Some genes lack a subunit-specific symbol and remain assigned to the official KO; a few of these are annotated to more than one LHC KO (notably unnamed genes shared by LHCA4 and LHCA5). Their log2FC therefore contribute to both boxes. This is an annotation overlap, not a guessed assignment.
Lhca6 has no separate official KO in this map and is kept as a useful label under LHCA2 (K08908).

## ko03010 Ribosome
This is a subunit schematic, not a metabolic pathway. Proteins were classified from SYMBOL + GENENAME:
- PRPS/PRPL or chloroplast/plastid/30S/50S → chloroplast
- MRPL/MRPS, mtRPL/mtRPS or mitochondrial → mitochondrial
- 40S/60S, eukaryotic, or RPS/RPL → cytosolic
- remaining bacterial-type S/L, uS/uL, bL names → "Organelle 70S (plastid or mitochondrial)" when no organelle tag is present
Mitochondrial proteins are drawn in the Organelle 70S panels together with untagged 70S proteins.
Free ubiquitin (no "ribosomal" fusion wording) was excluded; UBI3 / ubiquitin-40S fusions are kept in cytosolic 40S.
Many genes are annotated only as "ribosomal protein" or "60S ribosomal protein" with no subunit number; those boxes are labelled with the KEGG KO id (e.g. K02866). KO ids were not guessed into RPL/RPS names.
The same short label (e.g. L5, S6, L21) can appear in more than one compartment when different genes carry the same brief name.
eggNOG7 has fewer assigned ribosome boxes than eggNOG5 (annotation depth), in a separate directory.

## ko04075 Plant hormone signal transduction
Each hormone is a single KEGG-style cascade row (receptor → repressors/TFs → early response genes). Cross-talk, phosphorylation, and protein turnover are not drawn. Multi-gene families (AUX/IAA, SAUR, GH3, SnRK2, etc.) are coloured with the all-gene mean; several are mixed-sign and marked "*".

## What this module does not do
This module does not rerun DE, enrichment, WGCNA, GSEA or Pathview. It never writes into `results/pathways/` or other upstream result directories. Use `--pathway-pub-only` after Pathview tables already exist.
