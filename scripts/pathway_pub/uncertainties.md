# Layout and annotation uncertainties

These simplified schematics illustrate selected steps of plant biochemistry. Colour indicates a summary of gene expression, which cannot establish enzyme activity or metabolic flux.

## Contrast and aggregation
The comparison comes from the project. A number in a contrast ID does not establish the elapsed time or its units.
Colour shows the unweighted mean log2FC of every unique gene mapped to the enzyme's KO set after annotation filters. The representative gene in `ko_log2fc.tsv` does not enter this calculation separately.
A box is grey dashed when the input tables contain no significant gene for that enzyme. A pathway absent from the tables may have been excluded during pathway selection.
If significant genes have opposite signs, the box retains the all-gene mean and carries an asterisk. See `mixed_direction_enzymes.tsv` for details.

## ko00941 Flavonoid biosynthesis
UFGT is drawn for context. Its annotation may appear only under ko00942.
See `flavonoid_side_enzymes_not_drawn.tsv` for annotations of C4H, HCT, CCoAOMT and CHS-like enzymes outside the main chain.

## ko00942 Anthocyanin biosynthesis
Simplified downstream glycosylation: pelargonidin, cyanidin and delphinidin all feed a shared 3GT step, then 3GGT, then a generic UGT to "further glycosylated anthocyanins". Species-specific decorations (acylations, other sugar positions) are not expanded.

## ko00710 Calvin–Benson cycle
Core cycle only (RuBP, 3-PGA, 1,3-BPG, G3P, DHAP, FBP, F6P, E4P, SBP, S7P, R5P, Xu5P, Ru5P). C4/CAM enzymes (PEPC, PPDK, NADP-ME, NADP-MDH, PEPCK) and cytosolic GAPDH are in a sidebar, not the core ring.
ALDO is drawn twice (DHAP+G3P → FBP, and E4P → SBP) and TKL twice (F6P–E4P and S7P–R5P/Xu5P), as in the standard cycle; both boxes share the same KO-aggregated colour.
The monomeric SBPase vs aldolase distinction is kept (SBPase on SBP → S7P).
RPI genes were filtered to drop RPS3a contamination of K01807; plastid GAPDH (GAPA, K05298) is used in the core, cytosolic GapC is sidebar-only.

## ko00906 Carotenoid biosynthesis
LCYE is drawn on lycopene → δ-carotene (not β-carotene → α-carotene). The α-branch is δ-carotene --LCYB--> α-carotene --LUT1--> lutein.
Both LCYB boxes use K06443. The calculation excludes CCS K14593/K14594.
The schematic leaves NSY (neoxanthin synthase) unassigned.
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

## ko04075 Plant hormone signal transduction
Each hormone is a single KEGG-style cascade row (receptor → repressors/TFs → early response genes). Cross-talk, phosphorylation, and protein turnover are not drawn. Multi-gene families (AUX/IAA, SAUR, GH3, SnRK2, etc.) are coloured with the all-gene mean; several are mixed-sign and marked "*".

## What this module does not do
This module does not rerun DE, enrichment, WGCNA, GSEA or Pathview. It never writes into `results/pathways/` or other upstream result directories. Use `--pathway-pub-only` after Pathview tables already exist.
