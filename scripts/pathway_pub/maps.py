"""Curated enzyme-to-KO maps for the nine publication pathway figures.

Only plant-relevant, well-supported assignments are placed in the main
diagrams. Ambiguous or clearly mis-annotated KOs are excluded or moved
to a documented sidebar; they are never given invented names.
"""

# Each enzyme: kos, optional include/exclude token lists applied to
# SYMBOL + GENENAME (case-insensitive substring).

# ---------------------------------------------------------------------------
# ko00941 Flavonoid biosynthesis — layout locked to the approved template.
# ---------------------------------------------------------------------------
FLAVONOID = {
    "CHS":  {"kos": ["K00660"]},  # naringenin-chalcone synthase
    "CHI":  {"kos": ["K01859"], "include": ["isomerase", "chalcone"]},
    "F3H":  {"kos": ["K00475"]},
    "F3′H": {"kos": ["K05280"]},
    "FLS":  {"kos": ["K05278"]},
    "DFR":  {"kos": ["K13082"]},
    "ANS":  {"kos": ["K05277"]},
    # UFGT / 3GT lives primarily in ko00942; included so the approved
    # template can show it as not detected in the ko00941 table.
    "UFGT": {"kos": ["K12930", "K12931"]},
}

# Additional ko00941 enzymes documented but not drawn in the main template.
FLAVONOID_SIDE = {
    "C4H":     {"kos": ["K00487"]},
    "HCT":     {"kos": ["K13065"]},
    "CCoAOMT": {"kos": ["K00588"]},
    "CHS-like": {"kos": ["K12644", "K13232"]},
    "ANR/LAR": {"kos": ["K13081", "K08695"]},
}

# ---------------------------------------------------------------------------
# ko00942 Anthocyanin biosynthesis
# ---------------------------------------------------------------------------
ANTHOCYANIN = {
    # Canonical first glycosylation step.
    "3GT": {"kos": ["K12930"]},
    # Further decoration: only KOs with relatively specific KEGG names.
    # K12938 = anthocyanidin 3-O-glucoside 2'''-O-beta-glucosyltransferase
    # (UGT79; often called 3GGT). Label kept as 3GGT.
    "3GGT": {"kos": ["K12938"]},
    "UGT": {"kos": ["K17193"]},  # additional GT detected only in this pathway; name kept generic
}

# ---------------------------------------------------------------------------
# ko00710 Calvin–Benson cycle (core) + C4/CAM sidebar
# ---------------------------------------------------------------------------
CALVIN = {
    "Rubisco": {"kos": ["K01601", "K01602"],
                "include": ["rubisco", "ribulose bisphosphate carboxylase", "rbcs", "rbcl"]},
    "PGK":     {"kos": ["K00927"], "include": ["phosphoglycerate kinase", "pgk"]},
    "GAPDH":   {"kos": ["K05298"], "include": ["glyceraldehyde", "gapa", "gapb"]},
    "TPI":     {"kos": ["K01803"], "include": ["triosephosphate isomerase", "triose-phosphate"]},
    "ALDO":    {"kos": ["K01623", "K01624", "K11645"],
                "include": ["aldolase", "fructose-bisphosphate"]},
    "FBPase":  {"kos": ["K03841", "K11532"],
                "include": ["fbptase", "fructose-1-6-bisphosphatase", "fructose-1,6", "fbpase", "fbPase"]},
    "TKL":     {"kos": ["K00615"], "include": ["transketolase"]},
    "SBPase":  {"kos": ["K01100"], "include": ["sedoheptulose"]},
    "RPE":     {"kos": ["K01783"], "include": ["epimerase", "rpe"]},
    "RPI":     {"kos": ["K01807", "K01808"],
                "include": ["ribose-5-phosphate isomerase", "ribose 5-phosphate isomerase"]},
    "PRK":     {"kos": ["K00855"], "include": ["phosphoribulokinase", "prk"]},
}

CALVIN_SIDE = {
    "PEPC":     {"kos": ["K01595"], "include": ["phosphoenolpyruvate carboxylase", "pepc", "ppc"]},
    "PPDK":     {"kos": ["K01006"], "include": ["pyruvate phosphate dikinase", "ppdk"]},
    "NADP-ME":  {"kos": ["K00029", "K00028"], "include": ["malic"]},
    "NADP-MDH": {"kos": ["K00051"], "include": ["malate dehydrogenase"]},
    "PEPCK":    {"kos": ["K01610"], "include": ["carboxykinase", "pck"]},
    "cyt. GAPDH": {"kos": ["K00134"],
                   "include": ["glyceraldehyde"],
                   "exclude": ["proteasome", "rpn7"]},
}

# ---------------------------------------------------------------------------
# ko00906 Carotenoid biosynthesis
# ---------------------------------------------------------------------------
CAROTENOID = {
    "PSY":    {"kos": ["K02291"], "include": ["phytoene synthase", "psy"]},
    "PDS":    {"kos": ["K02293"], "include": ["phytoene dehydrogenase", "phytoene desaturase", "pds"]},
    "Z-ISO":  {"kos": ["K15746"], "include": ["sterol desaturase", "zeta-carotene isomerase", "z-iso", "ziso"]},
    "ZDS":    {"kos": ["K00514"], "include": ["zeta-carotene", "zds"]},
    "CRTISO": {"kos": ["K09835"], "include": ["crtiso", "carotenoid isomerase", "amine oxidoreductase"]},
    "LCYE":   {"kos": ["K06444"], "include": ["lycopene", "lcye", "cyclase"]},
    "LCYB":   {"kos": ["K06443"],
               "include": ["lycopene", "lcyb", "cyclase"]},
    "LUT1":   {"kos": ["K09837"], "include": ["lut1", "cytochrome p450", "epsilon"]},
    "CHY":    {"kos": ["K15747", "K09836"], "include": ["hydroxylase", "chy", "cytochrome p450", "beta"]},
    "ZEP":    {"kos": ["K09838"], "include": ["zeaxanthin", "zep", "violaxanthin"]},
    "VDE":    {"kos": ["K09839"], "include": ["violaxanthin", "vde", "de-epoxidase", "lipocalin"]},
    "NCED":   {"kos": ["K09840"], "include": ["nced", "cis-epoxycarotenoid", "carotenoid dioxygen", "ccd"]},
    "ABA2":   {"kos": ["K09841"], "include": ["aba2", "xanthoxin", "short-chain", "enoyl"]},
    "AAO3":   {"kos": ["K09842", "K11817", "K22417"], "include": ["aao", "aldehyde oxidase", "molybdopterin"]},
    "CYP707A": {"kos": ["K09843"], "include": ["cyp707", "cytochrome p450", "abscisic"]},
}

# ---------------------------------------------------------------------------
# ko00860 Porphyrin and chlorophyll metabolism (chlorophyll + heme branch)
# ---------------------------------------------------------------------------
PORPHYRIN = {
    "GluTR":  {"kos": ["K02492"], "include": ["glutamyl-trna reductase", "hema"]},
    "GSA":    {"kos": ["K01845"], "include": ["glutamate-1-semialdehyde", "gsa", "aminotransferase"]},
    "ALAD":   {"kos": ["K01698"], "include": ["alad", "aminolevulin", "hemb", "porphobilinogen synthase"]},
    "PBGD":   {"kos": ["K01749"], "include": ["porphobilinogen deaminase", "hemc", "hydroxymethylbilane"]},
    "UROS":   {"kos": ["K01719"], "include": ["uroporphyrinogen-iii synthase", "hemd"]},
    "UROD":   {"kos": ["K01599"], "include": ["uroporphyrinogen decarboxylase", "heme"]},
    "CPOX":   {"kos": ["K00228"], "include": ["coproporphyrinogen", "hemf"]},
    "PPOX":   {"kos": ["K00231"], "include": ["protoporphyrinogen", "hemg"]},
    "CHLH":   {"kos": ["K03403"], "include": ["chlh", "magnesium-chelatase", "mg-chelatase"]},
    "CHLI":   {"kos": ["K03405"], "include": ["chli", "magnesium-chelatase"]},
    "CHLD":   {"kos": ["K03404"], "include": ["chld", "magnesium-chelatase"]},
    "CHLM":   {"kos": ["K03428"], "include": ["chlm", "methyltransferase"]},
    "CRD1":   {"kos": ["K04035"], "include": ["crd1", "oxidative cyclase", "chl27"]},
    "DVR":    {"kos": ["K19073"], "include": ["dvr", "vinyl-reductase", "8-vinyl"]},
    "POR":    {"kos": ["K00218"], "include": ["protochlorophyllide reductase", "por"]},
    "CHLG":   {"kos": ["K04040"], "include": ["chlorophyll synthase", "chlg", "ubia"]},
    "CAO":    {"kos": ["K13600"], "include": ["chlorophyllide a oxygenase", "cao"]},
    "HEMH":   {"kos": ["K01772"], "include": ["ferrochelatase", "hemh"]},
    "HO":     {"kos": ["K21480"], "include": ["heme oxygenase", "ho1", "ho2"]},
    "CLH":    {"kos": ["K08099"], "include": ["chlorophyllase"]},
    "SGR":    {"kos": ["K22013"], "include": ["staygreen", "sgr"]},
    "NYC1":   {"kos": ["K13606"], "include": ["nyc1", "nol", "chlorophyll b reductase"]},
    "PAO":    {"kos": ["K13071"], "include": ["pheophorbide", "pao"]},
    "RCCR":   {"kos": ["K13545"], "include": ["red chlorophyll catabolite", "rccr"]},
}

# ---------------------------------------------------------------------------
# ko00195 Photosynthesis (thylakoid complexes)
# ---------------------------------------------------------------------------
PSII = {
    "PsbA": {"kos": ["K02703"], "include": ["photosystem ii", "psba", "reaction centre", "reaction center", "d1"]},
    "PsbB": {"kos": ["K02704"], "include": ["psbb", "cp47", "photosystem ii"]},
    "PsbC": {"kos": ["K02705"], "include": ["psbc", "cp43", "photosystem ii"]},
    "PsbD": {"kos": ["K02706"], "include": ["psbd", "photosystem ii", "d2", "reaction centre", "reaction center"]},
    "PsbE": {"kos": ["K02707", "K02713"], "include": ["psbe", "cytochrome", "b559", "photosystem ii"]},
    "PsbK": {"kos": ["K02712"], "include": ["psbk", "photosystem ii"]},
    "PsbO": {"kos": ["K02716"], "include": ["psbo", "manganese-stabilis", "oxygen-evolving", "photosystem ii"]},
    "PsbP": {"kos": ["K02717"], "include": ["psbp", "oxygen-evolving", "psbp"]},
    "PsbQ": {"kos": ["K08901"], "include": ["psbq", "oxygen-evolving", "enhancer protein 3"]},
    "PsbR": {"kos": ["K03541"], "include": ["psbr", "10 kda", "photosystem ii"]},
    "PsbS": {"kos": ["K03542"], "include": ["psbs", "photosystem ii", "npq"]},
    "PsbT": {"kos": ["K02718"], "include": ["psbt", "photosystem"]},
    "PsbW": {"kos": ["K02721"], "include": ["psbw", "photosystem ii"]},
    "PsbY": {"kos": ["K02723"], "include": ["psby", "photosystem ii"]},
    "Psb27": {"kos": ["K08902"], "include": ["psb27", "repair"]},
    "Psb28": {"kos": ["K08903"], "include": ["psb28", "psbw1", "photosystem ii"]},
}

CYTB6F = {
    "PetA": {"kos": ["K02634"], "include": ["peta", "cytochrome f", "cytochrome b6-f", "b6-f", "b6f"]},
    "PetB": {"kos": ["K02635"], "include": ["petb", "cytochrome b6"]},
    "PetC": {"kos": ["K02636"], "include": ["petc", "iron-sulfur", "rieske", "b6-f", "b6f"]},
    "PetD": {"kos": ["K02637"], "include": ["petd", "subunit iv", "b6-f"]},
    "PC":   {"kos": ["K02638"], "include": ["plastocyanin", "pete"]},
}

PSI = {
    "PsaA": {"kos": ["K02689"], "include": ["psaa", "photosystem i"]},
    "PsaB": {"kos": ["K02690"], "include": ["psab", "photosystem i", "p700"]},
    "PsaC": {"kos": ["K02691"], "include": ["psac", "photosystem i"]},
    "PsaD": {"kos": ["K02692"], "include": ["psad", "photosystem i"]},
    "PsaE": {"kos": ["K02693"], "include": ["psae", "photosystem i"]},
    "PsaF": {"kos": ["K02694"], "include": ["psaf", "photosystem i"]},
    "PsaG": {"kos": ["K02695", "K08905"], "include": ["psag", "psa-g", "subunit v", "photosystem i"]},
    "PsaK": {"kos": ["K02698"], "include": ["psak", "photosystem i"]},
    "PsaL": {"kos": ["K02699"], "include": ["psal", "photosystem i"]},
    "PsaN": {"kos": ["K02701"], "include": ["psan", "photosystem i"]},
    "PsaO": {"kos": ["K14332"], "include": ["psao", "photosystem i"]},
}

PSI_ET = {
    "Fd":  {"kos": ["K02639"], "include": ["ferredoxin", "petf"]},
    "FNR": {"kos": ["K02641"], "include": ["ferredoxin-nadp", "ferredoxin--nadp", "fnr", "peth"]},
}

ATP_SYN = {
    "AtpA": {"kos": ["K02111", "K02132"], "include": ["atp synthase", "atpa", "subunit alpha"]},
    "AtpB": {"kos": ["K02112", "K02114", "K02133"],
             "include": ["atp synthase", "atpb"],
             "exclude": ["multidrug"]},
    "AtpC": {"kos": ["K02115", "K08341"], "include": ["atp synthase", "atpc", "gamma"]},
    "AtpD": {"kos": ["K02113"], "include": ["atp synthase", "atpd", "delta"]},
    "AtpF": {"kos": ["K02109"], "include": ["atp synthase", "atpf", "atpg", "subunit b"]},
    "AtpH": {"kos": ["K02110"], "include": ["atp synthase", "atph"]},
    "AtpI": {"kos": ["K02108"], "include": ["atp synthase", "atpi", "subunit a"],
             "exclude": ["rna polymerase", "rpoc"]},
}

# ---------------------------------------------------------------------------
# ko00196 Antenna proteins
# ---------------------------------------------------------------------------
# Official KEGG LHC gene families.
ANTENNA_LHCI = {
    "LHCA1": {"kos": ["K08907"], "exclude": ["lhca2", "lhca3", "lhca4", "lhca5", "lhca6"]},
    "LHCA2": {"kos": ["K08908"], "exclude": ["lhca1", "lhca3", "lhca4", "lhca5"]},
    "LHCA3": {"kos": ["K08909"], "exclude": ["lhca1", "lhca2", "lhca4", "lhca5", "lhca6"]},
    "LHCA4": {"kos": ["K08910"], "exclude": ["lhca1", "lhca2", "lhca3", "lhca5", "lhca6"]},
    "LHCA5": {"kos": ["K08911"], "exclude": ["lhca1", "lhca2", "lhca3", "lhca4", "lhca6"]},
}
ANTENNA_LHCII = {
    "LHCB1": {"kos": ["K08912"], "exclude": ["lhcb2", "lhcb3", "lhcb4", "lhcb5", "lhcb6", "lhcq"]},
    "LHCB2": {"kos": ["K08913"], "exclude": ["lhcb1", "lhcb3", "lhcb4", "lhcb5", "lhcb6", "lhcq"]},
    "LHCB3": {"kos": ["K08914"], "exclude": ["lhcb1", "lhcb2", "lhcb4", "lhcb5", "lhcb6", "lhcq"]},
    "LHCB4": {"kos": ["K08915"], "exclude": ["lhcb1", "lhcb2", "lhcb3", "lhcb5", "lhcb6", "lhcq"]},
    "LHCB5": {"kos": ["K08916"], "exclude": ["lhcb1", "lhcb2", "lhcb3", "lhcb4", "lhcb6", "lhcq"]},
    "LHCB6": {"kos": ["K08917"], "exclude": ["lhcb1", "lhcb2", "lhcb3", "lhcb4", "lhcb5", "lhcq"]},
    "LHCQ":  {"kos": ["K14172"], "exclude": ["lhcb1", "lhcb2", "lhcb3", "lhcb4", "lhcb5", "lhcb6"]},
}

# ---------------------------------------------------------------------------
# ko04075 Plant hormone signal transduction
# ---------------------------------------------------------------------------
HORMONES = {
    "Auxin": [
        ("AUX1", {"kos": ["K13946"], "include": ["auxin transporter", "lax", "aux1"]}),
        ("TIR1", {"kos": ["K14485"], "include": ["tir1", "transport inhibitor"]}),
        ("AUX/IAA", {"kos": ["K14484"], "include": ["aux/iaa", "aux iaa", "iaa"]}),
        ("ARF", {"kos": ["K14486"], "include": ["auxin response factor", "arf"]}),
        ("GH3", {"kos": ["K14487", "K14506"], "include": ["gh3", "amido synthetase"]}),
        ("SAUR", {"kos": ["K14488"], "include": ["auxin responsive", "auxin-induced", "saur"]}),
    ],
    "Cytokinin": [
        ("CRE1/HK", {"kos": ["K14489"], "include": ["histidine kinase", "hk", "cre1", "chase"]}),
        ("AHP", {"kos": ["K14490"], "include": ["histidine-containing phosphotransfer", "ahp"]}),
        ("B-ARR", {"kos": ["K14491"], "include": ["response regulator", "transcriptional activator", "two-component", "arr"]}),
        ("A-ARR", {"kos": ["K14492"], "include": ["response regulator", "receiver", "arr"]}),
    ],
    "Gibberellin": [
        ("GID1", {"kos": ["K14493"], "include": ["gid1", "gibberellin receptor", "hydrolase"]}),
        ("GID2", {"kos": ["K14495"], "include": ["f-box", "gid2", "sly1"]}),
        ("DELLA", {"kos": ["K14494"], "include": ["della", "gai", "gras"]}),
    ],
    "Abscisic acid": [
        ("PYL", {"kos": ["K14496"], "include": ["pyr", "pyl", "abscisic acid receptor"]}),
        ("PP2C", {"kos": ["K14497"], "include": ["pp2c", "protein phosphatase 2c"]}),
        ("SnRK2", {"kos": ["K14498", "K02991"], "include": ["snrk", "sapk", "protein kinase"]}),
        ("ABF", {"kos": ["K14432"], "include": ["abf", "areb", "abi5", "bzip"]}),
    ],
    "Ethylene": [
        ("ETR", {"kos": ["K14509"], "include": ["ethylene receptor", "etr", "ers"]}),
        ("CTR1", {"kos": ["K14510", "K04424"], "include": ["ctr1", "ethylene-responsive protein kinase"]}),
        ("EIN2", {"kos": ["K14513"], "include": ["ein2", "ethylene-insensitive protein 2"]}),
        ("EIN3", {"kos": ["K14514"], "include": ["ein3", "eil", "ethylene insensitive"]}),
        ("EBF", {"kos": ["K14515"], "include": ["ebf", "ein3-binding"]}),
        ("ERF", {"kos": ["K14516", "K14517", "K13432", "K09286"],
                 "include": ["ethylene-responsive transcription", "erf"]}),
    ],
    "Jasmonate": [
        ("COI1", {"kos": ["K13463"], "include": ["coi1", "coronatine-insensitive"]}),
        ("JAZ", {"kos": ["K13464"], "include": ["jaz", "tify"]}),
        ("MYC2", {"kos": ["K13422"], "include": ["myc2", "transcription factor"]}),
    ],
    "Salicylic acid": [
        ("NPR1", {"kos": ["K14508"], "include": ["npr", "btb", "ankyrin"]}),
        ("TGA", {"kos": ["K14431"], "include": ["tga", "obf", "transcription factor"]}),
        ("PR-1", {"kos": ["K13449"], "include": ["pr-1", "crisp", "pathogenesis"]}),
    ],
    "Brassinosteroid": [
        ("BRI1", {"kos": ["K13415"], "include": ["bri1", "brl", "brassinosteroid"]}),
        ("BKI1", {"kos": ["K14499"], "include": ["bki1", "bri1 kinase inhibitor"]}),
        ("BSK", {"kos": ["K14500"], "include": ["bsk", "protein kinase"]}),
        ("BIN2", {"kos": ["K14502", "K00924"], "include": ["bin2", "gsk", "protein kinase"]}),
        ("BZR1", {"kos": ["K14503"], "include": ["bzr", "bes1"]}),
        ("CYCD3", {"kos": ["K14505", "K18810"], "include": ["cyclin", "cycd"]}),
    ],
}
