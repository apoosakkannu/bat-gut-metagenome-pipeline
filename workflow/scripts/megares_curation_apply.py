"""Applied MEGARes curation: the draft table with Anbu's review decisions of 2026-11-20 applied.

Reads config/megares_curation_draft.tsv (rule megares_curation_draft) and writes config/megares_curation.tsv with the
final `category`, whether the group counts in headline acquired-gene numbers (`headline`), the decision that set it,
and accession-level override rows (`megares_accession` set) that take precedence over their group row.

Decisions (Anbu, 2026-11-20)
1. lsa and msr groups: intrinsic (chromosomal ABC-F).
2. Biocide and metal groups: own category `biocide_metal`, never counted as antibiotic resistance.
3. Single-database groups (no ResFinder, AMRFinderPlus or CARD hit of the same gene): not in headline counts; the
   resistome tables list them separately.
4. Groups that need a mutation (every hit accession RequiresSNPConfirmation): `requires_mutation`, excluded unless a
   mutation is confirmed (`mutation_confirmed`; none checked so far). Groups where only some accessions need one keep
   their category; the resistome rule excludes the hits on those accessions.
5. tet(41) species-intrinsic (TET41 group and the TETA accession MEG_7023 = tet(41)).
6. Efflux pumps MVRC, MDTJ, SDEA, SDEB, SDEX, SDEY, VEXD, VEXE, VEXF, VEXK: intrinsic.
7. catB9 (CATB accession MEG_1621, the only CATB accession hit at strict/main): species-intrinsic. Checked against its
   sources: CARD ARO:3002681 "chromosome-encoded variant of the cat gene found in Vibrio cholerae"; ResFinder
   catB9_1_AF462019 cites PMID 11952913 (V. cholerae superintegron, chromosome 2); both identical NCBI records are
   V. cholerae chromosome 2 (MEGARes v4 provenance); the BA05554F contig is Kraken2 V. cholerae, geNomad chromosome.
8. mef(E), lnu(A), mph(B) in mallards, checked against ResFinder at the same contig loci: MEFE hits are mef(En2) and
   LNUA hits are lnu(AN2) (AMRFinderPlus/CARD names at identical coordinates); ResFinder has neither gene and calls
   nothing at those loci, so they count as new acquired genes. MPHB: ResFinder mph(B) has no hit at any threshold;
   the hit allele is MEGARes-only (single database) on an E. coli chromosome contig, so it stays out of headline counts.

Final decisions (Anbu, 2026-11-21), each checked against its sources first
9. blaOXA-54 (OXA accession MEG_4852): species-intrinsic, Shewanella. ResFinder blaOXA-54_1_AY500137 note "Natural in
   Shewanella oneidensis" (PMID 14693565); CARD ARO:3001812; oldest identical NCBI record S. oneidensis MR-1 complete
   genome AE014299 (plasmid 0 / chromosome 1). MEGARes v4 Origin says acquired; the sources above outweigh it. Bat 24_1
   contig: Kraken2 S. oneidensis MR-1, 759 bp (geNomad chromosome 0.46 vs plasmid 0.49, too short to call).
10. ampS (OXA accession MEG_8413 = OXA-956, the MEGARes allele the ResFinder ampS reads also hit): species-intrinsic,
   Aeromonas. ResFinder ampS_1_X80276 note "Chromosomal" (PMID 8537283); MEG_8413 is the A. salmonicida OXA-956
   (CARD ARO:3008733, AMRFinderPlus blaOXA-PR); every other database's hit in bat 4550 is an Aeromonas OXA-12 family
   allele. Reads only, no contig.
11. aac(6')-Ic (ResFinder only; the MEGARes hits are AAC6-PRIME MEG_101/MEG_102 = aac(6')_Serra): species-intrinsic,
   Serratia. CARD ARO:3002549 "chromosomal-encoded ... in S. marcescens" (PMID 1354954); NCBI records Serratia
   chromosome only (MEG_101 0/4, MEG_102 0/32 plasmid/chromosome); bat 96 contig 18.4 kb Kraken2 S. marcescens,
   geNomad chromosome 0.74. Override row on MEG_101 carries the ResFinder gene key.
12. qacL: biocide_metal (quaternary ammonium SMR efflux, no antibiotic class). It is a mobile gene (R751 plasmid,
   NCBI plasmid 27 / chromosome 31 across Klebsiella, Aeromonas, Salmonella); only hit is reads in Blank2.

Final decisions 2 (Anbu, 2026-11-21): headline genes whose ResFinder or CARD note says natural/chromosomal, checked
13. blaOXA-85 (OXA accession MEG_4741): species-intrinsic, Fusobacterium. ResFinder blaOXA-85_1_JANA01000064 note
   "Natural in Fusobacterium nucleatum subsp. polymorphum; alternative name blaFUS-1" (PMID 16870757); CARD ARO:3001780
   "found in Fusobacterium nucleatum"; NCBI identical records 11, all Fusobacterium (oldest F. polymorphum ChDC F306
   genome CP013121). Caveat: the 20_Saintes contig k141_83119 is a 5.3 kb circular (DTR) rolling-circle plasmid
   (geNomad plasmid 0.99, Rep + Pre/Mob recombinase, MOBV), Kraken2 F. mortiferum on few k-mers.
14. blaOXA-449 (OXA accession MEG_4666 = OXA-636, OXA-184 family): species-intrinsic, Campylobacter jejuni. ResFinder
   blaOXA-449_1_KR061498 note "OXA-184-like; Natural in Campylobacter jejuni"; MEG_4666 identical NCBI record
   C. jejuni ARI4593 (MH085501, CARD ARO:3005857 OXA-636); A810982 contig k141_3455 7.9 kb Kraken2 C. jejuni
   (geNomad plasmid 0.90, no relaxase or replicon annotated).
15. blaDHA-16 (DHA accession MEG_9314 = DHA-30): species-intrinsic, Morganella morganii. ResFinder blaDHA-16_1_KM087852
   note "DHA-1-like; Natural in Morganella morganii"; MEG_9314 identical NCBI records 7, all Morganella (oldest
   M. morganii HIS2824 chromosome OX460951; plasmid 0 / chromosome 3); bat 17_19 reads only, the sample's assembly has
   986 Kraken2 M. morganii contigs.
Final decisions 3 (Anbu, 2026-11-21)
16. blaOXA-85 back to acquired, marked native_on_mobile_element = 1: "native Fusobacterium gene, but here on a 5.3 kb
   circular plasmid with replication and mobilisation genes (mobile in this sample)". Rule: a native (species-intrinsic)
   gene counts as acquired only when its own contig carries replication or mobilisation genes. blaOXA-449 stays
   species-intrinsic: its 7.9 kb contig has no replication or mobilisation gene annotated (geNomad plasmid score 0.90).
Final decisions 4 (Anbu, 2026-11-21)
17. The OXA read alleles behind the bat `oxa` group calls (docs/acquired_definition_check.md, "What is still open"):
   species-intrinsic, native Aeromonas and Shewanella OXA alleles. MEG_8378 = OXA-912 (CARD ARO:3006099, NG_068183.1,
   oldest record A. veronii 197264 MT135194; NCBI chromosome 1 / plasmid 0), MEG_9873 = OXA-1157 (ARO:3008575,
   A. veronii bv. veronii 2CC6 LC732551) and MEG_9874 = OXA-1162 (ARO:3008580, A. veronii bv. veronii 6BC9 LC733700),
   all AMRFinderPlus blaOXA-12 family, the chromosomal Aeromonas class D enzyme of decision 10; bat 4550 reads.
   MEG_4622 = OXA-551 (ARO:3005775, ResFinder blaOXA-551_1_KY682753, AMRFinderPlus blaOXA-548 family), oldest record
   S. baltica Sh19 KY682753, all 4 identical records Shewanella; bat 3551 reads (MEGARes and ResFinder, same 10 reads).
Final decisions 5 (Anbu, 2026-11-21)
18. blaCARB-7 (CARB accession MEG_1524) and blaSFO-1 (SFO accession MEG_6185): species-intrinsic, the two read-only
   bat calls of results/read_supported_acquired/. blaCARB-7: MEGARes v4 provenance MEG_1524 = AF409092 "Vibrio
   cholerae non-O1/non-O139 carbenicillin-hydrolyzing beta-lactamase (carb7)", CARD ARO:3002246 header "CARB-7
   [Vibrio cholerae non-O1/non-O139]"; BA05554F reads are 99.59% to AF409092 and the sample is 91.6% Vibrio, its
   CARB-7 contig k141_77475 is 516 bp and fails `main` at 30.5% coverage. The other CARB alleles stay acquired
   (MEG_1520 = CARB-6 on a V. cholerae plasmid, MEG_1544 = CARB-4 on Pseudomonas Tn1408, the Blank2 hit).
   blaSFO-1: native chromosomal class A beta-lactamase of Serratia fonticola (the FONA/SFO family); 10_7 reads are
   97.82% to AB003148 with no contig call and Serratia is 0.6% of the reads; where SFO assembles (13_1, 24_1, 96)
   the contig is Kraken2 Serratia fonticola / Serratia sp. 3ACOL1, geNomad chromosome 0.75-0.77, and only 93-94% to
   the ArgAnnot reference. Caveat recorded in the draft row: MEG_6185 identical NCBI records are mostly plasmid
   (83 plasmid / 1 chromosome, Klebsiella 51, Enterobacter 17, Escherichia 6), i.e. the mobilised SFO-1 allele; the
   decision applies to these samples' native Serratia reads, not to the mobile allele in Enterobacteriaceae.
Final decisions 6 (Anbu, 2026-11-22)
19. CGB-1 (CGB group): species-intrinsic, Chryseobacterium. CARD ARO:3000841 "CGB-1 [Chryseobacterium gleum]" is the
   native subclass B1 metallo-beta-lactamase of Chryseobacterium; the draft row's own evidence agrees (NCBI identical
   records Chryseobacterium 1, plasmid 0 / chromosome 0, MEGARes v4 Origin undetermined, contig top genus
   Chryseobacterium) and the only call in the data, bat 96 contig k141_38833, is a 64 kb chromosomal contig
   (geNomad chromosome 0.96, plasmid 0.03) of Kraken2 Chryseobacterium joostei in bin SRR31861046__bin.3
   (GTDB Chryseobacterium oncorhynchi), 93.0% to the CARD reference. The group was acquired only through ResFinder
   membership. IND, its 80% cluster partner and the same Chryseobacterium enzyme family, is not changed here.
Checked and kept acquired: cfxA3/cfxA6 (CFX MEG_1695). ResFinder note "Chromosomal", but cfxA sits on the mobilizable
transposon Tn4555 and is spread across Bacteroides, Prevotella and Capnocytophaga (CARD ARO:3003003 Capnocytophaga,
ARO:3003097 uncultured human gut clone with a transposase, GQ342996), so it is not native to one species.

usage: python3 -I megares_curation_apply.py <draft tsv> <out tsv>
"""
import csv
import sys

DRAFT, OUT = sys.argv[1:3]
DATE = "Anbu review 2026-11-20, final 2026-11-21, final 2, 3, 4 and 5 2026-11-21, final 6 2026-11-22"
NATIVE_ON_MOBILE = {"MEG_4741"}  # native genes counted acquired because their own contig carries replication/mobilisation genes (decision 16)
EFFLUX = {"MVRC", "MDTJ", "SDEA", "SDEB", "SDEX", "SDEY", "VEXD", "VEXE", "VEXF", "VEXK"}
NAMES = {"MEFE": "mef(En2)", "LNUA": "lnu(AN2)"}  # what the hit alleles are called in AMRFinderPlus/CARD
BIOCIDE = {"QACL": "qacL, quaternary ammonium SMR efflux pump, no antibiotic class (decision 12)"}
SOURCES = {  # final decisions: source column for the group or accession row
    "QACL": "CARD ARO:3005098 (PMID 16801431); AMRFinderPlus qacL NG_048051.1 quaternary ammonium SMR transporter; "
            "MEGARes v4 MEG_5851 Drug and biocide SMR efflux, NCBI plasmid 27 / chromosome 31 (R751 plasmid AF205943)",
    "MEG_4852": "ResFinder phenotypes.txt blaOXA-54_1_AY500137; CARD ARO:3001812; MEGARes v4 NCBI provenance MEG_4852; "
                "Stage 3c contig k141_267467 (SRR31860986)",
    "MEG_8413": "ResFinder phenotypes.txt ampS_1_X80276; CARD ARO:3008733; MEGARes v4 identity report MEG_8413; "
                "Stage 3b reads SRR31861024",
    "MEG_4741": "ResFinder phenotypes.txt blaOXA-85_1_JANA01000064 (PMID 16870757); CARD ARO:3001780; MEGARes v4 NCBI "
                "provenance MEG_4741; Stage 3c contig k141_83119 (SRR31861003)",
    "MEG_4666": "ResFinder phenotypes.txt blaOXA-449_1_KR061498; CARD ARO:3005857 (OXA-636); MEGARes v4 NCBI provenance "
                "MEG_4666 (MH085501); Stage 3c contig k141_3455 (SRR31861030)",
    "MEG_9314": "ResFinder phenotypes.txt blaDHA-16_1_KM087852; CARD ARO:3008168 (DHA-30); MEGARes v4 NCBI provenance "
                "MEG_9314 (OX460951); Stage 3b reads + Stage 3c Kraken2 contigs SRR31860991",
    "MEG_8378": "CARD ARO:3006099 (OXA-912); AMRFinderPlus NG_068183.1 blaOXA-12 family; MEGARes v4 NCBI provenance MEG_8378 "
                "(MT135194, A. veronii); Stage 3b reads SRR31861024",
    "MEG_9873": "CARD ARO:3008575 (OXA-1157); AMRFinderPlus NG_148645.1 blaOXA-12 family; MEGARes v4 NCBI provenance MEG_9873 "
                "(LC732551, A. veronii); Stage 3b reads SRR31861024",
    "MEG_9874": "CARD ARO:3008580 (OXA-1162); AMRFinderPlus NG_148650.1 blaOXA-12 family; MEGARes v4 NCBI provenance MEG_9874 "
                "(LC733700, A. veronii); Stage 3b reads SRR31861024",
    "MEG_4622": "CARD ARO:3005775 (OXA-551); ResFinder blaOXA-551_1_KY682753; AMRFinderPlus NG_054956.1 blaOXA-548 family; "
                "MEGARes v4 NCBI provenance MEG_4622 (KY682753, S. baltica); Stage 3b reads SRR31861034",
    "MEG_1524": "CARD ARO:3002246 (CARB-7, Vibrio cholerae non-O1/non-O139); ResFinder blaCARB-7_1_AF409092; MEGARes v4 "
                "NCBI provenance MEG_1524 (AF409092, V. cholerae); Stage 3b reads + Stage 3c contig k141_77475 (SRR31861038)",
    "MEG_6185": "ResFinder blaSFO-1_1_AB003148; CARD ARO:3006986 (SFO-1); MEGARes v4 NCBI provenance MEG_6185 (AB003148); "
                "Stage 3b reads SRR31861013 + Stage 3c Kraken2 contigs SRR31861002, SRR31860986, SRR31861046",
    "CGB": "CARD ARO:3000841 (CGB-1, Chryseobacterium gleum, subclass B1 metallo-beta-lactamase); MEGARes v4 "
           "NCBI provenance CGB (Chryseobacterium 1, chromosome 0 / plasmid 0); Stage 3c contig k141_38833 "
           "(SRR31861046), bin SRR31861046__bin.3 Chryseobacterium oncorhynchi",
    "MEG_101": "CARD ARO:3002549; ResFinder aac(6')-Ic_1_M94066 (PMID 1354954); MEGARes v4 NCBI provenance MEG_101/MEG_102; "
               "Stage 3c contig k141_101410 (SRR31861046)",
}
ACCESSIONS = [  # (group, accession, gene_key, category, reason, ResFinder gene name, decision)
    ("TETA", "MEG_7023", "tet41", "species_intrinsic",
     "tet(41) allele of the TETA group; species-intrinsic (decision 5); bat contigs are Serratia chromosome", "",
     "5 tet(41)"),
    ("CATB", "MEG_1621", "catb9", "species_intrinsic",
     "catB9, native chromosomal gene of Vibrio cholerae (superintegron, chromosome 2): CARD ARO:3002681, ResFinder "
     "PMID 11952913, NCBI records V. cholerae chromosome 2 (2/2), BA05554F contig V. cholerae chromosome (decision 7)", "",
     "7 catB9 checked"),
    ("OXA", "MEG_4852", "blaoxa54", "species_intrinsic",
     "blaOXA-54, native chromosomal class D beta-lactamase of Shewanella oneidensis: ResFinder note 'Natural in Shewanella "
     "oneidensis' (PMID 14693565), CARD ARO:3001812, oldest NCBI record S. oneidensis MR-1 genome AE014299 "
     "(chromosome 1/1); bat 24_1 contig Kraken2 S. oneidensis (decision 9)", "blaOXA-54", "9 blaOXA-54 checked"),
    ("OXA", "MEG_8413", "amps", "species_intrinsic",
     "ampS / OXA-956, chromosomal Aeromonas OXA-12 family class D beta-lactamase: ResFinder ampS_1_X80276 note "
     "'Chromosomal' (PMID 8537283), MEG_8413 = A. salmonicida OXA-956 (CARD ARO:3008733); bat 4550 hits in every "
     "database are Aeromonas OXA-12 family alleles (decision 10)", "ampS", "10 ampS checked"),
    ("AAC6-PRIME", "MEG_101", "aac6ic", "species_intrinsic",
     "aac(6')-Ic, chromosomal aminoglycoside acetyltransferase of Serratia marcescens: CARD ARO:3002549 (PMID 1354954), "
     "NCBI records Serratia chromosome only; bat 96 contig 18.4 kb Kraken2 S. marcescens, geNomad chromosome "
     "(decision 11)", "aac(6')-Ic", "11 aac(6')-Ic checked"),
    ("OXA", "MEG_4741", "blaoxa85", "acquired",
     "native Fusobacterium gene, but here on a 5.3 kb circular plasmid with replication and mobilisation genes "
     "(mobile in this sample). Native: ResFinder note 'Natural in Fusobacterium nucleatum subsp. polymorphum' "
     "(PMID 16870757), CARD ARO:3001780, NCBI identical records all Fusobacterium (11/11); 20_Saintes contig "
     "k141_83119: DTR circular, Rep + Pre/Mob recombinase, MOBV, geNomad plasmid 0.99 (decisions 13, 16)", "blaOXA-85",
     "16 blaOXA-85 native on mobile element, acquired"),
    ("OXA", "MEG_4666", "blaoxa449", "species_intrinsic",
     "blaOXA-449 / OXA-636, native OXA-184 family class D beta-lactamase of Campylobacter jejuni: ResFinder note "
     "'Natural in Campylobacter jejuni', MEG_4666 identical NCBI record C. jejuni (MH085501); A810982 contig Kraken2 "
     "C. jejuni (decision 14)", "blaOXA-449", "14 blaOXA-449 checked"),
    ("DHA", "MEG_9314", "bladha16", "species_intrinsic",
     "blaDHA-16 / DHA-30, native chromosomal AmpC of Morganella morganii: ResFinder note 'Natural in Morganella "
     "morganii', MEG_9314 identical NCBI records all Morganella (chromosome 3 / plasmid 0); bat 17_19 carries "
     "M. morganii (decision 15)", "blaDHA-16", "15 blaDHA-16 checked"),
    ("OXA", "MEG_8378", "blaoxa912", "species_intrinsic",
     "blaOXA-912, native chromosomal OXA-12 family class D beta-lactamase of Aeromonas: CARD ARO:3006099, MEG_8378 "
     "identical NCBI records Aeromonas veronii (chromosome 1 / plasmid 0); bat 4550 reads (decision 17)", "",
     "17 Aeromonas/Shewanella OXA alleles"),
    ("OXA", "MEG_9873", "blaoxa1157", "species_intrinsic",
     "blaOXA-1157, native chromosomal OXA-12 family class D beta-lactamase of Aeromonas: CARD ARO:3008575, MEG_9873 "
     "identical NCBI record A. veronii bv. veronii 2CC6 (LC732551); bat 4550 reads (decision 17)", "",
     "17 Aeromonas/Shewanella OXA alleles"),
    ("OXA", "MEG_9874", "blaoxa1162", "species_intrinsic",
     "blaOXA-1162, native chromosomal OXA-12 family class D beta-lactamase of Aeromonas: CARD ARO:3008580, MEG_9874 "
     "identical NCBI record A. veronii bv. veronii 6BC9 (LC733700); bat 4550 reads (decision 17)", "",
     "17 Aeromonas/Shewanella OXA alleles"),
    ("OXA", "MEG_4622", "blaoxa551", "species_intrinsic",
     "blaOXA-551, native OXA-548 family class D beta-lactamase of Shewanella: CARD ARO:3005775, MEG_4622 identical "
     "NCBI records all Shewanella (4/4, oldest S. baltica Sh19 KY682753); bat 3551 reads (decision 17)", "blaOXA-551",
     "17 Aeromonas/Shewanella OXA alleles"),
    ("CARB", "MEG_1524", "blacarb7", "species_intrinsic",
     "blaCARB-7, native carbenicillin-hydrolyzing class A beta-lactamase of Vibrio cholerae non-O1/non-O139: CARD "
     "ARO:3002246 'CARB-7 [Vibrio cholerae non-O1/non-O139]', MEG_1524 = AF409092 (V. cholerae carb7); BA05554F reads "
     "99.59% to AF409092, sample 91.6% Vibrio reads, CARB-7 contig k141_77475 516 bp fails main at 30.5% coverage. "
     "Other CARB alleles stay acquired (CARB-6 plasmid, CARB-4 Tn1408) (decision 18)", "blaCARB-7",
     "18 blaCARB-7 species-intrinsic"),
    ("SFO", "MEG_6185", "blasfo1", "species_intrinsic",
     "blaSFO-1, native chromosomal class A beta-lactamase (FONA/SFO family) of Serratia fonticola: 10_7 reads 97.82% "
     "to AB003148, no contig call; where SFO assembles (13_1, 24_1, 96) the contig is Kraken2 S. fonticola / Serratia "
     "sp. 3ACOL1, geNomad chromosome 0.75-0.77, 93-94% to the ArgAnnot reference. Caveat: MEG_6185 identical NCBI "
     "records are mostly the mobilised allele (plasmid 83 / chromosome 1, Klebsiella 51) (decision 18)", "blaSFO-1",
     "18 blaSFO-1 species-intrinsic"),
]

rows = list(csv.DictReader(open(DRAFT, newline=""), delimiter="\t"))
out = []
for r in rows:
    g = r["megares_group"]
    cat, why, dec = r["proposed_category"], r["reason"], "draft proposal"
    if g.startswith(("LSA", "MSR")):
        cat, why, dec = "intrinsic", "chromosomal ABC-F (lsa/msr)", "1 lsa/msr intrinsic"
    elif g in EFFLUX:
        cat, why, dec = "intrinsic", "chromosomal efflux pump", "6 efflux pumps intrinsic"
    elif g == "TETA":  # draft put the whole group species-intrinsic; only its tet(41) accession is (override row)
        cat, why, dec = "acquired", "tet(A), acquired (MEGARes v4 Origin acquired 100%)", "5 tet(41) only via accession MEG_7023"
    elif g == "TET41":
        cat, why, dec = "species_intrinsic", "tet(41), species-intrinsic", "5 tet(41) species-intrinsic"
    elif g == "CGB":
        cat, why, dec = "species_intrinsic", "CGB-1, native Chryseobacterium metallo-beta-lactamase", \
            "19 CGB-1 species-intrinsic (Anbu 2026-11-22)"
    elif g in BIOCIDE:
        cat, why, dec = "biocide_metal", BIOCIDE[g], "12 qacL biocide/metal (Anbu 2026-11-21)"
    elif r["flag_biocide_metal_only"] == "1":
        cat, why, dec = "biocide_metal", r["reason"] if r["proposed_category"] == "biocide_metal" else \
            f"MEGARes type {r['megares_type']} ({r['megares_class']}); no antibiotic class", "2 biocide/metal own category"
    elif r["flag_requires_snp"] == "yes" and r["flag_mobile_element"] != "1":
        cat, why, dec = "requires_mutation", "every hit accession needs a resistance mutation (RequiresSNPConfirmation); " \
            "no mutation confirmed", "4 requires mutation"
    if g in NAMES:
        dec += f"; 8 ResFinder check: hits are {NAMES[g]}, not in ResFinder, no ResFinder call at the same loci"
    if g == "MPHB":
        dec += "; 8 ResFinder check: no ResFinder mph(B) hit at any threshold, MEGARes-only allele on E. coli chromosome"
    single = r["flag_single_database"] == "1"
    if single:
        dec += "; 3 single database: not in headline counts"
    r2 = {"megares_group": g, "megares_accession": "", "category": cat, "headline": int(cat == "acquired" and not single),
          "mutation_confirmed": 0, "decision": dec, "category_reason": why, "other_database_name": NAMES.get(g, ""),
          "draft_category": r["proposed_category"], "native_on_mobile_element": 0}
    r2.update({k: v for k, v in r.items() if k not in ("megares_group", "proposed_category", "review_rank")})
    if g in SOURCES:
        r2.update({"reason": why, "source": SOURCES[g]})
    out.append(r2)
by_group = {r["megares_group"]: r for r in out}
for g, acc, key, cat, why, name, dec in ACCESSIONS:
    base = dict(by_group[g])
    base.update({"megares_accession": acc, "gene_key": key, "category": cat,
                 "headline": int(cat == "acquired" and base["flag_single_database"] != "1"),
                 "native_on_mobile_element": int(acc in NATIVE_ON_MOBILE),
                 "decision": f"accession override ({dec})", "category_reason": why, "other_database_name": name,
                 "reason": why, "source": SOURCES.get(acc, base["source"]), "draft_category": base["draft_category"]})
    out.append(base)
cols = list(out[0])
with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(sorted(out, key=lambda r: (r["category"], r["megares_group"], r["megares_accession"])))
print(f"{len(out)} rows ({len(rows)} groups + {len(ACCESSIONS)} accession overrides) -> {OUT} ({DATE})", file=sys.stderr)
