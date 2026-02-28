# Architecture & Design Decisions

## Why Two Pipelines, Not One?

The bisulfite treatment used in WGBS-cfDNA and cfMeDIP is the fundamental
dividing line. It changes what the sequencing data means at the byte level:

```
WGBS-cfDNA read:   TTTAAATTTGTAGTT...   ← every C is converted to T
                                           UNLESS it was methylated (stays C)
                                           Bismark handles this via
                                           3-letter alphabet alignment

LP-WGS read:       CTTAAACTTGTAGTT...   ← reads are honest representations
                                           of the actual DNA sequence
                                           BWA-MEM2 aligns normally
```

Using Bismark on LP-WGS data = wrong (would interpret biological Cs as errors)
Using BWA on WGBS data = wrong (would misalign bisulfite-converted reads)

The assay type is therefore not a user preference — it is a hard constraint
that determines the entire upstream processing path.

---

## Why a Unified Schema?

The downstream biology does not care which pipeline produced the data. The
question "does MLH1 silencing (methylation) correlate with MLH1 PFE
(transcriptome inference)?" requires data from both Pipeline A and Pipeline B
on the same patient cohort.

The unified manifest is the contract that makes this possible:
- Pipeline A produces rows with methylation fields populated, fragment fields populated
- Pipeline B produces rows with fragment/chromatin/mutation fields populated, methylation fields NA
- The downstream R script joins them on `sample_id` and `group`

This design also means Pipeline A and B can be run on different machines,
at different times, and the downstream analysis still works as long as both
manifest files are present.

---

## Signal Availability by Assay

```
Signal                  WGBS-cfDNA   cfMeDIP   LP-WGS
─────────────────────── ──────────   ───────   ──────
CpG methylation         ✓ (primary)  ✓ (enr.)  ✗
Fragment size/DELFI      ✓ (bonus)    ✓ (bias!) ✓ (primary)
End motifs               ✓           ✓         ✓
WPS / nucleosome         ✓           ○ (biased)✓ (primary)
CNV / tumor fraction     ○ (caution) ○ (caution)✓ (primary)
Somatic SNVs             ✓ (BS-aware)✗         ✓
Transcriptome (PFE)      ✓ (bonus)   ✗         ✓ (primary)
Griffin TFBS profiling   ✓           ✗         ✓ (primary)

✓ = reliable   ○ = possible with caveats   ✗ = not possible
```

Note: cfMeDIP fragment features are biased because the IP enrichment
selects for fragments near methylated CpGs, distorting the global size
distribution vs LP-WGS which samples the genome uniformly.

---

## The cfDNA Multi-Modal Loop

The six signals interact in a biological loop that this pipeline is
designed to expose:

```
CHROMATIN STATE
(nucleosome positioning,
 open vs closed)
       ▲                  ──────────────────────────────┐
       │                                                  │
       │ shapes                                           │ reflects
       │                                                  │
METHYLATION            ────────────────────────►  FRAGMENT SIZE
(silenced = closed     determines nucleosome              (silenced loci
 chromatin = stable     stability                          → stable nucleosomes
 nucleosome)                                               → regular ~167bp)
       │
       │ drives
       ▼
GENE EXPRESSION        ←─────────────────────── FRAGMENT COVERAGE
(MLH1 silenced → MSI,   promoter coverage         (open promoter = NFR =
 CDKN2A silenced → G1   depth encodes expression   fragmentation entropy)
 checkpoint loss)

       │
       │ enables
       ▼
MUTATION ACCUMULATION
(MLH1 loss → MSI → high TMB
 → many somatic SNVs in cfDNA
 → measurable VAF in liquid biopsy)
```

This loop is why CIMP-H colorectal cancer is such a perfect case study:
- CIMP → MLH1 methylation → MLH1 silenced → MSI → high TMB
- Each arrow in that chain produces a different cfDNA signal
- This pipeline measures all of them simultaneously
