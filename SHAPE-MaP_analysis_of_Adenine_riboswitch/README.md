# SHAPE-MaP Sequencing Data

## 1. Data Organization

This dataset contains paired-end sequencing data for the native adenine riboswitch RNA and 13 mutant variants (12 variants labeled V1–V12 and one additional variant labeled 2M).

Each sample contains three sets of sequencing data:

- **DC**: Denatured control, in which RNA was denatured before SHAPE reagent treatment.
- **Minus (de)**: Untreated control, in which DMSO was added instead of the SHAPE reagent.
- **Plus (in)**: SHAPE reagent-treated sample (1M7-treated).

Each set consists of two compressed FASTQ files:

- `R1.fastq.gz`: Forward reads.
- `R2.fastq.gz`: Reverse reads.

Thus, each sample contains six FASTQ files in total. R1 and R2 are paired-end reads from the same sequencing library and do not represent independent biological replicates. No independent biological replicates were performed for these samples.

The suffixes `DC`, `minus`/`de`, and `plus`/`in` refer to the same experimental conditions, respectively. Different suffix conventions were retained from the original sequencing data naming conventions used in different batches.

## 2. Sample Naming and Mutations

The sample directory names use the identifiers adopted in the manuscript. The original experimental identifiers were renamed as follows: original samples V3, V4, V5, V8, V9, V10, V13, and V14 correspond to manuscript variants V1–V8, respectively. Original samples V17, V19, V23, and V28 correspond to manuscript variants V9–V12, respectively. The Native and 2M sample names remain unchanged.

The FASTQ filenames retain their original experimental sample identifiers, even though the parent directory names have been updated to the manuscript identifiers. Therefore, the directory name and the sample identifier embedded in the FASTQ filename may differ. The correspondence described above should be used to identify the samples.

The mutations in each variant, numbered according to the 71-nt reference sequence, are listed below. DNA nucleotide notation (T rather than U) is used for mutation descriptions.

- **V1**: G1C and C71G
- **V2**: C38T and T62G
- **V3**: A11T and A23T
- **V4**: T27A and T28A
- **V5**: A18G and T27A
- **V6**: G20T and C66T
- **V7**: G20A
- **V8**: T27G
- **V9**: G25T
- **V10**: A17T and G31A
- **V11**: G25A and C49A
- **V12**: C15A and T58C
- **2M**: C14A and A43T

The 8 mobility-enriched variants (V1–V8) were selected from mutants with fitness values greater than 1 in the RNA-MobiSeq mobility-based selection experiment. The 5 negative-control variants (V9–V12 and 2M) were selected from mutants with substantially lower fitness values.

## 3. Reference Sequence

The 71-nt native adenine riboswitch reference sequence is: GGGAAGATATAATCCTAATGATATGGTTTGGGAGTTTCTACCAAGAGCCTTAAACTCTTGATTATCTTCCC

The sequence is provided in DNA notation (T instead of U). The corresponding RNA transcript contains U instead of T.

## 4. Experimental and Sequencing Methods

SHAPE-MaP experiments were performed essentially as described previously (Smola et al., 2015). The native RNA and 13 mutant variants were examined. RNAs were in vitro transcribed using T7 RNA polymerase and purified before SHAPE probing. For RNA folding, samples were heated to 70 °C for 5 min and slowly cooled to 4 °C in folding buffer containing 50 mM HEPES (pH 8.0), 10 mM MgCl₂, and 100 mM KCl. Folded RNA was incubated with 1M7 (10 mM final concentration, freshly prepared in anhydrous DMSO) for 75 s at 37 °C. The untreated control received DMSO instead of 1M7. The denatured control was prepared in 50 mM HEPES (pH 8.0) and 4 mM EDTA and treated with 1M7 under the same conditions. RNA was immediately purified using an RNA Clean & Concentrator-5 kit (Zymo Research, R1016). Reverse transcription was performed using M-MLV (H-) Reverse Transcriptase (Vazyme, R021-01) in the presence of MnCl₂. The resulting cDNA was amplified by PCR using indexed primers, purified, and sequenced on the Salus Pro platform.

All sequencing data are provided in compressed FASTQ format (`.fastq.gz`).
