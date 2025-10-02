# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

This is a microbiome research project focused on graph-based host-microbiome network discovery using MPEG-G format genomic data. The project analyzes relationships between host metabolic phenotypes (diabetes, prediabetes) and microbiome composition from stool and nasal samples.

## Data Architecture

### Core Data Files

The project is organized around several key data types in `Raw Data/`:

1. **Genomic Data (MPEG-G format)**
   - `TrainFiles/` - 2,901 .mgb files (MPEG-G binary format)
   - `ViomeData/` - 79 paired-end sequencing files (.mgb format, _R1_001_no_human.mgb and _R2_001_no_human.mgb)
   - These files contain processed microbiome sequencing data with human reads removed

2. **Abundance Matrices**
   - `abundance/Viome_species_readcount_40samples.csv` - Species-level read counts
   - `abundance/Viome_function_KO_readcount_40samples.csv` - KEGG Orthology functional annotations

3. **Clinical Metadata**
   - `Train_Subjects.csv` - Host phenotype data including:
     - Glucose metabolism markers (FPG, IRIS, SSPG, OGTT, HbA1C)
     - Diabetes classification (Normal, Prediabetes, Diabetes, Crossover)
     - Demographics (Gender, Ethnicity, Age, BMI)
     - Family history
   - `cytokine_profiles.csv` - 67 cytokine measurements per sample
   - `Viome_microbiome_metadata.csv` - Viome-specific metadata with symptom severity

4. **Sample Mapping**
   - `Train.csv` - Maps filename to SampleType (Stool/Nasal), SubjectID, and SampleID

### Data Relationships

- Each subject has clinical phenotype data (glucose metabolism, insulin sensitivity)
- Each subject may have multiple samples (different body sites: Stool, Nasal)
- Each sample has:
  - MPEG-G genomic file (.mgb)
  - Microbiome abundance profile (species and functional)
  - Cytokine profile (immune markers)
  - Symptom data (for Viome subset)

## Key Concepts

### MPEG-G Format
- MPEG-G (.mgb) is a compressed genomic data format standardized by ISO/IEC
- Files contain metagenomic sequencing reads with human sequences filtered out
- Paired-end sequencing data: R1 (forward) and R2 (reverse) reads
- Reference documentation available in `Raw Data/Introduction to MPEG-G.pdf`

### Clinical Classifications

**Insulin Sensitivity (IRIS)**:
- IS = Insulin Sensitive
- IR = Insulin Resistant

**Disease Status**:
- Normal (FPG < 1.0)
- Prediabetes (1.0 ≤ FPG < 1.26)
- Diabetes (FPG ≥ 1.26)
- Crossover (variable classification)

**Longitudinal Groups**: Track disease progression over time (e.g., "3. PreDM-to-Normal", "6. Variable Diabetic-PreDM")

### Sample Types
- **Stool**: Gut microbiome samples
- **Nasal**: Respiratory tract microbiome samples

## Working with Data

### Reading MPEG-G Files
MPEG-G files are binary format. Use appropriate decoders or work with the processed abundance matrices in `abundance/`.

### Common Data Access Patterns

1. **Subject-level analysis**: Start with `Train_Subjects.csv`
2. **Sample-level analysis**: Join `Train.csv` with `Train_Subjects.csv` on SubjectID
3. **Microbiome abundance**: Load from `abundance/` directory CSVs
4. **Cytokine profiles**: Match SampleID between `cytokine_profiles.csv` and `Train.csv`
5. **Viome subset**: Use `Viome_microbiome_metadata.csv` for symptom severity data

### Important Notes

- SubjectID format: `Subject_XXXXXX` (e.g., Subject_UDAXIH)
- SampleID format: `Sample_XXXXXX` (e.g., Sample_AFTIWE)
- Filename format: `ID_XXXXXX.mgb` (e.g., ID_LETPJN.mgb)
- Viome files use different naming: `{HASH}-{VERSION}_S{NUM}_R{1|2}_001_no_human.mgb`

## Reference Materials

Educational PDFs in `Raw Data/`:
- `Deep Learning Introduction session.pdf` - Deep learning fundamentals
- `Deep Learning Glossary for Genomics Experts.pdf` - DL terminology for genomics
- `Microbiome Basics for AI and Non-Bio Experts.pdf` - Microbiome fundamentals
- `MPEG-G Glossary.pdf` - MPEG-G terminology
- `Introduction to MPEG-G.pdf` - MPEG-G format specification
