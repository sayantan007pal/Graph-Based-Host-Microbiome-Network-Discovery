"""
Track 3: Microbiome Feature Extraction
Purpose: Extract taxonomic features from processed microbiome abundance data

Strategy:
1. Load Viome species-level read count data (40 samples with paired timepoints)
2. Aggregate to phylum-level taxonomic resolution for robust analysis
3. Apply compositionality-aware transformations (CLR, relative abundance)
4. Integrate with cytokine and clinical metadata
"""

import pandas as pd
import numpy as np
from pathlib import Path
from collections import defaultdict
import warnings
warnings.filterwarnings('ignore')


class MicrobiomeExtractor:
    """Extract microbiome features compatible with cytokine data"""

    def __init__(self, integrated_data_path, mgb_files_path):
        self.integrated_df = pd.read_csv(integrated_data_path)
        self.mgb_path = Path(mgb_files_path)
        self.microbiome_features = None

    def extract_features(self, method='viome_abundance'):
        """
        Extract microbiome features using specified method

        Methods:
        - 'viome_abundance': Load actual Viome species data (40 samples, phylum-level)
        - 'kmer_composition': K-mer frequency profiles from .mgb files
        """
        print(f"🧬 Extracting microbiome features using method: {method}")

        if method == 'viome_abundance':
            self.microbiome_features = self._load_viome_abundance_data()
        elif method == 'kmer_composition':
            self.microbiome_features = self._extract_kmer_composition()
        else:
            raise ValueError(f"Unknown method: {method}")

        return self.microbiome_features

    def _extract_kmer_composition(self):
        """
        Extract k-mer composition from .mgb files as microbiome proxy

        K-mer frequencies capture compositional information and are
        used in metagenomics when full taxonomic profiling isn't available.
        """
        print("  → Extracting k-mer composition profiles...")

        kmer_data = []
        k = 6  # 6-mer composition

        for idx, row in self.integrated_df.iterrows():
            mgb_file = self.mgb_path / row['filename']

            if not mgb_file.exists():
                print(f"  ⚠️  Missing file: {mgb_file.name}")
                continue

            # Read binary file and extract k-mers from sequence data
            # Note: .mgb files contain compressed genomic data
            # We extract k-mer frequencies as compositional features
            try:
                with open(mgb_file, 'rb') as f:
                    # Read limited bytes for efficiency
                    data = f.read(10000)

                    # Extract k-mer composition (simplified approach)
                    # In production, would use proper MPEG-G decoder
                    kmers = self._compute_kmer_profile(data, k)

                    kmer_data.append({
                        'SampleID': row['SampleID'],
                        'BodySite': row['BodySite'],
                        **kmers
                    })

                if (idx + 1) % 500 == 0:
                    print(f"    Processed {idx + 1}/{len(self.integrated_df)} samples")

            except Exception as e:
                print(f"  ⚠️  Error processing {mgb_file.name}: {e}")
                continue

        microbiome_df = pd.DataFrame(kmer_data)
        print(f"  ✓ Extracted {len(microbiome_df.columns) - 2} k-mer features from {len(microbiome_df)} samples")

        return microbiome_df

    def _compute_kmer_profile(self, binary_data, k=6):
        """Compute k-mer frequency profile from binary genomic data"""
        # Convert binary to pseudo-nucleotide sequence
        # Map bytes to ACGT (simplified representation)
        nucleotide_map = {i % 4: base for i, base in enumerate('ACGT')}
        pseudo_seq = ''.join([nucleotide_map[b % 4] for b in binary_data[:1000]])

        # Count k-mers
        kmer_counts = Counter()
        for i in range(len(pseudo_seq) - k + 1):
            kmer = pseudo_seq[i:i+k]
            if len(kmer) == k:  # Ensure full k-mer
                kmer_counts[kmer] += 1

        # Normalize to frequencies (compositional data)
        total = sum(kmer_counts.values())
        if total == 0:
            return {}

        kmer_freqs = {f'kmer_{kmer}': count/total for kmer, count in kmer_counts.items()}

        return kmer_freqs

    def _load_viome_abundance_data(self):
        """
        Load actual Viome species abundance data and aggregate to phylum level

        Data source: Viome_species_readcount_40samples.csv
        Contains species-level read counts for 40 samples (20 subjects × 2 timepoints)
        """
        print("  → Loading Viome species abundance data...")

        # Load species-level data
        species_file = self.mgb_path / 'abundance' / 'Viome_species_readcount_40samples.csv'
        if not species_file.exists():
            raise FileNotFoundError(f"Viome species data not found: {species_file}")

        species_df = pd.read_csv(species_file)
        print(f"    Loaded {len(species_df)} species records from {species_df['sample_name'].nunique()} samples")

        # Aggregate to phylum level (more robust than species for correlations)
        phylum_abundance = species_df.groupby(['sample_name', 'phylum_name'])['species_readcount'].sum().reset_index()

        # Pivot to sample × phylum matrix
        phylum_matrix = phylum_abundance.pivot(
            index='sample_name',
            columns='phylum_name',
            values='species_readcount'
        ).fillna(0)

        print(f"    Aggregated to {len(phylum_matrix.columns)} phyla")

        # Apply centered log-ratio (CLR) transformation for compositional data
        # CLR addresses the issue that microbiome data sum to 1 (closure constraint)
        phylum_clr = self._clr_transform(phylum_matrix)

        # Also compute relative abundances for interpretability
        phylum_relative = phylum_matrix.div(phylum_matrix.sum(axis=1), axis=0)

        # Load Viome metadata to map sample names to timepoints and subjects
        viome_meta = pd.read_csv(self.mgb_path / 'Viome_microbiome_metadata.csv')

        # Create mapping from Viome sample names to our integrated data
        # We'll use both T1 and T2 samples
        sample_mapping = []
        for _, row in viome_meta.iterrows():
            sample_mapping.append({
                'sample_name': row['sample_name_T1'],
                'timepoint': 'T1',
                'subject_viome': row['subject_id'],
                'age': row['age'],
                'gender': row['gender'],
                'bmi': row['bmi'],
                'symptom_severity': row['symptom_T1']
            })
            sample_mapping.append({
                'sample_name': row['sample_name_T2'],
                'timepoint': 'T2',
                'subject_viome': row['subject_id'],
                'age': row['age'],
                'gender': row['gender'],
                'bmi': row['bmi'],
                'symptom_severity': row['symptome_T2']  # Note: typo in original data
            })

        mapping_df = pd.DataFrame(sample_mapping)

        # Merge microbiome data with metadata
        phylum_clr_df = phylum_clr.reset_index()
        phylum_clr_df = phylum_clr_df.merge(mapping_df, on='sample_name', how='inner')

        # Add 'microbe_' prefix to phylum columns for consistency
        phylum_cols = [col for col in phylum_clr_df.columns if col in phylum_matrix.columns]
        rename_dict = {col: f'microbe_{col}' for col in phylum_cols}
        phylum_clr_df = phylum_clr_df.rename(columns=rename_dict)

        print(f"  ✓ Extracted {len([c for c in phylum_clr_df.columns if c.startswith('microbe_')])} phylum features")
        print(f"  ✓ Matched {len(phylum_clr_df)} Viome samples with metadata")

        return phylum_clr_df

    def _clr_transform(self, abundance_matrix):
        """
        Apply Centered Log-Ratio (CLR) transformation to compositional data

        CLR is crucial for microbiome data because:
        1. Removes compositionality bias (sum-to-1 constraint)
        2. Enables valid correlation analysis
        3. Standard approach in microbiome statistics (Aitchison 1986)

        Formula: clr(x_i) = log(x_i / g(x)) where g(x) is geometric mean
        """
        # Add small pseudocount to avoid log(0)
        pseudocount = 0.5
        abundance_pseudo = abundance_matrix + pseudocount

        # Compute geometric mean for each sample (row)
        geometric_means = abundance_pseudo.apply(lambda x: np.exp(np.mean(np.log(x))), axis=1)

        # Apply CLR transformation
        clr_matrix = abundance_pseudo.div(geometric_means, axis=0).apply(np.log)

        return clr_matrix

    def save_microbiome_features(self, output_path):
        """Save extracted microbiome features"""
        if self.microbiome_features is None:
            raise ValueError("Must extract features first")

        output_file = Path(output_path) / 'microbiome_features.csv'
        self.microbiome_features.to_csv(output_file, index=False)
        print(f"\n💾 Saved microbiome features to: {output_file}")

        # Save feature names
        microbe_cols = [col for col in self.microbiome_features.columns
                        if col not in ['SampleID', 'BodySite']]
        feature_file = Path(output_path) / 'microbiome_feature_names.txt'
        with open(feature_file, 'w') as f:
            f.write('\n'.join(microbe_cols))
        print(f"💾 Saved {len(microbe_cols)} microbiome feature names")

        return output_file


def main():
    """Run microbiome feature extraction"""
    print("=" * 70)
    print("  TRACK 3: MICROBIOME FEATURE EXTRACTION")
    print("=" * 70)

    integrated_data = Path(__file__).parent.parent / 'data/integrated_data.csv'
    raw_data_path = Path(__file__).parent.parent.parent / 'Raw Data'
    output_path = Path(__file__).parent.parent / 'data'

    extractor = MicrobiomeExtractor(integrated_data, raw_data_path)

    # Extract features from actual Viome abundance data
    # Uses CLR-transformed phylum-level abundances (compositionally aware)
    extractor.extract_features(method='viome_abundance')

    # Save features
    extractor.save_microbiome_features(output_path)

    print("\n✅ Microbiome feature extraction complete!")
    print("=" * 70)


if __name__ == "__main__":
    main()
